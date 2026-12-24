"""C4. Distinguish planetary supply, pressure-screened subtrees and lab replay."""

from hashlib import sha256
from math import fsum, log10
from pathlib import Path

import pandas as pd

from ..constant import M_EARTH_KG, Elements
from .core import check, positive
from .evaluation import (
    COMPOSITIONS,
    Eligibility,
    compare,
    log_rmse,
    references,
    residual,
    verified_table,
)
from .provenance import metrics, validate_sources
from .vanadium_chromium import VALENCE, log_d, pressure
from .vcr_history import laboratory
from .vcr_sources import trace_vcr


def lab_coverage(root):
    """Calibration-table diagnostics only. Zero tabulated carbon does not establish S."""
    folder = Path(root) / "docs/trace_elements/Stage_A_V_Cr"
    digest = (
        pd.read_csv(folder / "manifest.csv")
        .set_index("path")
        .at["docs/trace_elements/Stage_A_V_Cr/A3_components.csv", "sha256"]
    )
    if sha256((folder / "A3_components.csv").read_bytes()).hexdigest() != digest:
        raise ValueError("A3 component mismatch")
    obs = verified_table(root, "M1.3_literature_review/assessments/VCr_A3.csv")
    data = laboratory(root).merge(
        obs[["row", "element", "study", "P_GPa", "T_K"]],
        on=["row", "element"],
        validate="one_to_one",
    )
    rows = []
    for (el, branch), group in data.groupby(["element", "branch"]):
        for label, part in (("all", group), ("X_C=0", group[group.X_C.eq(0)])):
            if part.empty:
                continue
            item = {
                "element": el,
                "branch": branch,
                "selection": label,
                "n": len(part),
                "studies": part.study.nunique(),
                "min_GPa": part.P_GPa.min(),
                "max_GPa": part.P_GPa.max(),
                "scope": "calibration_replay",
            }
            for name in ("base", "corrected"):
                err = part[name + "_error"]
                if branch in ("M01", "M02"):
                    item[name + "_rmse_dex"] = log_rmse(err)
                    item[name + "_bias_dex"] = err.mean()
                elif err.notna().any():
                    raise ValueError("out-of-range experiment")
            rows.append(item)
    return pd.DataFrame(rows)


def retention_constraint(reference_ratio, bulk_ratio):
    """Required R_V/R_Cr, without assuming either absolute retention."""
    positive(reference_ratio, bulk_ratio)
    if not reference_ratio or not bulk_ratio:
        raise ValueError("undefined mass ratio")
    return reference_ratio / bulk_ratio


def _local(events, phases, redox):
    ok = events[events.status == "development_only"].set_index(
        "key", verify_integrity=True
    )
    two = ok.index[ok.phase == "two_phase"]
    if set(ok.index) != set(phases.state_key) or set(two) != set(redox.state_key):
        raise ValueError("subtree scope mismatch")
    changes = redox.set_index(
        ["state_key", "element", "delta_IW"], verify_integrity=True
    )
    if len(changes) != 4 * len(two):
        raise ValueError("incomplete sensitivity")
    grouped = phases.groupby(["state_key", "model", "element"])
    if len(grouped) != 4 * len(ok):
        raise ValueError("incomplete paired phases")
    records = []
    for key, r in ok.iterrows():
        single = r.phase == "silicate_only"
        if r.inherited or (not single and r.local_status != "pressure_ok"):
            raise ValueError("inherited domain failure")
        identities = None
        for model, offsets in (("base", (0,)), ("S3", (0,) if single else (0, -1, 1))):
            for delta in offsets:
                item = {
                    "state_key": key,
                    "model": model,
                    "delta_IW": delta,
                    "kind": r.kind,
                    "target": r.target,
                    "P_GPa": r.P_GPa,
                    "origins": r.origins,
                    "IW_X": None if single else r[model + "_IW_X"] + delta,
                    "scope": "subtree_only",
                    "formal_eligible": False,
                }
                mass = {}
                for el, n in VALENCE.items():
                    src = grouped.get_group((key, model, el))
                    name = model + "_" + el + "_"
                    if (
                        len(src) != r.origins
                        or not src.effective_n.eq(n).all()
                        or src.origin.duplicated().any()
                    ):
                        raise ValueError("invalid phase sources")
                    if not delta:
                        validate_sources(src)
                        current = set(zip(src.origin, src.zone, strict=True))
                        if identities is not None and current != identities:
                            raise ValueError("inconsistent source identities")
                        identities = current
                    branch = pressure(el, r.P_GPa)
                    if (not single and branch not in ("M01", "M02")) or branch != r[
                        el + "_branch"
                    ]:
                        raise ValueError("invalid experimental branch")
                    mantle = fsum(src.mantle_mol)
                    check(r[name + "mantle_mol"], mantle, 1e-10)
                    check(r[el + "_bulk_mol"], fsum(src.bulk_mol), 1e-10)
                    item[el + "_branch"] = branch
                    item[el + "_n"] = n
                    item[el + "_logDX"] = (
                        None if single else log_d(el, r[name + "logKD"], item["IW_X"])
                    )
                    if delta:
                        change = changes.loc[key, el, delta]
                        check(10 ** (-n * delta / 4), change.D_factor)
                        suffix = "minus1" if delta == -1 else "plus1"
                        alt = fsum(
                            src.bulk_mol
                            * (src.retention + src["retention_delta_" + suffix])
                        )
                        check(mantle * (1 + change.inventory_delta), alt, 1e-10)
                        metal = r[name + "p"] * change.D_factor
                        sil = r[name + "sil_fraction"]
                        if r.parents:
                            left, right = (ok.loc[parent] for parent in r.parents)
                            bypass = (1 - r.v) * left[name + "mantle_mol"]
                            active = (
                                r.v * left[name + "mantle_mol"]
                                + r.u * right[name + "core_mol"]
                                + right[name + "mantle_mol"]
                            )
                        else:
                            bypass = 0.0
                            active = r[el + "_bulk_mol"]
                        check(bypass + active * sil / (metal + sil), alt, 1e-10)
                        mantle = alt
                        item[el + "_zone_max"] = change.zone_max
                    mass[el] = mantle * Elements[el]
                    item[el + "_mantle_mol"] = mantle
                    item[el + "_retention"] = mantle / r[el + "_bulk_mol"]
                item["silicate_V_Cr"] = mass["V"] / mass["Cr"]
                if model == "S3" and not delta:
                    baseline = item["silicate_V_Cr"]
                if model == "S3":
                    item["ratio_change_dex"] = log10(item["silicate_V_Cr"] / baseline)
                records.append(item)
    out = pd.DataFrame(records)
    base = out[out.model == "base"].set_index("state_key").silicate_V_Cr
    out["vs_base_dex"] = [
        log10(v / base.at[k])
        for v, k in zip(out.silicate_V_Cr, out.state_key, strict=True)
    ]
    return out


def evaluate_vcr(root, goal=4189, *, development=False):
    """Quickstart comparison only. A blocked end state never inherits a local ratio."""
    events, src, _, phases, redox = trace_vcr(root, goal, development=development)
    end = events.iloc[-1]
    if end.target != goal or end.status != "blocked" or events.approved.any():
        raise ValueError("unexpected evaluation scope")
    tag = {
        "goal": goal,
        "simulation": end.simulation,
        "composition": end.composition,
        "snapshot": "end",
        "state_key": end.key,
        "domain_version": "M1.5.2",
        "purpose": "comparison_only",
        "parameter_approved": False,
    }
    levels = verified_table(root, "M1.8_applicability/eligibility.csv").set_index(
        "element"
    )
    raw = verified_table(root, "Quickstart_KE/sources.csv")
    expected = raw[raw.goal == goal].copy()
    expected["mass_kg"] = expected.mass_Mearth * M_EARTH_KG
    data = verified_table(root, "M1.4_mass_budget/M1.4.14_elements.csv")
    comp = data[data.profile == "quickstart"].set_index("zone", verify_integrity=True)
    whole = {}
    coverage = []
    for el, n in VALENCE.items():
        frame = src[(src.snapshot == "end") & (src.element == el)]
        if (
            not frame.status.eq("blocked").all()
            or not frame.effective_n.eq(n).all()
            or any(not frame[k].eq(v).all() for k, v in tag.items() if k in frame)
        ):
            raise ValueError("inconsistent end state")
        expected["bulk_mol"] = (
            expected.mass_kg * expected.zone.map(comp[el]) / Elements[el]
        )
        metrics(frame, expected=expected)
        total = fsum(frame.bulk_mol)
        check(end.mass_kg, fsum(frame.mass_kg), 1e-10)
        check(end[el + "_bulk_mol"], total, 1e-10)
        whole[el] = total * Elements[el] * 1000 / end.mass_kg
        check(end[el + "_bulk_ppm"], whole[el], 1e-10)
        branch = events[el + "_branch"]
        for name in ("below", "M01", "gap", "M02", "above"):
            mask = branch == name
            initial = frame[frame[el + "_initial_branch"] == name]
            coverage.append(
                dict(
                    **tag,
                    element=el,
                    effective_n=n,
                    branch=name,
                    states=int(mask.sum()),
                    initial_states=int((mask & events.kind.eq("initial")).sum()),
                    continuous=int((mask & events.status.eq("development_only")).sum()),
                    inherited_blocked=int(
                        (mask & events.inherited & events.status.eq("blocked")).sum()
                    ),
                    initial_origins=len(initial),
                    initial_supply_share=fsum(initial.bulk_mol) / total,
                )
            )
    whole["V/Cr"] = whole["V"] / whole["Cr"]
    aux = verified_table(root, COMPOSITIONS + "auxiliary.csv")
    bulk = []
    for planet, group in aux.groupby("planet"):
        t = group.set_index("element", verify_integrity=True)
        for el, value in whole.items():
            ref = (
                t.at[el, "bulk_ppm"]
                if el != "V/Cr"
                else t.at["V", "bulk_ppm"] / t.at["Cr", "bulk_ppm"]
            )
            ratio, d, _ = residual(value, ref)
            bulk.append(
                dict(
                    **tag,
                    planet=planet,
                    source=t.at["V", "source"],
                    quantity=el,
                    unit="mass_ratio" if el == "V/Cr" else "ppm",
                    reservoir="whole_planet",
                    prediction=value,
                    reference=ref,
                    ratio=ratio,
                    residual_dex=d,
                    formal_eligible=False,
                )
            )
    sets = references(root)
    policies = {
        el: Eligibility(levels.at[el, "level"], "blocked", closed=True)
        for el in VALENCE
    }
    detail, scores = compare({}, policies, sets, tuple(VALENCE))
    detail["effective_n"] = detail.element.map(VALENCE)
    detail["observation_available"] = detail.observation.eq("estimate")
    detail["prediction_available"] = False
    ratios = verified_table(root, COMPOSITIONS + "mass_ratios.csv")
    ratios = ratios[(ratios.numerator == "V") & (ratios.denominator == "Cr")].set_index(
        "set_id", verify_integrity=True
    )
    constraints = []
    for key, (_, table) in sets.items():
        v, cr = table.at["V", "ppm"], table.at["Cr", "ppm"]
        ref = required = None
        if pd.notna(v) and pd.notna(cr):
            ref = ratios.at[key, "mass_ratio"]
            check(v / cr, ref)
            required = retention_constraint(ref, whole["V/Cr"])
        constraints.append(
            dict(
                **tag,
                set_id=key,
                bulk_V_Cr=whole["V/Cr"],
                reference_silicate_V_Cr=ref,
                required_RV_over_RCr=required,
                ratio_prediction=None,
                residual_dex=None,
                observation="missing" if ref is None else "estimate",
                phase_status="blocked",
                formal_eligible=False,
            )
        )
    return (
        pd.DataFrame(bulk),
        detail.assign(**tag, phase_reason=end.first_cause),
        scores.assign(**tag),
        pd.DataFrame(constraints),
        pd.DataFrame(coverage),
        _local(events, phases, redox).assign(
            goal=goal, simulation=end.simulation, composition=end.composition
        ),
    )
