"""C3. Single-element stress tests and reservoir-specific Hf/W constraints."""

from math import fsum, log10

import pandas as pd

from ..constant import M_EARTH_KG, Elements
from .core import check, positive
from .evaluation import (
    COMPOSITIONS,
    Eligibility,
    compare,
    normalize_population,
    references,
    residual,
    verified_table,
)
from .provenance import metrics
from .tihfw_sources import trace_tihfw, w_phase_case

PANEL = ("Ti", "Hf", "W")


def evaluate_w_case(history, leaves, conditions, goal, *, development=False):
    """Validate synthetic W(VI) transfer without constructing a planetary ppm."""
    events, src = w_phase_case(
        history, leaves, conditions, goal, development=development
    )
    if src.duplicated(["origin", "zone"]).any():
        raise ValueError("duplicate W component")
    end = events.iloc[-1]
    bulk = fsum(src.bulk_mol)
    check(end.W_bulk_mol, bulk, 1e-10)
    result = {
        "status": "synthetic",
        "model": "W_Jennings2021",
        "valence": 6,
        "formal_eligible": False,
        "states": len(events),
        "components": len(src),
        "bulk_mol": bulk,
        "max_residual_dex": events.residual_dex.max(),
        "iterations": events.iterations.max(),
    }
    for phase in ("core_mol", "mantle_mol"):
        amount = fsum(src[phase])
        check(end["W_" + phase], amount, 1e-10)
        result[phase] = amount
        result[phase + "_share_error"] = (
            (src[phase] - src["reverse_" + phase]).abs().max() / amount
            if amount
            else None
        )
    result["oxygen_error_mol"] = (
        end.free_O_mol + 3 * result["mantle_mol"] - fsum(src.oxygen_mol)
    )
    result["retention"] = result["mantle_mol"] / bulk if bulk else None
    return result


def required_w(hf_ppm, reference_ratio, bulk_w_ppm, cmf):
    """Necessary silicate W ppm and retained fraction for a specified mass ratio."""
    positive(hf_ppm, reference_ratio, bulk_w_ppm, cmf, 1 - cmf)
    if not reference_ratio or not bulk_w_ppm or cmf == 1 or not hf_ppm:
        raise ValueError("undefined Hf/W constraint")
    ppm = hf_ppm / reference_ratio
    return ppm, ppm * (1 - cmf) / bulk_w_ppm


def _inventory(root, end, src):
    raw = verified_table(root, "M1.7_coupling/M1.7.2_sources.csv")
    expected = raw[raw.goal == end.goal].copy()
    expected["mass_kg"] = expected.mass_Mearth * M_EARTH_KG
    data = verified_table(root, "M1.4_mass_budget/M1.4.14_elements.csv")
    comp = data[data.profile == "quickstart"].set_index("zone", verify_integrity=True)
    whole = {}
    predictions = {}
    for (el, model, run), part in src.groupby(["element", "model", "run"]):
        if (
            not part.state_key.eq(end.key).all()
            or not part.goal.eq(end.goal).all()
            or not part.composition.eq(end.composition).all()
            or not part.simulation.eq(end.simulation).all()
        ):
            raise ValueError("wrong population")
        mu = Elements[el]
        expected["bulk_mol"] = expected.mass_kg * expected.zone.map(comp[el]) / mu
        metrics(part, expected=expected)
        check(end.mass_kg, fsum(part.mass_kg), 1e-10)
        total = fsum(part.bulk_mol)
        whole[el] = total * mu * 1000 / end.mass_kg
        if el == "W":
            if model != "bulk" or not part.status.eq("blocked").all():
                raise ValueError("unlicensed W phase")
            check(end.W_bulk_mol, total, 1e-10)
            continue
        if not part.status.eq("sensitivity").all():
            raise ValueError("unexpected Ti/Hf status")
        mantle = fsum(part.mantle_mol)
        if model == "D0" or model == ("scaled" if end.model == "scaled" else "fixed"):
            check(end[f"{el}_{run}_mantle_mol"], mantle, 1e-10)
        predictions[el, model, run] = mantle * mu * 1000 / (end.mass_kg * (1 - end.CMF))
    return whole, predictions


def evaluate_tihfw(root, goal=4189, *, development=False):
    """Compare D=0 with each finite D on the same history, mass and reference."""
    if development is not True:
        raise PermissionError("sensitivity only")
    lab = verified_table(root, "M1.3_literature_review/assessments/TiHf_S4.csv")
    events, sources, _, reports = trace_tihfw(root, goal, development=True)
    end = events.iloc[-1]
    if end.target != goal or events.approved.any() or end.W_status != "blocked":
        raise ValueError("unexpected development history")
    src = normalize_population(sources[sources.snapshot == "end"])
    whole, predictions = _inventory(root, end, src)
    sets = references(root)
    levels = verified_table(root, "M1.8_applicability/eligibility.csv").set_index(
        "element"
    )
    policies = {
        el: Eligibility(
            levels.at[el, "level"],
            "blocked" if el == "W" else "sensitivity",
            closed=True,
        )
        for el in PANEL
    }
    ratio_table = verified_table(root, COMPOSITIONS + "mass_ratios.csv")
    ratios = ratio_table[
        (ratio_table.numerator == "Hf") & (ratio_table.denominator == "W")
    ].set_index("set_id", verify_integrity=True)
    meta = {
        "goal": goal,
        "simulation": end.simulation,
        "composition": end.composition,
        "state_key": end.key,
        "snapshot": "end",
        "purpose": "comparison_only",
        "domain_version": "M1.5.2",
        "parameter_approved": False,
        "cmf": end.CMF,
    }
    baseline = {el: predictions[el, "D0", "D0"] for el in ("Ti", "Hf")}
    details = []
    scores = []
    constraints = []
    paired = reports[
        (reports.snapshot == "end") & reports.comparison.str.startswith("D0_vs_finite_")
    ]
    modes = ("fixed", "scaled") if end.model == "scaled" else ("fixed",)
    expected_cases = {
        (x.element, mode, str(x.run)): x.apparent_DX
        for x in lab.itertuples()
        for mode in modes
    }
    if paired.duplicated(["element", "comparison", "run"]).any() or set(
        predictions
    ) != set(expected_cases) | {("Ti", "D0", "D0"), ("Hf", "D0", "D0")}:
        raise ValueError("invalid paired scenarios")
    if (
        len(paired) != len(lab) * (2 if end.model == "scaled" else 1)
        or len(predictions) != len(paired) + 2
    ):
        raise ValueError("missing paired cases")
    for case in [None, *paired.itertuples()]:
        pred = baseline.copy()
        if case is None:
            tags = dict(**meta, changed="none", model="D0", run="D0", apparent_DX=0.0)
        else:
            el = case.element
            model = case.comparison.removeprefix("D0_vs_finite_")
            run = str(case.run)
            check(expected_cases[el, model, run], case.apparent_DX)
            pred[el] = predictions[el, model, run]
            check(case.inventory_rel, abs(baseline[el] / pred[el] - 1), 1e-10)
            tags = dict(
                **meta,
                changed=el,
                model=model,
                run=run,
                apparent_DX=case.apparent_DX,
                zero_CS=case.zero_CS,
                within_budget=case.within_budget,
                inventory_rel=case.inventory_rel,
                retention_max=case.retention_max,
                zone_max=case.zone_max,
            )
        detail, score = compare(pred, policies, sets, PANEL)
        for row in detail.to_dict("records"):
            el = row["element"]
            shift = log10(pred[el] / baseline[el]) if el in pred else None
            details.append(
                dict(
                    **tags,
                    **row,
                    element_model=tags["model"]
                    if el == tags["changed"]
                    else ("blocked" if el == "W" else "D0"),
                    delta_vs_D0_dex=shift,
                    phase_reason=src.loc[src.element == "W", "reason"].iloc[0]
                    if el == "W"
                    else "",
                )
            )
        for row in score.to_dict("records"):
            key = row["set_id"]
            scores.append(
                dict(
                    **tags,
                    **row,
                    joint_log_rmse=row["diagnostic_log_rmse"]
                    if row["diagnostic_n"] == 3
                    else None,
                )
            )
            if case is not None and case.element != "Hf":
                continue
            ref = sets[key][1]
            ratio = ratios.at[key, "mass_ratio"]
            check(ratio, ref.at["Hf", "ppm"] / ref.at["W", "ppm"])
            ppm, fraction = required_w(pred["Hf"], ratio, whole["W"], end.CMF)
            constraints.append(
                dict(
                    **tags,
                    set_id=key,
                    reference_mass_ratio=ratio,
                    Hf_silicate_ppm=pred["Hf"],
                    W_bulk_ppm=whole["W"],
                    required_W_silicate_ppm=ppm,
                    required_W_retention=fraction,
                    within_inventory=fraction <= 1,
                    ratio_prediction=None,
                    residual_dex=None,
                    status="W_blocked",
                    formal_eligible=False,
                )
            )
    aux = verified_table(root, COMPOSITIONS + "auxiliary.csv")
    bulk = []
    for planet, t in aux.groupby("planet"):
        t = t.set_index("element", verify_integrity=True)
        for el in (*PANEL, "Hf/W"):
            x = whole[el] if el in PANEL else whole["Hf"] / whole["W"]
            ref = (
                t.at[el, "bulk_ppm"]
                if el in PANEL
                else t.at["Hf", "bulk_ppm"] / t.at["W", "bulk_ppm"]
            )
            ratio, d, _ = residual(x, ref)
            bulk.append(
                dict(
                    **meta,
                    planet=planet,
                    source=t.at["W", "source"],
                    quantity=el,
                    unit="ppm" if el in PANEL else "mass_ratio",
                    reservoir="whole_planet",
                    prediction=x,
                    reference=ref,
                    ratio=ratio,
                    residual_dex=d,
                    formal_eligible=False,
                )
            )
    scores = pd.DataFrame(scores)
    base = scores[scores.model == "D0"].set_index("set_id").diagnostic_log_rmse
    scores["delta_rmse_vs_D0"] = scores.diagnostic_log_rmse - scores.set_id.map(base)
    return pd.DataFrame(details), scores, pd.DataFrame(constraints), pd.DataFrame(bulk)
