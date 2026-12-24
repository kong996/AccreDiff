"""C2. Whole-planet supply, silicate eligibility and Mo fixtures stay separate."""

from math import fsum

import pandas as pd

from ..constant import M_EARTH_KG, Elements
from .core import check
from .evaluation import (
    COMPOSITIONS,
    Eligibility,
    compare,
    normalize_population,
    references,
    residual,
    verified_table,
)
from .moru_sources import mo_phase_case, trace_moru
from .nico_evaluation import history_flags
from .nico_sources import trace_nico
from .provenance import metrics

TRIO = ("Ni", "Mo", "Ru")


def evaluate_mo_case(history, leaves, conditions, goal, *, development=False):
    """Evaluate synthetic phase closure only. No planet mass or observation implied."""
    events, src = mo_phase_case(
        history, leaves, conditions, goal, development=development
    )
    if src.duplicated(["origin", "zone"]).any():
        raise ValueError("duplicate fixture component")
    last = events.iloc[-1]
    bulk = fsum(src.bulk_mol)
    mantle = fsum(src.mantle_mol)
    check(last.Mo_bulk_mol, bulk, 1e-10)
    check(last.Mo_mantle_mol, mantle, 1e-10)
    result = {
        "status": "synthetic",
        "model": "Mo_Jennings2021",
        "formal_eligible": False,
        "states": len(events),
        "components": len(src),
        "bulk_mol": bulk,
        "mantle_mol": mantle,
        "retention": mantle / bulk if bulk else None,
        "max_residual_dex": events.residual_dex.max(),
        "oxygen_error_mol": last.free_O_mol + 2 * mantle - fsum(src.oxygen_mol),
    }
    for phase in ("core_mol", "mantle_mol"):
        total = fsum(src[phase])
        result[phase + "_share_error"] = (
            (src[phase] - src["reverse_" + phase]).abs().max() / total
            if total
            else None
        )
    return result


def _whole(root, predictions):
    aux = verified_table(root, COMPOSITIONS + "auxiliary.csv")
    rows = []
    for planet, group in aux.groupby("planet"):
        data = group.set_index("element", verify_integrity=True)
        for el in TRIO:
            r = data.loc[el]
            if r.usage != "diagnostic_only":
                raise ValueError("unexpected auxiliary scope")
            ratio, d, status = residual(predictions[el], r.bulk_ppm)
            rows.append(
                {
                    "planet": planet,
                    "source": r.source,
                    "locator": r.table,
                    "paired_set": r.paired_set,
                    "element": el,
                    "reservoir": "whole_planet",
                    "prediction_ppm": predictions[el],
                    "reference_ppm": r.bulk_ppm,
                    "ratio": ratio,
                    "residual_dex": d,
                    "comparison": status,
                    "formal_eligible": False,
                }
            )
    return pd.DataFrame(rows)


def _compensated(values):
    """Reproduce the ordered compensated sums used by the frozen supply CSV."""
    total = correction = 0.0
    for value in values:
        delta = float(value) - correction
        updated = total + delta
        correction = (updated - total) - delta
        total = updated
    return total


def _supply_metrics(frame, by):
    # Input inventory and origin checks run in evaluate_moru before grouping.
    # pandas groupby reductions differ by rounding across releases.
    columns = ["mass_kg", "bulk_mol"]
    data = frame.groupby(by, dropna=False, sort=True)[columns].agg(_compensated)
    for col, share in zip(columns, ("mass_share", "bulk_share"), strict=True):
        total = data[col].sum(min_count=1)
        data[share] = data[col] / total if total else float("nan")
    return data.reset_index()


def evaluate_moru(root, goal=4189, *, development=False, ru_mode=None):
    """Joint supply on identical histories. Full-panel scores require complete coverage."""
    events, sources, _ = trace_moru(
        root, goal, development=development, ru_mode=ru_mode
    )
    ni, ns, _ = trace_nico(root, goal, development=development)
    fields = [
        "simulation",
        "goal",
        "composition",
        "key",
        "target_parent",
        "impactor_parent",
        "time_Myr",
        "mass_kg",
        "P_GPa",
        "T_K",
        "u",
        "v",
    ]
    if (
        not events[fields].equals(ni[fields])
        or events.approved.any()
        or ni.approved.any()
    ):
        raise ValueError("incompatible histories")
    end = events.iloc[-1]
    tag = {
        "goal": goal,
        "state_key": end.key,
        "simulation": end.simulation,
        "composition": end.composition,
        "snapshot": "end",
        "purpose": "comparison_only",
        "run": f"quickstart-{goal}",
        "domain_version": "M1.5.2",
    }
    raw = verified_table(root, "Quickstart_KE/sources.csv")
    expected = raw[raw.goal == goal].copy()
    expected["mass_kg"] = expected.mass_Mearth * M_EARTH_KG
    table = verified_table(root, "M1.4_mass_budget/M1.4.14_elements.csv")
    table = table[table.profile == "quickstart"].set_index(
        "zone", verify_integrity=True
    )
    levels = verified_table(root, "M1.8_applicability/eligibility.csv").set_index(
        "element"
    )
    bulk = {}
    sil = {}
    policies = {}
    reasons = {}
    supply = []
    for el in TRIO:
        source = ns if el == "Ni" else sources
        frame = normalize_population(
            source[(source.snapshot == "end") & (source.element == el)]
        )
        history = ni if el == "Ni" else events
        last = history.iloc[-1]
        status = last[el + "_status"]
        if not frame.status.eq(status).all() or any(
            not frame[k].eq(v).all() for k, v in tag.items() if k in frame
        ):
            raise ValueError("inconsistent population")
        mu = Elements[el]
        expected["bulk_mol"] = expected.mass_kg * expected.zone.map(table[el]) / mu
        metrics(frame, expected=expected)
        check(end.mass_kg, fsum(frame.mass_kg), 1e-10)
        total = fsum(frame.bulk_mol)
        check(last[el + "_bulk_mol"], total, 1e-10)
        bulk[el] = 1000 * mu * total / end.mass_kg
        if el == "Ni":
            for phase in ("core_mol", "mantle_mol"):
                check(last["Ni_" + phase], fsum(frame[phase]), 1e-10)
            sil[el] = (
                1000 * mu * fsum(frame.mantle_mol) / (end.mass_kg * (1 - last.CMF))
            )
            check(last.Ni_ppm, sil[el], 1e-10)
        else:
            check(last[el + "_bulk_ppm"], bulk[el], 1e-10)
            if status != ("blocked" if el == "Mo" else "bulk_only"):
                raise ValueError("unexpected phase permission")
        policies[el] = Eligibility(
            levels.at[el, "level"],
            status,
            closed=True,
            extrapolated=history_flags(history, el),
        )
        reasons[el] = frame.reason.iloc[0]
        for grouping, by in (("zone", ["zone"]), ("batch", ["join_index", "join_Myr"])):
            data = _supply_metrics(frame, by)
            supply.append(
                data.assign(
                    element=el, grouping=grouping, reservoir="whole_planet", **tag
                )
            )
    sets = references(root)
    detail, scores = compare(sil, policies, sets, TRIO)
    detail["phase_reason"] = detail.element.map(reasons)
    detail["mode"] = detail.element.map(levels["mode"])
    detail["model"] = detail.element.map(
        {"Ni": "Ni-native", "Mo": "blocked", "Ru": "mode4"}
    )
    detail["parameter_approved"] = False
    detail["observation_available"] = detail.observation.eq("estimate")
    detail["prediction_available"] = detail.prediction_ppm.notna()
    scores = scores.rename(
        columns={
            "diagnostic_log_rmse": "subset_log_rmse",
            "common_log_rmse": "common_subset_log_rmse",
        }
    )
    scores["joint_log_rmse"] = scores.subset_log_rmse.where(
        scores.diagnostic_n == len(TRIO)
    )
    _, pair = compare(sil, policies, sets, ("Mo", "Ru"))
    scores["Mo_Ru_n"] = pair.diagnostic_n
    scores["Mo_Ru_log_rmse"] = pair.diagnostic_log_rmse.where(pair.diagnostic_n == 2)
    scores["Mo_Ru_reference_n"] = scores.set_id.map(
        detail[detail.element.isin(["Mo", "Ru"])]
        .groupby("set_id")
        .observation_available.sum()
    )
    for r in scores.itertuples():
        obs = detail[detail.set_id == r.set_id]
        scores.loc[r.Index, "observed_elements"] = "|".join(
            obs.loc[obs.observation_available, "element"]
        )
    # All-missing targets must retain numeric columns for downstream finite checks.
    for frame, columns in (
        (detail, ("prediction_ppm", "reference_ppm", "ratio", "residual_dex")),
        (
            scores,
            (
                "subset_log_rmse",
                "common_subset_log_rmse",
                "formal_log_rmse",
                "joint_log_rmse",
                "Mo_Ru_log_rmse",
            ),
        ),
    ):
        for name in columns:
            frame[name] = frame[name].astype(float)
    return (
        _whole(root, bulk).assign(**tag),
        detail.assign(reservoir="silicate", **tag),
        scores.assign(reservoir="silicate", **tag),
        pd.concat(supply, ignore_index=True),
    )
