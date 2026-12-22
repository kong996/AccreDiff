"""Absolute-mol Jennings fixtures, isolated from planetary compositions."""

from math import fsum

import pandas as pd

from .core import check, positive
from .provenance import propagate, versions


def phase_chain(
    history,
    leaves,
    conditions,
    goal,
    *,
    element,
    oxygen,
    jennings_case,
    collision_case,
    development,
):
    if development is not True:
        raise PermissionError("unapproved phase model")
    if "simulation" in history or "Mo_phase_status" in history or "W_status" in history:
        raise ValueError("fixture only")
    events = versions(history, goal)
    if set(conditions) != set(events.key):
        raise ValueError("incomplete local conditions")
    positive(*leaves.bulk_mol, *leaves.oxygen_mol)
    groups = leaves.groupby("carrier_at_cut").groups
    active = {}
    records = []
    for r in events.itertuples():
        local = conditions[r.key]
        if r.parents:
            (a, x), (b, y) = [active.pop(k) for k in r.parents]
            q = r.v * a.mantle + b.mantle + r.u * b.core
            pair, free, eq = collision_case(
                a, b, u=r.u, v=r.v, available_o=x + y, development=True, **local
            )
        else:
            seed = leaves.loc[groups[r.target]]
            q = fsum(seed.bulk_mol)
            eq = jennings_case(q, development=True, **local)
            pair = eq.phases
            free = fsum(seed.oxygen_mol) - oxygen * pair.mantle
            positive(free)
        active[r.key] = (pair, free)
        check(q, eq.phases.total)
        records.append(
            {
                element + "_Q": q,
                element + "_p": eq.phases.core / q if q else None,
                element + "_p_mantle": eq.phases.mantle / q if q else None,
                element + "_bulk_mol": pair.total,
                element + "_core_mol": pair.core,
                element + "_mantle_mol": pair.mantle,
                "free_O_mol": free,
                "log_KD": eq.log_kd,
                "iterations": eq.evaluations,
                "residual_dex": eq.residual_dex,
            }
        )
    events = events.assign(
        **{element + "_status": "synthetic"}, **pd.DataFrame(records).to_dict("list")
    )
    saved, reverse = propagate(events, leaves, element, {"end": events.iloc[-1].key})
    out = leaves.assign(status="synthetic", element=element)
    out[["core_mol", "mantle_mol"]] = [saved["end"][j] for j in out.index]
    for name, values in reverse.items():
        out[name] = pd.Series(values)
    check(
        fsum(leaves.oxygen_mol),
        events.iloc[-1].free_O_mol + oxygen * fsum(out.mantle_mol),
        1e-10,
    )
    return events, out
