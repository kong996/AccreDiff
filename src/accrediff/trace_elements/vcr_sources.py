"""V(III)/Cr(II) attribution on complete subtrees; bulk only across gaps."""

from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

from ..constant import M_EARTH_KG
from .core import check
from .nico_sources import _batches, snapshot_keys, stages
from .provenance import Transfer, bulk_paths, metrics, reverse_snapshot, versions
from .vanadium_chromium import VALENCE
from .vcr_history import replay_vcr


def shifted(t, element, delta_iw):
    """One local fixed-KD, fixed-pool perturbation. Never inherited."""
    metal = t.metal * 10 ** (-VALENCE[element] * delta_iw / 4)
    total = metal + t.silicate
    return replace(t, metal=metal / total, silicate=t.silicate / total)


def _coverage(events, leaves):
    """Assign each seed to its first failed product, including inherited failures."""
    seed_counts = leaves.groupby("carrier_at_cut").size().to_dict()
    active = {}
    failed = {}
    counts = []
    for r in events.itertuples():
        if r.parents:
            a, b = (active.pop(k) for k in r.parents)
            count = a[0] + b[0]
            carriers = a[1] | b[1]
        else:
            count = seed_counts[r.target]
            carriers = {r.target}
        counts.append(count)
        if r.status == "blocked":
            if r.local_status == "outside":
                why = "initial_pressure" if not r.parents else "collision_pressure"
            else:
                why = "inherited" if r.inherited else "dependency"
            for i in carriers:
                failed[i] = (r.key, why)
            carriers = set()
        active[r.key] = (count, carriers)
    events["origins"] = counts
    leaves["first_failed_state"] = [
        failed.get(i, (None, None))[0] for i in leaves.carrier_at_cut
    ]
    leaves["coverage"] = [
        failed.get(i, (None, "continuous"))[1] for i in leaves.carrier_at_cut
    ]


def _subtrees(events, leaves, meta):
    leaves = leaves.drop(
        columns=["coverage", "first_failed_state", "V_bulk_share", "Cr_bulk_share"]
    )
    groups = leaves.groupby("carrier_at_cut").indices
    output = []
    sensitivity = []
    for el, n in VALENCE.items():
        amounts = leaves[el + "_bulk_mol"].to_numpy()
        for model in ("base", "S3"):
            path = []
            active = {}
            prefix = model + "_" + el + "_"
            for r in events.itertuples():
                if r.status == "blocked":
                    for parent in r.parents:
                        active.pop(parent, None)
                    continue
                t = Transfer(
                    r.key,
                    r.parents,
                    r.u,
                    r.v,
                    getattr(r, prefix + "p"),
                    getattr(r, prefix + "sil_fraction"),
                )
                path.append((t, r.target))
                if r.parents:
                    (a, c, m), (b, x, y) = [active.pop(k) for k in r.parents]
                    idx = np.concatenate((a, b))
                    left = t.forward(c, m, False)
                    right = t.forward(x, y, True)
                    core, mantle = (
                        np.concatenate(pair) for pair in zip(left, right, strict=True)
                    )
                else:
                    idx = groups[r.target]
                    core = amounts[idx] * t.metal
                    mantle = amounts[idx] * t.silicate
                active[r.key] = (idx, core, mantle)
                total = amounts[idx]
                part = leaves.iloc[idx]
                reverse = (
                    reverse_snapshot(path, r.key, part.carrier_at_cut) * total[:, None]
                )
                if not np.allclose(
                    reverse, np.column_stack((core, mantle)), rtol=1e-10, atol=0
                ):
                    raise ArithmeticError("phase ancestry mismatch")
                if not np.allclose(core + mantle, total, rtol=1e-12, atol=0):
                    raise ArithmeticError("source imbalance")
                check(getattr(r, prefix + "core_mol"), core.sum(), 1e-10)
                check(getattr(r, prefix + "mantle_mol"), mantle.sum(), 1e-10)
                tags = dict(
                    **meta,
                    element=el,
                    model=model,
                    snapshot="subtree",
                    state_key=r.key,
                    state_Myr=r.time_Myr,
                    status=r.status,
                    effective_n=n,
                    branch=getattr(r, el + "_branch"),
                )
                src = part.assign(
                    **tags,
                    bulk_mol=total,
                    core_mol=core,
                    mantle_mol=mantle,
                    reverse_core_mol=reverse[:, 0],
                    reverse_mantle_mol=reverse[:, 1],
                )
                frame = metrics(src)
                output.append(frame)
                if model != "S3" or r.phase == "silicate_only":
                    continue
                for delta in (-1, 1):
                    changed = shifted(t, el, delta)
                    alt = (
                        reverse_snapshot(
                            path[:-1] + [(changed, r.target)],
                            r.key,
                            part.carrier_at_cut,
                        )[:, 1]
                        * total
                    )
                    diff = alt / alt.sum() - mantle / mantle.sum()
                    suffix = "minus1" if delta < 0 else "plus1"
                    frame["mantle_share_delta_" + suffix] = diff
                    frame["retention_delta_" + suffix] = (alt - mantle) / total
                    sensitivity.append(
                        dict(
                            **tags,
                            delta_IW=delta,
                            D_factor=10 ** (-n * delta / 4),
                            inventory_delta=alt.sum() / mantle.sum() - 1,
                            retention_max=np.max(abs((alt - mantle) / total)),
                            share_max=np.max(abs(diff)),
                            zone_max=pd.Series(diff)
                            .groupby(part.zone.to_numpy())
                            .sum()
                            .abs()
                            .max(),
                        )
                    )
    redox = (
        pd.DataFrame(sensitivity)
        if sensitivity
        else pd.DataFrame(columns=["state_key", "element", "delta_IW"])
    )
    return pd.concat(output, ignore_index=True), redox


def trace_vcr(root, goal=4189, *, development=False, extend_low=False):
    """Return events, whole-body snapshots, stages, eligible phases and local redox tests."""
    history, leaves = replay_vcr(
        root, goal, development=development, extend_low=extend_low
    )
    main = pd.read_csv(
        Path(root) / "docs/trace_elements/M1.7_coupling/M1.7.1_main.csv",
        float_precision="round_trip",
    )
    leaves, lgi = _batches(leaves.reset_index(drop=True), main[main.target == goal])
    leaves["mass_kg"] = leaves.mass_Mearth * M_EARTH_KG
    leaves["component_fraction"] = 1.0
    meta = {
        "goal": goal,
        "simulation": "quickstart",
        "composition": "M1.4.14-quickstart",
    }
    if extend_low is True:
        meta["pressure_policy"] = "extend_low"
    events = versions(history, goal).assign(**meta, approved=False)
    keys = snapshot_keys(events, main[main.target == goal], lgi)
    _coverage(events, leaves)
    ids, errors = bulk_paths(
        events,
        leaves.rename(columns={k + "_bulk_mol": k + "_mol" for k in VALENCE}),
        VALENCE,
        keys,
    )
    events = events.assign(**pd.DataFrame(errors).to_dict("list"))
    if extend_low is True:
        # Use the independently checked forward and adjoint transfers, including
        # bypassed metal and the inherited mantle of each incoming body.
        if not events.status.eq("development_only").all():
            raise ValueError("incomplete V/Cr history")
        phases, redox = _subtrees(events, leaves, meta)
        snapshots, contributions = [], []
        for label, key in keys.items():
            part = phases.loc[phases.state_key == key].copy()
            part["snapshot"] = label
            part["reason"] = ""
            joined = (
                leaves
                if label == "end"
                else leaves[leaves.join_index < lgi + int(label == "post")]
            )
            if set(joined.index) != ids[label]:
                raise ValueError("V/Cr join mismatch")
            check(
                events.set_index("key").at[key, "mass_kg"], joined.mass_kg.sum(), 1e-10
            )
            expected = set(joined.origin)
            for (el, model), src in part.groupby(["element", "model"]):
                if set(src.origin) != expected or src.origin.duplicated().any():
                    raise ValueError("incomplete V/Cr ancestry")
                if label == "end":
                    contributions.append(
                        stages(src, lgi).assign(
                            **meta,
                            element=el,
                            model=model,
                            snapshot=label,
                            status="development_only",
                            reason="",
                        )
                    )
            if len(part) != 4 * len(expected):
                raise ValueError("missing V/Cr phase snapshot")
            snapshots.append(part)
        return (
            events,
            pd.concat(snapshots, ignore_index=True),
            pd.concat(contributions, ignore_index=True),
            phases,
            redox,
        )
    lookup = events.set_index("key")
    frames = []
    summaries = []
    for label, key in keys.items():
        row = lookup.loc[key]
        part = (
            leaves
            if label == "end"
            else leaves[leaves.join_index < lgi + int(label == "post")]
        )
        if set(part.index) != ids[label]:
            raise ValueError("join mismatch")
        check(row.mass_kg, part.mass_kg.sum(), 1e-10)
        for el, n in VALENCE.items():
            tags = dict(
                **meta,
                element=el,
                effective_n=n,
                model="bulk",
                snapshot=label,
                status=row.status,
                reason=row.first_cause,
            )
            data = part.drop(columns=["V_bulk_share", "Cr_bulk_share"])
            if label != "end":
                data = data.drop(columns=["coverage", "first_failed_state"])
            frame = data.assign(
                **tags,
                state_key=key,
                state_Myr=row.time_Myr,
                observation_Myr=98.56262833675565
                if label == "end"
                else lookup.at[keys["post"], "time_Myr"],
                bulk_mol=part[el + "_bulk_mol"],
                core_mol=np.nan,
                mantle_mol=np.nan,
            )
            frames.append(metrics(frame))
            if label == "end":
                summaries.append(stages(frame, lgi).assign(**tags))
    phases, redox = _subtrees(events, leaves, meta)
    return (
        events,
        pd.concat(frames, ignore_index=True),
        pd.concat(summaries, ignore_index=True),
        phases,
        redox,
    )
