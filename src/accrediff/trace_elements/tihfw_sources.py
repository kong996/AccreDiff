"""Source-resolved Ti/Hf paired stress tests and isolated W(VI) validation."""

from pathlib import Path

import numpy as np
import pandas as pd

from ..constant import M_EARTH_KG
from .core import check
from .lithophile import ELEMENTS, _replay
from .nico_sources import _batches, snapshot_keys, stages
from .phase_chain import phase_chain
from .provenance import Transfer, bulk_paths, metrics, reverse_snapshot, versions
from .tungsten import collision_case, jennings_case


def w_phase_case(history, leaves, conditions, goal, *, development=False):
    """Synthetic W(VI) only. Three mol passive O per mol silicate W."""
    return phase_chain(
        history,
        leaves,
        conditions,
        goal,
        element="W",
        oxygen=3,
        jennings_case=jennings_case,
        collision_case=collision_case,
        development=development,
    )


def trace_tihfw(root, goal=4189, *, development=False):
    """One chemistry replay. Return events, sources, end stages and paired diagnostics."""
    if development is not True:
        raise PermissionError("development only")
    folder = Path(root) / "docs/trace_elements/M1.7_coupling"
    main = pd.read_csv(folder / "M1.7.1_main.csv", float_precision="round_trip")
    main = main[main.target == goal]
    frames = []
    summaries = []
    meta = {
        "goal": goal,
        "simulation": "quickstart",
        "composition": "M1.4.14-quickstart",
    }

    base_tree = None

    def collect(rows, leaves, lab, snaps, transfers, coupled):
        nonlocal base_tree
        tree = versions(pd.DataFrame(rows), goal)
        leaves, lgi = _batches(leaves, main)
        leaves["mass_kg"] = leaves.mass_Mearth * M_EARTH_KG
        leaves["component_fraction"] = 1.0
        keys = snapshot_keys(tree, main, lgi)
        lookup = tree.set_index("key")
        if not coupled:
            tree["origins"] = 0
            counts = leaves.groupby("carrier_at_cut").size().to_dict()
            for i, r in enumerate(tree.itertuples()):
                if r.parents:
                    counts[r.target] += counts.pop(r.impactor)
                tree.at[i, "origins"] = counts[r.target]
            ids, errors = bulk_paths(
                tree, leaves.rename(columns={"W": "W_mol"}), ("W",), keys
            )
            tree["W_source_rel"] = [x["W_source_rel"] for x in errors]
            base_tree = tree
        cases = [(0, el, "D0", 0.0) for el in ELEMENTS] if not coupled else []
        cases.extend(
            (j, r.element, str(r.run), r.apparent_DX)
            for j, r in enumerate(lab.itertuples(), 1)
        )
        if not coupled:
            cases.append((0, "W", "bulk", np.nan))
        for j, el, run, d in cases:
            model = (
                "bulk"
                if el == "W"
                else "D0"
                if not j
                else "scaled"
                if coupled
                else "fixed"
            )
            if el != "W":
                i = ELEMENTS.index(el)
                path = []
                for r, (p, sil) in zip(tree.itertuples(), transfers, strict=True):
                    metal = p[j, i]
                    if r.phase == "silicate_only" and (metal != 0 or sil[j, i] != 1):
                        raise ArithmeticError("single-phase Ti/Hf transfer mismatch")
                    path.append(
                        (
                            Transfer(r.key, r.parents, r.u, r.v, metal, sil[j, i]),
                            r.target,
                        )
                    )
            for label, (idx, c, m, _) in snaps.items():
                key = keys[label]
                r = lookup.loc[key]
                part = leaves.iloc[idx]
                expected = (
                    leaves
                    if label == "end"
                    else leaves[leaves.join_index < lgi + int(label == "post")]
                )
                if set(idx) != set(expected.index):
                    raise ValueError("join mismatch")
                check(r.mass_kg, part.mass_kg.sum(), 1e-10)
                tags = dict(
                    **meta,
                    element=el,
                    snapshot=label,
                    model=model,
                    run=run,
                    apparent_DX=d,
                    status="blocked" if el == "W" else "sensitivity",
                    reason="missing_Na2O|missing_NBO_T|missing_Huang_activity|joint_domain_unknown"
                    if el == "W"
                    else "",
                )
                frame = part.drop(columns=["Ti", "Hf", "W"]).assign(
                    **tags,
                    bulk_mol=part[el],
                    state_key=key,
                    state_Myr=r.time_Myr,
                    observation_Myr=98.56262833675565
                    if label == "end"
                    else lookup.at[keys["post"], "time_Myr"],
                    core_mol=np.nan,
                    mantle_mol=np.nan,
                )
                if el == "W":
                    if set(idx) != ids[label]:
                        raise ValueError("W history mismatch")
                else:
                    forward = np.column_stack((c[j, i], m[j, i]))
                    reverse = (
                        reverse_snapshot(path, key, part.carrier_at_cut)
                        * part[el].to_numpy()[:, None]
                    )
                    if not np.allclose(forward, reverse, atol=0, rtol=1e-10):
                        raise ArithmeticError("adjoint mismatch")
                    frame[["core_mol", "mantle_mol"]] = forward
                    frame[["reverse_core_mol", "reverse_mantle_mol"]] = reverse
                if label == "end":
                    summaries.append(stages(frame, lgi).assign(**tags))
                frames.append(metrics(frame))

    events, reports = _replay(root, goal, development=True, collector=collect)
    tree = base_tree
    events = events.assign(**meta, approved=False)
    for col in (
        "impactor",
        "u",
        "v",
        "main_index",
        "target_parent",
        "impactor_parent",
        "origins",
        "W_source_rel",
    ):
        events[col] = tree[col]
    for a, b in zip(events.W_bulk_mol, tree.W_bulk_mol, strict=True):
        check(a, b, 1e-10)
    return (
        events,
        pd.concat(frames, ignore_index=True),
        pd.concat(summaries, ignore_index=True),
        reports,
    )
