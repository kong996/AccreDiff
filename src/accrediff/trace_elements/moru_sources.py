"""Mo and Ru provenance. Keep absolute-mol fixtures separate from native replay."""

from math import fsum
from pathlib import Path

import pandas as pd

from .core import check
from .molybdenum import collision_case, jennings_case
from .moru import replay_moru
from .nico_sources import _batches, snapshot_keys, stages
from .phase_chain import phase_chain
from .provenance import bulk_paths, metrics, versions


def mo_phase_case(history, leaves, conditions, goal, *, development=False):
    """Synthetic Jennings chain only. All inventories and local pools in mol.

    conditions maps state keys to independent local inputs for jennings_case.
    Seed passive oxygen starts unbound. Descendants inherit remaining oxygen.
    """
    return phase_chain(
        history,
        leaves,
        conditions,
        goal,
        element="Mo",
        oxygen=2,
        jennings_case=jennings_case,
        collision_case=collision_case,
        development=development,
    )


def trace_moru(root, goal=4189, *, development=False, ru_mode=None):
    """Return whole-body event checks, joint snapshots and contributions to final bulk."""
    history, leaves = replay_moru(
        root, goal, development=development, ru_mode=ru_mode, include_transfer=True
    )
    main = pd.read_csv(
        Path(root) / "docs/trace_elements/M1.7_coupling/M1.7.1_main.csv",
        float_precision="round_trip",
    )
    main = main[main.target == goal]
    leaves, lgi = _batches(leaves, main)
    meta = {
        "goal": goal,
        "simulation": "quickstart",
        "composition": "M1.4.14-quickstart",
    }
    events = versions(history, goal).assign(
        **meta, approved=False, Ru_status="bulk_only", Mo_status="blocked"
    )
    keys = snapshot_keys(events, main, lgi)
    ids, errors = bulk_paths(events, leaves, ("Mo", "Ru"), keys)
    events = events.assign(**pd.DataFrame(errors).to_dict("list"))
    lookup = events.set_index("key")
    frames = []
    summaries = []
    for label, key in keys.items():
        r = lookup.loc[key]
        part = (
            leaves
            if label == "end"
            else leaves[leaves.join_index < lgi + int(label == "post")]
        )
        if set(part.index) != ids[label]:
            raise ValueError("join history mismatch")
        check(r.mass_kg, fsum(part.mass_kg), 1e-10)
        for el in ("Mo", "Ru"):
            tags = dict(
                **meta,
                element=el,
                status=r[el + "_status"],
                snapshot=label,
                reason="missing_Na2O|missing_NBO_T|missing_Huang_activity|joint_domain_unknown"
                if el == "Mo"
                else "mode4",
            )
            src = part.drop(
                columns=["Mo_bulk_share", "Ru_bulk_share", "Mo_mol", "Ru_mol"]
            ).assign(
                **tags,
                state_key=key,
                state_Myr=r.time_Myr,
                component_fraction=1.0,
                observation_Myr=98.56262833675565
                if label == "end"
                else lookup.at[keys["post"], "time_Myr"],
                bulk_mol=part[el + "_mol"],
                core_mol=float("nan"),
                mantle_mol=float("nan"),
            )
            for zone, total in src.groupby("zone").bulk_mol.sum().items():
                check(r[f"{el}_{zone}_mol"], total, 1e-10)
            frames.append(metrics(src))
            if label == "end":
                summaries.append(stages(src, lgi).assign(**tags))
    return (
        events,
        pd.concat(frames, ignore_index=True),
        pd.concat(summaries, ignore_index=True),
    )
