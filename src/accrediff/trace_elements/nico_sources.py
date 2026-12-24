"""Quickstart adapter and stage projections for the Ni and Co development run."""

import json
from hashlib import sha256
from pathlib import Path

import pandas as pd

from ..chemistry import KDCalculator
from ..constant import M_EARTH_KG
from .core import check, positive
from .provenance import metrics, propagate, versions
from .quickstart import _calculator, endmembers, replay


def _experiment(root, goal, recipe, coefficients, *, extend_low=False):
    """Bind snapshots to the effective coefficients and the input file contents."""
    calc, _ = _calculator(coefficients)
    defaults = KDCalculator()
    standard = {el: defaults.params[el] for el in ("Ni", "Co")}
    params = {el: calc.params[el] for el in standard}
    version = "Ni-native/Co-Fischer2017-M01-M02-v2.0.0"
    if standard != params:
        version = "experiment:" + json.dumps(params, sort_keys=True, allow_nan=False)
    digest = sha256(
        json.dumps(
            ["equilibrium-v2", int(goal), recipe, params],
            sort_keys=True,
            allow_nan=False,
        ).encode()
    )
    # Separate the policy even on trees that never visit the pressure gap.
    if extend_low:
        version += "+Co-M01-3.5-to-5-GPa"
        digest.update(b"Co-M01:3.5<P<5:GPa")
    tables = Path(root) / "examples/quickstart/Tables"
    docs = Path(root) / "docs/trace_elements"
    for path in (
        tables / "Meteorites_composition.csv",
        tables / "03_embryo_bulk_composition.csv",
        tables / "05_impact_events.xlsx",
        tables / "06_differentiation.xlsx",
        docs / "M1.4_mass_budget/M1.4.14_budget.csv",
        docs / "M1.4_mass_budget/M1.4.14_elements.csv",
        docs / "Quickstart_KE/sources.csv",
        docs / "M1.7_coupling/M1.7.1_events.csv",
        docs / "M1.7_coupling/M1.7.1_main.csv",
    ):
        digest.update(sha256(path.read_bytes()).digest())
    return {
        "goal": goal,
        "simulation": "quickstart",
        "composition": recipe,
        "model_version": version,
        "experiment_id": digest.hexdigest(),
    }


def _batches(leaves, main):
    mass = leaves.groupby("join_index").mass_Mearth.sum()
    if list(mass.index) != list(range(len(main) + 1)):
        raise ValueError("missing join")
    for r in main.itertuples():
        rows = leaves[leaves.join_index == r.main_index_full]
        if (
            not rows.raw_line.eq(r.raw_line).all()
            or not (rows.join_Myr - r.Myr).abs().le(1e-10).all()
            or rows.origin.nunique() != r.incoming_leaf_count
        ):
            raise ValueError("join mismatch")
    seed = leaves[leaves.join_index == 0]
    if not seed.join_Myr.eq(0).all() or seed.origin.nunique() != 1:
        raise ValueError("invalid seed")
    post = mass.cumsum()
    pre = post.shift(fill_value=0.0)
    gamma = pd.concat([pre, mass], axis=1).min(axis=1) / post
    giant = post[(post >= 0.1) & (gamma >= 0.1) & (gamma < 0.5)]
    lgi = None if giant.empty else int(giant.index[-1])
    return leaves.join(
        pd.DataFrame({"x_pre": pre / post.iloc[-1], "x_post": post / post.iloc[-1]}),
        on="join_index",
    ), lgi


def stages(end, lgi):
    """D17 overlap uses uniform attribution within a discrete mass interval."""
    data = metrics(end)
    rows = []

    def add(scheme, group, weight):
        values = {
            k: (data[k] * weight).sum(min_count=1)
            for k in ("mass_share", "bulk_share", "mantle_share", "core_share")
        }
        rows.append(dict(scheme=scheme, group=group, **values))

    if lgi is not None:
        j = data.join_index
        for label, mask in (("pre", j < lgi), ("LGI", j == lgi), ("post", j > lgi)):
            add("LGI", label, mask)
    for label, a, b in (
        ("I", 0, 0.6),
        ("II", 0.6, 0.995),
        ("III", 0.995, 1),
        ("IIa", 0.6, 0.9),
        ("IIb", 0.9, 0.995),
    ):
        width = (data.x_post.clip(upper=b) - data.x_pre.clip(lower=a)).clip(lower=0)
        add("D17_overlap", label, width / (data.x_post - data.x_pre))
    return pd.DataFrame(rows)


def trace_nico(
    root,
    goal=4189,
    *,
    development=False,
    sources=None,
    coefficients=None,
    stop=None,
    extend_low=False,
):
    """Return versioned events, joint source snapshots and stages.

    extend_low=True permits only the Co M01 development extrapolation
    between 3.5 and 5 GPa. Ni retains its native pressure policy.
    """
    if development is not True:
        raise PermissionError("development only")
    if type(extend_low) is not bool:
        raise TypeError("extend_low must be a bool")
    docs = Path(root) / "docs/trace_elements"
    folder = docs / "M1.7_coupling"
    custom = sources is not None
    if sources is None:
        sources = pd.read_csv(
            docs / "Quickstart_KE/sources.csv", float_precision="round_trip"
        )
        sources = sources[sources.goal == goal]
    leaves = sources.reset_index(drop=True).copy()
    if custom:
        base = pd.read_csv(
            docs / "Quickstart_KE/sources.csv", float_precision="round_trip"
        )
        base = base[base.goal == goal].set_index("origin")
        if set(base.index) != set(leaves.origin):
            raise ValueError("origin coverage")
        for k in ["a0_AU", "carrier_at_cut", "join_index", "raw_line", "join_Myr"]:
            original = leaves.origin.map(base[k])
            if not (
                leaves[k].eq(original) | (leaves[k].isna() & original.isna())
            ).all():
                raise ValueError("origin metadata")
        for origin, mass in leaves.groupby("origin").mass_Mearth.sum().items():
            check(base.at[origin, "mass_Mearth"], mass)
    recipe = "M1.4.14-quickstart"
    if custom:
        recipe += (
            ":"
            + sha256(
                leaves.sort_values(["origin", "zone"]).to_csv(index=False).encode()
            ).hexdigest()
        )
    positive(*leaves.join_Myr, *leaves.mass_Mearth)
    if not leaves.mass_Mearth.gt(0).all():
        raise ValueError("empty component")
    main = pd.read_csv(folder / "M1.7.1_main.csv", float_precision="round_trip")
    main = main[main.target == goal]
    leaves, lgi = _batches(leaves, main)
    leaves["mass_kg"] = leaves.mass_Mearth * M_EARTH_KG
    leaves["component_fraction"] = leaves.mass_kg / leaves.groupby(
        "origin"
    ).mass_kg.transform("sum")
    final, history = replay(
        root,
        goal,
        development=True,
        sources=leaves,
        versioned=True,
        coefficients=coefficients,
        stop=stop,
        include_local=stop is not None,
        extend_low=extend_low,
    )
    meta = _experiment(root, goal, recipe, coefficients, extend_low=extend_low)
    if extend_low:
        meta["extend_low"] = True
        flags = history["Co_extrapolated"]
        if flags.isna().any() or not pd.api.types.is_bool_dtype(flags):
            raise ValueError("unknown Co extrapolation status")
    history = history.assign(**meta, approved=False)
    events = versions(history, goal, complete=final is not None)
    # Propagate the diagnostic along actual ancestry, not by chronological row.
    single = {}
    flagged = {}
    extrapolated = {}
    for event in events.itertuples():
        single[event.key] = event.phase == "silicate_only" or any(
            single[k] for k in event.parents
        )
        flagged[event.key] = event.oxygen_floor or any(
            flagged[k] for k in event.parents
        )
        if extend_low:
            extrapolated[event.key] = event.Co_extrapolated or any(
                extrapolated[k] for k in event.parents
            )
    if extend_low:
        events["Co_extrapolated_history"] = events.key.map(extrapolated)
    events["silicate_only_history"] = events.key.map(single)
    events["oxygen_floor_history"] = events.key.map(flagged)
    if final is None:
        # No unique terminal body yet. Do not infer final contributions.
        return events, pd.DataFrame(), pd.DataFrame()
    keys = snapshot_keys(events, main, lgi)
    members = endmembers(Path(root) / "examples/quickstart/Tables", docs)
    frames = []
    groups = []
    for el in ("Ni", "Co"):
        leaf = leaves.assign(
            bulk_mol=leaves.mass_kg
            * leaves.zone.map({k: getattr(v, el.lower()) for k, v in members.items()})
        )
        saved, reverse = propagate(events, leaf, el, keys)
        for label, key in keys.items():
            r = events.set_index("key").loc[key]
            subset = (
                leaf
                if label == "end"
                else leaf[leaf.join_index < lgi + int(label == "post")]
            )
            check(r.mass_kg, subset.mass_kg.sum(), 1e-10)
            check(r[el + "_bulk_mol"], subset.bulk_mol.sum(), 1e-10)
            state = saved[label]
            if state is not None and set(subset.index) != state.keys():
                raise ValueError("source history mismatch")
            tags = dict(
                **meta,
                element=el,
                status=r[el + "_status"],
                oxygen_floor_history=r.oxygen_floor_history,
                silicate_only_history=r.silicate_only_history,
                snapshot=label,
                reason=str(tuple(x for x in r.blocked if x[0] == el)),
            )
            if extend_low:
                tags["Co_extrapolated_history"] = r.Co_extrapolated_history
            frame = subset.assign(
                **tags,
                state_key=key,
                state_Myr=r.time_Myr,
                observation_Myr=98.56262833675565
                if label == "end"
                else events.set_index("key").at[keys["post"], "time_Myr"],
                core_mol=float("nan"),
                mantle_mol=float("nan"),
            )
            if state is not None:
                frame[["core_mol", "mantle_mol"]] = [state[j] for j in frame.index]
            if label == "end":
                for name, values in reverse.items():
                    frame[name] = pd.Series(values)
                groups.append(stages(frame, lgi).assign(**tags))
            frames.append(metrics(frame))
    return (
        events,
        pd.concat(frames, ignore_index=True),
        pd.concat(groups, ignore_index=True),
    )


def snapshot_keys(events, main, lgi):
    """Attach immutable parent references and locate Quickstart LGI states."""
    joins = main[main.post_cut == 1].set_index("raw_line").main_index_full.to_dict()
    events["main_index"] = events.key.map({f"line-{k}": v for k, v in joins.items()})
    events["target_parent"] = events.parents.map(lambda x: x[0] if x else None)
    events["impactor_parent"] = events.parents.map(lambda x: x[1] if x else None)
    keys = {"end": events.iloc[-1].key}
    if lgi is not None:
        line = main.set_index("main_index_full").loc[lgi]
        if not line.post_cut:
            raise ValueError("no chemistry at pre-cut LGI")
        keys["post"] = f"line-{int(line.raw_line)}"
        keys["pre"] = events.set_index("key").at[keys["post"], "parents"][0]
    return keys
