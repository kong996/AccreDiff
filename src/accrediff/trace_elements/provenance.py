"""Versioned full-merger transfers. Inventories in mol, physical masses in kg."""

from dataclasses import dataclass
from math import fsum

import numpy as np

from .core import check, positive


@dataclass(frozen=True)
class Transfer:
    key: str
    parents: tuple
    u: float
    v: float
    metal: float
    silicate: float

    def __post_init__(self):
        positive(self.u, self.v, 1 - self.u, 1 - self.v, self.metal, self.silicate)
        check(1, self.metal + self.silicate)
        if len(self.parents) not in (0, 2) or len(set(self.parents)) != len(
            self.parents
        ):
            raise ValueError("invalid parent versions")

    def forward(self, core, mantle, incoming):
        if incoming:
            q = self.u * core + mantle
            return (1 - self.u) * core + self.metal * q, self.silicate * q
        q = self.v * mantle
        return core + self.metal * q, (1 - self.v) * mantle + self.silicate * q

    def transpose(self, c, m):
        pool = self.metal * c + self.silicate * m
        return (c, (1 - self.v) * m + self.v * pool), (
            (1 - self.u) * c + self.u * pool,
            pool,
        )


def versions(history, goal, *, complete=True):
    """Resolve reused carrier IDs to single-use state keys in causal order."""
    active = {}
    links = []
    if history.key.duplicated().any() or not history.time_Myr.is_monotonic_increasing:
        raise ValueError("invalid event order or duplicate state")
    seen = set()
    for r in history.itertuples():
        if r.kind == "initial":
            if r.target in seen:
                raise ValueError("reused seed")
            seen.add(r.target)
            links.append(())
        else:
            if (
                r.kind not in ("small", "partial", "global")
                or r.target == r.impactor
                or not {r.target, r.impactor} <= active.keys()
            ):
                raise ValueError("unsupported merger or inactive parent")
            links.append((active.pop(r.target), active.pop(r.impactor)))
        active[r.target] = r.key
    if complete and set(active) != {goal}:
        raise ValueError("incomplete history")
    return history.assign(parents=links)


def _transfer(r, element):
    q = r[element + "_Q"]
    positive(q)
    # Empty pools carry no mass. A dummy normalized column acts only on zero.
    a, b = (r[element + "_p"], r[element + "_p_mantle"]) if q else (1.0, 0.0)
    return Transfer(r["key"], r["parents"], r["u"], r["v"], a, b)


def propagate(events, leaves, element, snapshots):
    """Sparse forward pass and independent adjoint queries for both final phases."""
    bulk = leaves.bulk_mol.to_dict()
    positive(*bulk.values())
    groups = leaves.groupby("carrier_at_cut").groups
    if not leaves.index.is_unique or set(groups) != set(
        events.loc[events.kind == "initial", "target"]
    ):
        raise ValueError("invalid source coverage")
    active = {}
    saved = {}
    totals = {}
    path = []
    seeds = {}
    for r in events.to_dict("records"):
        key = r["key"]
        parents = [active.pop(k) for k in r["parents"]]
        totals[key] = (
            fsum(totals.pop(k) for k in r["parents"])
            if parents
            else fsum(bulk[j] for j in groups[r["target"]])
        )
        check(r[element + "_bulk_mol"], totals[key], 1e-10)
        if r[element + "_status"] == "blocked":
            active[key] = None
            saved.update({label: None for label, k in snapshots.items() if key == k})
            continue
        t = _transfer(r, element)
        path.append(t)
        if parents:
            state = {}
            for incoming, parent in enumerate(parents):
                if parent is None:
                    raise ValueError("lost domain failure")
                for j, (c, m) in parent.items():
                    state[j] = t.forward(c, m, incoming)
        else:
            seeds[r["target"]] = key
            state = {
                j: (bulk[j] * t.metal, bulk[j] * t.silicate)
                for j in groups[r["target"]]
            }
        if parents:
            q = t.v * fsum(x[1] for x in parents[0].values()) + fsum(
                t.u * c + m for c, m in parents[1].values()
            )
        else:
            q = totals[key]
        check(r[element + "_Q"], q, 1e-10)
        for j, pair in state.items():
            check(bulk[j], fsum(pair), 1e-10)
        for i, phase in enumerate(("core", "mantle")):
            check(
                r[element + "_" + phase + "_mol"],
                fsum(x[i] for x in state.values()),
                1e-10,
            )
        active[key] = state
        saved.update({label: state for label, k in snapshots.items() if key == k})
    end = events.iloc[-1]
    final = active[end.key]
    if final is None:
        return saved, {}
    if final.keys() != bulk.keys():
        raise ValueError("incomplete source coverage")
    reverse = {}
    for phase, query in (("core", (1.0, 0.0)), ("mantle", (0.0, 1.0))):
        weights = {end.key: query}
        result = {}
        for t in reversed(path):
            c, m = weights.pop(t.key)
            if t.parents:
                weights.update(zip(t.parents, t.transpose(c, m), strict=True))
            else:
                result[t.key] = c * t.metal + m * t.silicate
        values = {
            j: bulk[j] * result[seeds[carrier]]
            for j, carrier in leaves.carrier_at_cut.items()
        }
        for j, x in values.items():
            check(final[j][int(phase == "mantle")], x, 1e-10)
        check(end[element + "_" + phase + "_mol"], fsum(values.values()), 1e-10)
        reverse["reverse_" + phase + "_mol"] = values
    return saved, reverse


def validate_sources(frame, expected=None):
    """Validate one population before any pandas reduction can skip missing data."""
    if frame.empty:
        raise ValueError("empty sources")
    if "origin" in frame:
        if frame.origin.isna().any() or frame.duplicated(["origin", "zone"]).any():
            raise ValueError("missing or duplicate origin component")
        if "component_fraction" in frame:
            w = frame.component_fraction.to_numpy(dtype=float)
            if (
                not np.isfinite(w).all()
                or (w < 0).any()
                or not np.allclose(
                    frame.groupby("origin").component_fraction.sum(),
                    1.0,
                    rtol=1e-10,
                    atol=0,
                )
            ):
                raise ValueError("incomplete components")
    if expected is not None:
        keys = ["origin", "zone", "carrier_at_cut", "join_index"]
        a = frame.set_index(keys, verify_integrity=True).sort_index()
        b = expected.set_index(keys, verify_integrity=True).sort_index()
        if not a.index.equals(b.index):
            raise ValueError("source coverage")
        for name in ("mass_kg", "bulk_mol", "a0_AU", "join_Myr"):
            if not np.allclose(a[name], b[name], rtol=1e-10, atol=0):
                raise ValueError("source mismatch " + name)
    values = frame[["mass_kg", "bulk_mol"]].to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("invalid bulk inventory")
    phases = frame[["core_mol", "mantle_mol"]].to_numpy(dtype=float)
    absent = np.isnan(phases).all()
    if absent:
        if not frame.status.isin(["blocked", "bulk_only"]).all():
            raise ValueError("unexpected missing phases")
        return
    if frame.status.isin(["blocked", "bulk_only"]).any():
        raise ValueError("unlicensed phase inventory")
    if not np.isfinite(phases).all() or (phases < 0).any():
        raise ValueError("partial or invalid phase inventory")
    if not np.allclose(phases.sum(axis=1), values[:, 1], rtol=1e-10, atol=0):
        raise ValueError("source phase closure")


def metrics(frame, by=(), *, expected=None):
    """One snapshot, one target and one element. Sum amounts before division."""
    keys = ["goal", "element", "snapshot", "status", "simulation", "composition"]
    keys.extend(
        k
        for k in (
            "ru_model",
            "f_lv",
            "model",
            "model_version",
            "run",
            "experiment_id",
            "state_key",
            "oxygen_floor_history",
            "silicate_only_history",
        )
        if k in frame
    )
    if "experiment_id" in frame and (
        frame.experiment_id.isna().any()
        or frame.experiment_id.astype(str).str.strip().eq("").any()
    ):
        raise ValueError("missing experiment identity")
    if frame[keys].drop_duplicates().shape[0] != 1:
        raise ValueError("mixed populations")
    validate_sources(frame, expected)
    cols = ["mass_kg", "bulk_mol", "core_mol", "mantle_mol"]
    out = frame.copy()
    if by:
        out = frame.groupby(list(by), dropna=False, as_index=False)[cols].sum(
            min_count=1
        )
        for field in ("experiment_id", "oxygen_floor_history", "silicate_only_history"):
            if field in frame:
                out[field] = frame[field].iloc[0]
    for col, name in zip(cols, ("mass", "bulk", "core", "mantle"), strict=True):
        total = out[col].sum(min_count=1)
        out[name + "_share"] = out[col] / total if total else float("nan")
    out["retention"] = out.mantle_mol / out.bulk_mol.where(out.bulk_mol > 0)
    out["relative_contribution"] = out.mantle_share / out.mass_share.where(
        out.mass_share > 0
    )
    return out


def bulk_paths(events, leaves, elements, snapshots):
    """Forward union and reverse ancestry for closed, single-product mergers."""
    groups = leaves.groupby("carrier_at_cut").groups
    if not leaves.index.is_unique or set(groups) != set(
        events.loc[events.kind == "initial", "target"]
    ):
        raise ValueError("invalid source coverage")
    amounts = {k: leaves[k + "_mol"].to_dict() for k in elements}
    for values in amounts.values():
        positive(*values.values())
    active = {}
    sums = {}
    ancestry = {}
    forward = {}
    residuals = []
    for r in events.to_dict("records"):
        key = r["key"]
        parents = r["parents"]
        if parents:
            ids = active.pop(parents[0])
            other = active.pop(parents[1])
            if not ids.isdisjoint(other):
                raise ValueError("overlapping source histories")
            if len(ids) < len(other):
                ids, other = other, ids
            ids.update(other)
            a, b = (sums.pop(k) for k in parents)
            sums[key] = {el: a[el] + b[el] for el in elements}
        else:
            ids = set(groups[r["target"]])
            sums[key] = {
                el: fsum(values[j] for j in ids) for el, values in amounts.items()
            }
        ancestry[key] = (parents, r["target"])
        if len(ids) != r["origins"]:
            raise ValueError("origin count")
        errors = {}
        for el, total in sums[key].items():
            expected = r[el + "_bulk_mol"]
            check(expected, total, 1e-10)
            errors[el + "_source_rel"] = (
                abs(total - expected) / expected if expected else 0.0
            )
        residuals.append(errors)
        active[key] = ids
        if key in snapshots.values():
            forward[key] = ids.copy()
    if len(active) != 1 or next(iter(active.values())) != set(leaves.index):
        raise ValueError("incomplete source tree")
    reverse = {}
    for label, key in snapshots.items():
        stack = [key]
        ids = set()
        while stack:
            parents, target = ancestry[stack.pop()]
            if parents:
                stack.extend(parents)
            else:
                ids.update(groups[target])
        if ids != forward[key]:
            raise ValueError("ancestry mismatch")
        for el, values in amounts.items():
            check(
                events.loc[events.key == key, el + "_bulk_mol"].item(),
                fsum(values[j] for j in ids),
                1e-10,
            )
        reverse[label] = ids
    return reverse, residuals


def reverse_snapshot(path, key, carriers):
    """Query both phases at a snapshot. Skip branches outside its ancestry."""
    weights = {key: ((1.0, 0.0), (0.0, 1.0))}
    seeds = {}
    for t, target in reversed(path):
        queries = weights.pop(t.key, None)
        if queries is None:
            continue
        if t.parents:
            left, right = zip(*(t.transpose(*q) for q in queries), strict=True)
            weights[t.parents[0]] = left
            weights[t.parents[1]] = right
        else:
            seeds[target] = [c * t.metal + m * t.silicate for c, m in queries]
    if weights or set(seeds) != set(carriers):
        raise ValueError("incomplete snapshot ancestry")
    return np.array([seeds[k] for k in carriers])
