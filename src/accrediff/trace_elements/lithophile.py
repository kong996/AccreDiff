"""Paired Ti/Hf sensitivity tests on a fully merged tree. No calibrated D implied."""

from math import fsum
from pathlib import Path

import numpy as np
import pandas as pd

from ..constant import M_EARTH_KG, Elements
from .core import NI, check, positive
from .quickstart import MASS, replay
from .tungsten import audit

ELEMENTS = ("Ti", "Hf")


def solve_ratios(d, q, ratio, base=None, *, dual=False, phase="two_phase"):
    """Return metal fractions for both elements, either fixed or jointly iterated."""
    if (
        not np.isfinite(ratio)
        or phase not in ("two_phase", "silicate_only")
        or ratio < 0
        or (ratio == 0) != (phase == "silicate_only")
        or not np.isfinite(d).all()
        or (d < 0).any()
        or not np.isfinite(q).all()
        or (q < 0).any()
    ):
        raise ValueError("invalid Ti/Hf input")

    if phase == "silicate_only":
        # For finite D, D*r/(1 + D*r) is exactly zero at r=0. There is
        # no active metal denominator to iterate in the scaled stress test.
        metal = np.zeros_like(d, dtype=float)
        return (metal, np.ones_like(metal), 0) if dual else (metal, 0)

    def split(r):
        z = d * r
        if not np.isfinite(z).all():
            raise ArithmeticError("invalid D ratio")
        part = z / (1 + z)
        if (part == 1).any() or ((d > 0) & (part == 0)).any():
            raise ArithmeticError("minor phase outside Ti/Hf diagnostic precision")
        return part, 1 / (1 + z) if dual else 1 - part

    p, sil = split(ratio)
    if base is None:
        return (p, sil, 0) if dual else (p, 0)
    m, s = base
    positive(m, s)
    if not s or not m:
        raise ValueError("missing active phase")
    for step in range(1, 65):
        r = (m + (q * p).sum(axis=1, keepdims=True)) / (
            s + (q * sil).sum(axis=1, keepdims=True)
        )
        new, new_sil = split(r)
        if np.max(abs(p - new)) <= 1e-12 and np.max(abs(np.log10(r / ratio))) <= 1e-10:
            return (new, new_sil, step) if dual else (new, step)
        p, sil, ratio = new, new_sil, r
    raise ArithmeticError("Ti/Hf did not converge")


def inputs(root, goal):
    doc = Path(root) / "docs/trace_elements"
    lab = pd.read_csv(
        doc / "M1.3_literature_review/assessments/TiHf_S4.csv",
        float_precision="round_trip",
    )
    leaves = pd.read_csv(
        doc / "Quickstart_KE/sources.csv", float_precision="round_trip"
    )
    leaves = leaves.loc[leaves.goal == goal].reset_index(drop=True)
    data = pd.read_csv(
        doc / "M1.4_mass_budget/M1.4.14_elements.csv", float_precision="round_trip"
    )
    table = data[data.profile == "quickstart"].set_index("zone", verify_integrity=True)
    for el in (*ELEMENTS, "W"):
        leaves[el] = (
            leaves.mass_Mearth * M_EARTH_KG * leaves.zone.map(table[el]) / Elements[el]
        )
        positive(*leaves[el])
    batches = pd.read_csv(doc / "Quickstart_KE/batches.csv")
    batches = batches[batches.goal == goal].set_index("main_event")
    lgi = (
        pd.read_csv(doc / "M1.7_coupling/M1.7.6_reverse.csv")
        .set_index("goal")
        .loc[goal, "LGI_index"]
    )
    return lab, leaves, batches, lgi


def physical_base(row, parents):
    """Diagnostic aggregate scaling. Never add physical mol to raw 03/06 numbers."""
    core = (row["major_kg"] - row["Ni_bulk_mol"] * NI) * row[
        "non_Ni_core_fraction"
    ] + row["Ni_core_mol"] * NI
    major = (core, row["major_kg"] - core)
    if row["phase"] == "silicate_only":
        # Preserve the product's major-phase masses for subsequent impacts.
        return major, None
    if parents:
        (_, m), (b, n) = parents
        participating = m * row["v"] + b * row["u"] + n
    else:
        participating = row["major_kg"]
    scale = 1000 * participating / fsum(row["local_" + k] * MASS[k] for k in MASS)
    metal = fsum(row["local_" + k] for k in ("Fe", "Ni", "Si", "O")) * scale
    co = row["Co_Q"]
    p = row["Co_p"]
    return major, (
        metal + co * p,
        metal / row["native_ratio"] + co * row.get("Co_p_mantle", 1 - p),
    )


def _walk(rows, leaves, ds, coupled, lgi, transfers=None):
    # Active nodes own disjoint leaf arrays; no dense event-by-origin history.
    active = {}
    snapshots = {}
    initial = leaves.groupby("carrier_at_cut").indices
    amounts = leaves[list(ELEMENTS)].to_numpy()
    diagnostic = []
    for row in rows:
        key = row["target"]
        u, v = row["u"], row["v"]
        if row["kind"] == "initial":
            idx = initial[key]
            q = amounts[idx].T[None, :, :]
            locked_c = locked_m = 0.0
            parents = ()
            bound = 0.0
        else:
            a = active.pop(key)
            b = active.pop(row["impactor"])
            if row["key"] == lgi:
                snapshots["pre"] = a
            ia, ca, ma, pa = a
            ib, cb, mb, pb = b
            idx = np.concatenate((ia, ib))
            q = np.concatenate((v * ma, u * cb + mb), axis=2)
            locked_c = np.concatenate((ca, (1 - u) * cb), axis=2)
            locked_m = np.concatenate(((1 - v) * ma, np.zeros_like(mb)), axis=2)
            bound = v * ma.sum(axis=2) + mb.sum(axis=2)
            parents = (pa, pb)
        major, base = physical_base(row, parents) if coupled else (None, None)
        args = (ds, q.sum(axis=2), row["native_ratio"], base if coupled else None)
        if transfers is not None:
            p, sil, steps = solve_ratios(*args, dual=True, phase=row["phase"])
            transfers.append((p, sil))
        else:
            p, steps = solve_ratios(*args, phase=row["phase"])
            sil = 1 - p
        c = locked_c + q * p[:, :, None]
        m = locked_m + q * sil[:, :, None]
        total = amounts[idx].T
        err = np.max(abs(c + m - total) / total)
        if not np.isfinite(err) or err > 1e-12:
            raise ArithmeticError("source imbalance")
        state = idx, c, m, major
        active[key] = state
        if row["key"] == lgi:
            snapshots["post"] = state
        core = c.sum(axis=2)
        mantle = m.sum(axis=2)
        exchange = 2 * (q.sum(axis=2) * sil - bound)
        # Two O per atom reserved in the bulk ledger. Core transfer releases O
        # into the passive mantle pool; no second addition to the mass budget.
        oxygen = 2 * core
        if parents:
            previous = 2 * (ca.sum(axis=2) + cb.sum(axis=2))
        else:
            previous = 2 * q.sum(axis=2)
        if np.any(abs(previous - exchange - oxygen) > 1e-12 * (core + mantle)):
            raise ArithmeticError("passive oxygen mismatch")
        if coupled:
            moved = core @ np.array([Elements[e] / 1000 for e in ELEMENTS])
            U, V = row["U_kg"] - moved, row["V_kg"] + moved
            if np.any(
                np.maximum(0, row["sulfur_kg"] - V) > np.minimum(U, row["sulfur_kg"])
            ):
                raise ArithmeticError("phase capacity")
        diagnostic.append((err, steps, core, mantle, exchange))
    if len(active) != 1 or len(next(iter(active.values()))[0]) != len(leaves):
        raise ValueError("invalid final history")
    snapshots["end"] = next(iter(active.values()))
    return snapshots, diagnostic


def _metrics(leaves, batches, lgi, idx, mantle, reference, e):
    sub = leaves.iloc[idx]
    initial = sub[e].to_numpy()
    a, b = fsum(mantle), fsum(reference)
    delta = mantle / a - reference / b
    retention = np.abs((mantle - reference) / initial)
    frame = pd.DataFrame(
        {
            "delta": delta,
            "zone": sub.zone.values,
            "r": sub.a0_AU.values,
            "join": sub.join_index.values,
        }
    )
    zone = frame.groupby("zone").delta.sum().abs().max()
    radial = frame.groupby("r").delta.sum().cumsum().abs().max()
    by_event = frame.groupby("join").delta.sum()
    # Query the same final-planet mass bins even for LGI snapshots.
    edges = batches.loc[by_event.index]
    x, y = edges.x_pre, edges.x_post
    stage = 0.0
    for lo, hi in [(0, 0.6), (0.6, 0.995), (0.995, 1), (0.6, 0.9), (0.9, 0.995)]:
        w = (np.minimum(y, hi) - np.maximum(x, lo)).clip(lower=0) / (y - x)
        stage = max(stage, abs(fsum(w * by_event)))
    if pd.notna(lgi):
        stage = max(
            stage, by_event.groupby(np.sign(by_event.index - lgi)).sum().abs().max()
        )
    inventory = abs(a - b) / b
    values = (max(retention), max(abs(delta)), zone, radial, stage)
    return {
        "mantle_mol": a,
        "reference_mol": b,
        "inventory_rel": inventory,
        "retention_max": values[0],
        "worst_origin": sub.origin.iloc[retention.argmax()],
        "share_max": values[1],
        "zone_max": zone,
        **{
            f"{z}_share_delta": fsum(delta[sub.zone.values == z])
            for z in ("EF", "EC", "OC", "CI")
        },
        "cdf_max": radial,
        "stage_max": stage,
        "within_budget": inventory <= 0.01 and max(values) <= 0.005,
    }


def replay_tihfw(root, goal=4189, *, development=False, extend_low=False):
    """Optionally use the extended Co history for scaled Ti/Hf sensitivity."""
    return _replay(root, goal, development=development, extend_low=extend_low)


def _replay(root, goal, *, development, collector=None, extend_low=False):
    if development is not True:
        raise PermissionError("development stress tests only")
    _, native = replay(
        root,
        goal,
        development=True,
        include_local=True,
        versioned=collector is not None,
        extend_low=extend_low,
    )
    lab, leaves, batches, lgi = inputs(root, goal)
    rows = native.to_dict("records")
    output = []
    w_active = {}
    for row in rows:
        diagnostics = audit(row)
        row.update(diagnostics)
        i = row["target"]
        if row["kind"] == "initial":
            w_active[i] = fsum(leaves.loc[leaves.carrier_at_cut == i, "W"])
        else:
            w_active[i] += w_active.pop(row["impactor"])
        row["W_bulk_mol"] = w_active[i]
        output.append(
            {
                **{
                    k: row[k]
                    for k in (
                        "key",
                        "target",
                        "kind",
                        "phase",
                        "time_Myr",
                        "P_GPa",
                        "T_K",
                        "mass_kg",
                        "CMF",
                    )
                },
                **diagnostics,
                "W_bulk_mol": w_active[i],
            }
        )
    check(fsum(leaves.W), w_active[goal], 1e-10)
    lgi_key = None
    if pd.notna(lgi):
        line = leaves.loc[leaves.join_index == lgi, "raw_line"].unique()
        if len(line) != 1:
            raise ValueError("ambiguous LGI")
        lgi_key = f"line-{int(line[0])}"
    ds = np.zeros((len(lab) + 1, 2))
    for j, r in enumerate(lab.itertuples(), 1):
        check(r.apparent_DX, r.X_met / r.X_sil)
        ds[j, ELEMENTS.index(r.element)] = r.apparent_DX

    def walk(coupled):
        transfers = [] if collector is not None else None
        snaps, diag = _walk(rows, leaves, ds, coupled, lgi_key, transfers)
        if collector is not None:
            collector(rows, leaves, lab, snaps, transfers, coupled)
        return snaps, diag

    fixed, diag = walk(False)
    coupled = native.Co_p.notna().all()
    if extend_low is True and not coupled:
        raise ValueError("scaled Ti/Hf sensitivity requires complete Co history")
    if coupled:
        dynamic, diag = walk(True)
    reports = []
    cases = list(lab.itertuples())
    for item, (err, steps, c, m, exchange) in zip(output, diag, strict=True):
        for j, case in enumerate(cases, 1):
            el = case.element
            i = ELEMENTS.index(el)
            tag = f"{el}_{case.run}"
            item[tag + "_mantle_mol"] = m[j, i]
            item[tag + "_core_mol"] = c[j, i]
            item[tag + "_net_O_mol"] = exchange[j, i]
        item["W_bulk_ppm"] = item["W_bulk_mol"] * Elements["W"] * 1000 / item["mass_kg"]
        item.update(
            max_balance=err,
            iterations=steps,
            model="scaled" if coupled else "native_fixed",
        )
        for i, e in enumerate(ELEMENTS):
            item[e + "_D0_mantle_mol"] = m[0, i]
            item[e + "_D0_ppm"] = (
                m[0, i] * Elements[e] * 1000 / (item["mass_kg"] * (1 - item["CMF"]))
            )
            item[e + "_D0_core_mol"] = c[0, i]
            item[e + "_max_core_mol"] = max(c[:, i])
            item[e + "_D0_net_O_mol"] = exchange[0, i]
    for snap, (idx, _, m, _) in fixed.items():
        if len(idx) == 0:
            raise ValueError("empty snapshot")
        for j, r in enumerate(lab.itertuples(), 1):
            i = ELEMENTS.index(r.element)
            pairs = [("D0_vs_finite_fixed", m[0, i], m[j, i])]
            if coupled:
                updated = dynamic[snap][2]
                pairs.extend(
                    [
                        ("D0_vs_finite_scaled", updated[0, i], updated[j, i]),
                        ("fixed_vs_scaled", m[j, i], updated[j, i]),
                    ]
                )
            for comparison, a, b in pairs:
                reports.append(
                    dict(
                        goal=goal,
                        snapshot=snap,
                        comparison=comparison,
                        element=r.element,
                        run=r.run,
                        apparent_DX=r.apparent_DX,
                        zero_CS=r.X_C == 0 and r.X_S == 0,
                        **_metrics(leaves, batches, lgi, idx, a, b, r.element),
                    )
                )
    return pd.DataFrame(output), pd.DataFrame(reports)
