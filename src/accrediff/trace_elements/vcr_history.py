"""Pressure-screened Quickstart V/Cr replay and independent local diagnostics."""

from dataclasses import dataclass
from math import fsum, log10
from pathlib import Path

import numpy as np
import pandas as pd

from ..chemistry import KDCalculator
from ..constant import M_EARTH_KG, Elements
from .core import Pair, check, positive, pressure_allowed
from .lithophile import _metrics, physical_base
from .quickstart import CORE, MANTLE, replay
from .vanadium_chromium import (
    VALENCE,
    Local,
    base_log_kd,
    calculation_branch,
    interaction,
    log_d,
    merge,
    merge_silicate,
    pressure,
    solve,
)


@dataclass
class Node:
    bulk: dict
    major: tuple
    lithophile: float
    paths: dict
    causes: tuple


def audit(row, calc, *, extend_low=False):
    """Inspect a local native composition even when a parent phase is unavailable."""
    m = fsum(row["local_" + k] for k in CORE)
    s = fsum(row["local_" + k] for k in MANTLE) + row["local_Al2O3"]
    p, t = row["P_GPa"], row["T_K"]
    phase = row["phase"]
    positive(*(row["local_" + k] for k in CORE + MANTLE))
    if (
        phase not in ("silicate_only", "two_phase")
        or not s
        or (phase == "silicate_only") != (m == 0)
    ):
        raise ValueError("inconsistent native phase")
    info = {
        k: row[k]
        for k in (
            "key",
            "target",
            "impactor",
            "kind",
            "time_Myr",
            "P_GPa",
            "T_K",
            "mass_kg",
            "u",
            "v",
        )
    }
    info.update(
        no_metal_input=row.get("no_metal_input", False),
        phase=phase,
        X_FeO=row["local_FeO"] / s,
    )
    if phase == "silicate_only":
        # A pressure bin remains meaningful without a metal phase. Metal
        # mole fractions, the IW proxy and exchange diagnostics do not.
        info.update(IW_X_native=None, X_O=None, X_Si=None, X_Fe=None)
        for k, n in VALENCE.items():
            info[k + "_branch"] = pressure(k, p)
            info[k + "_effective_n"] = n
        return info, None
    local = Local(
        p, t, m, s, row["local_Fe"], row["local_FeO"], row["local_O"], row["local_Si"]
    )
    iw = local.iw(m, s)
    info.update(
        IW_X_native=iw,
        X_O=local.oxygen / m,
        X_Si=local.silicon / m,
        X_Fe=local.fe / m,
    )
    for k, n in VALENCE.items():
        branch = calculation_branch(k, p, extend_low)
        info[k + "_branch"] = branch
        info[k + "_effective_n"] = n
        if branch not in ("M01", "M02"):
            continue
        base = base_log_kd(k, p, t, extend_low=extend_low)
        diff = abs(base - log10(calc.get_KD(k, p, t)))
        if diff > 1e-10:
            raise ValueError("KDCalculator drift")
        o, si = (
            interaction(k, t, 0, info["X_O"], info["X_Si"])
            if branch == "M02"
            else (0.0, 0.0)
        )
        info.update(
            {
                k + "_base_logKD": base,
                k + "_KD_delta": diff,
                k + "_O_term": o,
                k + "_Si_term": si,
                k + "_S3_dilute": o + si,
                k + "_logDX_dilute": log_d(k, base + o + si, iw),
            }
        )
    return info, local


def reserved(bulk):
    return fsum(bulk[k] * n / 2 for k, n in VALENCE.items())


def advance(row, calc, parents, initial, *, extend_low=False):
    info, native = audit(row, calc, extend_low=extend_low)
    if extend_low is True:
        info["Co_extrapolated"] = row["Co_extrapolated"]
        for k in VALENCE:
            support = pressure(k, row["P_GPa"])
            info[k + "_pressure_bin"] = support
            info[k + "_extrapolated"] = (
                native is not None
                and support in ("below", "gap")
                and info[k + "_branch"] == "M01"
            )
    u, v = row["u"], row["v"]
    if parents:
        a, b = parents
        bulk = {k: a.bulk[k] + b.bulk[k] for k in VALENCE}
        lith = a.lithophile + b.lithophile
        q_lith = v * a.lithophile + b.lithophile
    else:
        bulk = {k: initial[k] for k in VALENCE}
        q_lith = lith = initial["Ti"] + initial["Hf"]
    for k, x in bulk.items():
        info[k + "_bulk_mol"] = x
        info[k + "_bulk_ppm"] = x * Elements[k] * 1000 / row["mass_kg"]
    causes = list(dict.fromkeys(c for parent in parents for c in parent.causes))
    info["inherited"] = bool(causes)
    info["inherited_no_two_phase"] = any(c.endswith(":no_two_phase") for c in causes)
    # replay() verifies the phase certificate in core.evolve. An incomplete
    # ancestry retains its original diagnostic chain, including pressure bins.
    # A complete silicate-only pool never requests a V or Cr exchange law.
    if native is None and causes:
        causes.append(row["key"] + ":no_two_phase")
    info["joint_domain"] = "unverified"
    for k in VALENCE:
        if (native is not None or info["inherited"]) and info[k + "_branch"] not in (
            "M01",
            "M02",
        ):
            causes.append(f"{row['key']}:{k}:{info[k + '_branch']}")
    if not pd.notna(row["Co_p"]) or (
        not row.get("no_metal_input", False)
        and not pressure_allowed("Co", row["P_GPa"], extend_low)
    ):
        causes.append(row["key"] + ":Co_unavailable")
    info["local_status"] = (
        "outside"
        if any(info[k + "_branch"] not in ("M01", "M02") for k in VALENCE)
        else "pressure_ok"
    )
    # Keep pressure coverage distinct from phase availability.
    info["local_phase_status"] = "no_two_phase" if native is None else "two_phase"
    if (
        native is None
        and not causes
        and any(
            set(parent.paths) != {"base", "S3"}
            or any(set(parts) != set(VALENCE) for parts, _ in parent.paths.values())
            for parent in parents
        )
    ):
        causes.append(row["key"] + ":missing_parent_inventory")
    if causes:
        info.update(status="blocked", first_cause=causes[0], cause_count=len(causes))
        return Node(bulk, (), lith, {}, tuple(causes)), info
    # For eligible subtrees use the Stage A3 common-scale mapping. Include
    # previously split Co and the explicit Ti/Hf D=0 diagnostic in the totals.
    if native is None:
        major, _ = physical_base(row, tuple(parent.major for parent in parents))
        info["local_phase_status"] = "silicate_only"
        if row["Co_p"] != 0:
            raise ValueError("inconsistent single-phase cobalt transfer")
    else:
        major, (m, s) = physical_base(
            dict(row, native_ratio=native.metal / native.silicate),
            tuple(parent.major for parent in parents),
        )
        scale = (m - row["Co_Q"] * row["Co_p"]) / native.metal
        local = Local(
            native.p,
            native.t,
            m,
            s + q_lith,
            native.fe * scale,
            native.feo * scale,
            native.oxygen * scale,
            native.silicon * scale,
        )
    paths = {}
    for label in ("base", "S3"):
        if native is None:
            eq = None
            if parents:
                (left, o1), (right, o2) = a.paths[label], b.paths[label]
                for parent, parts, oxygen in ((a, left, o1), (b, right, o2)):
                    for k in VALENCE:
                        check(parent.bulk[k], parts[k].total)
                    check(reserved({k: parts[k].core for k in VALENCE}), oxygen)
                phases, free, net = merge_silicate(
                    left,
                    right,
                    phase=row["phase"],
                    u=u,
                    v=v,
                    free_o=o1 + o2,
                    development=True,
                )
            else:
                # The initial ledger reserves the fully oxidized amount.
                phases = {k: Pair(0, bulk[k]) for k in VALENCE}
                net, free = reserved(bulk), 0.0
        elif parents:
            (left, o1), (right, o2) = a.paths[label], b.paths[label]
            phases, free, eq = merge(
                local,
                left,
                right,
                u=u,
                v=v,
                free_o=o1 + o2,
                development=True,
                corrected=label == "S3",
                extend_low=extend_low,
            )
            net = o1 + o2 - free
        else:
            eq = solve(
                local,
                bulk,
                development=True,
                corrected=label == "S3",
                extend_low=extend_low,
            )
            phases = eq.phases
            net = reserved({k: phases[k].mantle for k in VALENCE})
            free = reserved({k: phases[k].core for k in VALENCE})
        check(reserved(bulk), free + reserved({k: phases[k].mantle for k in VALENCE}))
        moved = fsum(phases[k].core * Elements[k] / 1000 for k in VALENCE)
        if max(0.0, row["sulfur_kg"] - row["V_kg"] - moved) > min(
            row["sulfur_kg"], row["U_kg"] - moved
        ):
            raise ValueError("V/Cr phase capacity")
        paths[label] = (phases, free)
        info[label + "_net_O_mol"] = net
        info[label + "_IW_X"] = eq.iw_x if eq is not None else None
        info[label + "_residual_dex"] = eq.residual_dex if eq is not None else None
        info[label + "_residual_fraction"] = (
            eq.residual_fraction if eq is not None else None
        )
        info[label + "_free_O_mol"] = free
        info[label + "_evaluations"] = eq.evaluations if eq is not None else 0
        for k, pair in phases.items():
            check(bulk[k], pair.total)
            info[f"{label}_{k}_p"] = (
                eq.phases[k].core / eq.phases[k].total if eq is not None else 0
            )
            info[f"{label}_{k}_sil_fraction"] = (
                eq.phases[k].mantle / eq.phases[k].total if eq is not None else 1
            )
            info[f"{label}_{k}_balance_rel"] = (
                abs(pair.total - bulk[k]) / bulk[k] if bulk[k] else 0.0
            )
            info[f"{label}_{k}_core_mol"] = pair.core
            info[f"{label}_{k}_mantle_mol"] = pair.mantle
            info[f"{label}_{k}_logKD"] = eq.log_kd[k] if eq is not None else None
    info.update(status="development_only", cause_count=0)
    return Node(bulk, major, lith, paths, ()), info


def _paired_sources(rows, leaves, doc, goal):
    """Compare phase results only within subtrees with a complete local history."""
    sources = leaves.reset_index(drop=True)
    batches = pd.read_csv(doc / "Quickstart_KE/batches.csv")
    batches = batches[batches.goal == goal].set_index("main_event")
    lgi = (
        pd.read_csv(doc / "M1.7_coupling/M1.7.6_reverse.csv")
        .set_index("goal")
        .loc[goal, "LGI_index"]
    )
    groups = sources.groupby("carrier_at_cut").indices
    active = {}
    for row in rows:
        i = row["target"]
        initial = row["kind"] == "initial"
        if not initial:
            left = active.pop(i, None)
            right = active.pop(row["impactor"], None)
        if row["status"] == "blocked":
            continue
        if initial:
            idx = groups[i]
        else:
            if left is None or right is None:
                raise ValueError("missing source phases")
            idx = np.concatenate((left["idx"], right["idx"]))
        state = {"idx": idx}
        for k in VALENCE:
            total = sources[k].to_numpy()[idx]
            for label in ("base", "S3"):
                name = label + "_" + k
                p = row[name + "_p"]
                sil = row[name + "_sil_fraction"]
                if initial:
                    mantle = total * sil
                    core = total * p
                else:
                    u, v = row["u"], row["v"]
                    # Explicit transfer matrix, independent of scalar recombination.
                    mantle = np.concatenate(
                        (
                            left[name] * ((1 - v) + v * sil),
                            (right[name] + u * right[name + "_core"]) * sil,
                        )
                    )
                state[name] = mantle
                if not initial:
                    core = np.concatenate(
                        (
                            left[name + "_core"] + v * p * left[name],
                            (1 - u + u * p) * right[name + "_core"] + p * right[name],
                        )
                    )
                if (abs(core + mantle - total) > 1e-12 * total).any():
                    raise ArithmeticError("source drift")
                state[name + "_core"] = core
                check(row[name + "_mantle_mol"], fsum(mantle), 1e-10)
                check(row[name + "_core_mol"], fsum(state[name + "_core"]), 1e-10)
            scores = _metrics(
                sources, batches, lgi, idx, state["base_" + k], state["S3_" + k], k
            )
            row.update(
                {
                    k + "_" + field: value
                    for field, value in scores.items()
                    if field
                    in (
                        "inventory_rel",
                        "retention_max",
                        "share_max",
                        "zone_max",
                        "cdf_max",
                        "stage_max",
                    )
                }
            )
        active[i] = state


def replay_vcr(root, goal=4189, *, development=False, extend_low=False):
    if development is not True:
        raise PermissionError("unapproved V/Cr models")
    _, history = replay(
        root, goal, development=True, include_local=True, extend_low=extend_low
    )
    doc = Path(root) / "docs/trace_elements"
    compositions = pd.read_csv(
        doc / "M1.4_mass_budget/M1.4.14_elements.csv", float_precision="round_trip"
    )
    zones = compositions[compositions.profile == "quickstart"].set_index(
        "zone", verify_integrity=True
    )
    leaves = pd.read_csv(
        doc / "Quickstart_KE/sources.csv", float_precision="round_trip"
    )
    leaves = leaves.loc[leaves.goal == goal].copy()
    for k in (*VALENCE, "Ti", "Hf"):
        leaves[k] = (
            leaves.mass_Mearth * M_EARTH_KG * leaves.zone.map(zones[k]) / Elements[k]
        )
        positive(*leaves[k])
    groups = {
        i: {k: fsum(g[k]) for k in (*VALENCE, "Ti", "Hf")}
        for i, g in leaves.groupby("carrier_at_cut")
    }
    rows = []
    active = {}
    calc = KDCalculator()
    for r in history.to_dict("records"):
        i = r["target"]
        parents = (
            () if r["kind"] == "initial" else (active.pop(i), active.pop(r["impactor"]))
        )
        node, info = advance(
            r, calc, parents, None if parents else groups.pop(i), extend_low=extend_low
        )
        active[i] = node
        rows.append(info)
    if groups or set(active) != {goal}:
        raise ValueError("incomplete tree")
    _paired_sources(rows, leaves, doc, goal)
    frame = pd.DataFrame(rows)
    initial = frame[frame.kind == "initial"].set_index("target")
    leaves["initial_P_GPa"] = leaves.carrier_at_cut.map(initial.P_GPa)
    for k in VALENCE:
        check(fsum(leaves[k]), active[goal].bulk[k], 1e-10)
        leaves[k + "_initial_branch"] = leaves.carrier_at_cut.map(
            initial[k + "_branch"]
        )
        leaves[k + "_bulk_share"] = leaves[k] / fsum(leaves[k])
        check(1, fsum(leaves[k + "_bulk_share"]))
    return frame, leaves.rename(columns={k: k + "_bulk_mol" for k in VALENCE}).drop(
        columns=["Ti", "Hf"]
    )


def laboratory(root):
    """Reconstruct archived A3 exchange coefficients. Never use off-range predictions."""
    docs = Path(root) / "docs/trace_elements"
    a = pd.read_csv(
        docs / "M1.3_literature_review/assessments/VCr_A3.csv",
        float_precision="round_trip",
    )
    raw = pd.read_csv(
        docs / "Stage_A_V_Cr/A3_components.csv", float_precision="round_trip"
    )
    data = a.merge(
        raw, on=["row", "element"], how="outer", validate="one_to_one", indicator=True
    )
    if not data["_merge"].eq("both").all():
        raise ValueError("A3 row mismatch")
    result = []
    for r in data.itertuples():
        k = r.element
        branch = pressure(k, r.P_GPa)
        rebuilt = log10(r.X_met / r.X_sil) + VALENCE[k] / 2 * log10(r.X_FeO / r.X_Fe)
        item = {
            "row": r.row,
            "element": k,
            "branch": branch,
            "X_C": r.X_C,
            "published": r.published_logKD,
            "reconstructed": rebuilt,
            "rebuild_error": rebuilt - r.published_logKD,
        }
        if branch in ("M01", "M02"):
            base = base_log_kd(k, r.P_GPa, r.T_K)
            o, si = (
                interaction(k, r.T_K, r.X_met, r.X_O, r.X_Si)
                if branch == "M02"
                else (0.0, 0.0)
            )
            item.update(
                base=base,
                O_term=o,
                Si_term=si,
                corrected=base + o + si,
                base_error=base - r.published_logKD,
                corrected_error=base + o + si - r.published_logKD,
                formula_delta=base + o + si - r.candidate_logKD,
            )
        result.append(item)
    return pd.DataFrame(result)
