"""Full merger Mo and Mode 4 Ru ledgers. No phase allocation from incomplete inputs."""

from math import fsum
from pathlib import Path

import pandas as pd

from ..constant import M_EARTH_KG, Elements
from .core import check, positive
from .molybdenum import activities, filters
from .quickstart import CORE, MANTLE, MASS, replay

ZONES = ("EF", "EC", "OC", "CI")


def audit_local(row):
    """Dilute-Mo diagnostic on native Fe–Ni–Si–O, no assumed Na or NBO/T."""
    metal = {k: row["local_" + k] for k in CORE}
    oxide = {k: row["local_" + k] * MASS[k] for k in MANTLE}
    positive(*metal.values(), *oxide.values())
    M = fsum(metal.values())
    S = fsum(oxide.values())
    phase = row["phase"]
    if (
        phase not in ("silicate_only", "two_phase")
        or not S
        or (phase == "silicate_only") != (M == 0)
    ):
        raise ValueError("inconsistent native phase")
    if phase == "silicate_only":
        # The silicate mass and bulk ledgers remain defined. A zero metal
        # inventory does not define mole fractions, even for absent solutes.
        return {
            "phase": phase,
            **{"X_" + k: None for k in (*CORE, "C", "S", "Mo")},
            "FeO_wt_native": 100 * oxide["FeO"] / S,
            "Jennings_flags": "no_two_phase|missing_Na2O|joint_domain_unknown",
            "Huang_flags": "no_two_phase|missing_NBO_T|missing_Huang_activity|joint_domain_unknown",
            "Mo_phase_status": "blocked",
        }
    x = {k: v / M for k, v in metal.items()}
    x.update(C=0.0, S=0.0, Mo=0.0)
    feo = 100 * oxide["FeO"] / S
    flags = filters(x, feo, None)
    result = {
        "phase": phase,
        **{"X_" + k: v for k, v in x.items()},
        "FeO_wt_native": feo,
        "Jennings_flags": "|".join((*flags, "joint_domain_unknown")),
        "Huang_flags": "missing_NBO_T|missing_Huang_activity|joint_domain_unknown",
        "Mo_phase_status": "blocked",
    }
    # Evaluate the interaction model only. Never evaluate a regression or
    # propagate a phase result on these unqualified planetary compositions.
    if x["Fe"] > 0.75:
        fe, mo = activities(row["T_K"], x)
        result.update(log_gamma_Fe=fe, log_gamma_Mo=mo, delta_logKD_dilute=2 * fe - mo)
    return result


def sources(root, goal):
    docs = Path(root) / "docs/trace_elements"
    table = pd.read_csv(
        docs / "M1.4_mass_budget/M1.4.14_elements.csv", float_precision="round_trip"
    )
    composition = table[table.profile == "quickstart"].set_index(
        "zone", verify_integrity=True
    )
    raw = pd.read_csv(
        docs / "M1.7_coupling/M1.7.2_sources.csv", float_precision="round_trip"
    )
    leaves = raw.loc[raw.goal == goal].copy()
    if leaves.empty or leaves.origin.duplicated().any() or leaves.origin.isna().any():
        raise ValueError("invalid leaf history")
    leaves["mass_kg"] = leaves.mass_Mearth * M_EARTH_KG
    for el in ("Mo", "Ru"):
        # g/kg and g/mol. Both elements are already included in locked mass.
        mol = leaves.mass_kg * leaves.zone.map(composition[el]) / Elements[el]
        positive(*mol)
        leaves[el + "_mol"] = mol
        leaves[el + "_bulk_share"] = mol / fsum(mol) if fsum(mol) else float("nan")
    return leaves


def replay_moru(
    root, goal=4189, *, development=False, ru_mode=None, include_transfer=False
):
    """Explicit opt-in, fixed Quickstart sulfur- and carbon-free validation."""
    if development is not True:
        raise PermissionError("candidate diagnostics only")
    if ru_mode != 4:
        raise ValueError("select Ru mode 4 explicitly")
    _, history = replay(root, goal, development=True, include_local=True)
    leaves = sources(root, goal)
    groups = {k: g for k, g in leaves.groupby("carrier_at_cut")}
    active = {}
    output = []
    for row in history.to_dict("records"):
        i = row["target"]
        if row["kind"] == "initial":
            group = groups.pop(i)
            amounts = {
                (el, z): fsum(group.loc[group.zone == z, el + "_mol"])
                for el in ("Mo", "Ru")
                for z in ZONES
            }
            count = len(group)
        else:
            a, n = active.pop(i)
            b, m = active.pop(row["impactor"])
            amounts = {k: a[k] + b[k] for k in a}
            count = n + m
        active[i] = amounts, count
        item = {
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
            )
        }
        if include_transfer:
            item.update(u=row["u"], v=row["v"])
        item.update(audit_local(row))
        item.update(goal=goal, origins=count, Ru_mode=4)
        for el in ("Mo", "Ru"):
            total = fsum(amounts[el, z] for z in ZONES)
            if row["kind"] == "initial":
                before = fsum(group[el + "_mol"])
            else:
                before = fsum(a[el, z] for z in ZONES) + fsum(b[el, z] for z in ZONES)
            check(before, total)
            item[el + "_balance_rel"] = abs(total - before) / before if before else 0.0
            item[el + "_bulk_mol"] = total
            item[el + "_bulk_ppm"] = total * Elements[el] * 1000 / row["mass_kg"]
            for z in ZONES:
                item[f"{el}_{z}_mol"] = amounts[el, z]
        if (
            sum(item[e + "_bulk_mol"] * Elements[e] / 1000 for e in ("Mo", "Ru"))
            > row["locked_kg"]
        ):
            raise ValueError("Mo and Ru exceed locked reservoir")
        output.append(item)
    if groups or set(active) != {goal} or active[goal][1] != len(leaves):
        raise ValueError("incomplete merger tree")
    for el in ("Mo", "Ru"):
        check(fsum(leaves[el + "_mol"]), output[-1][el + "_bulk_mol"], 1e-10)
        if output[-1][el + "_bulk_mol"]:
            check(1, fsum(leaves[el + "_bulk_share"]), 1e-10)
        for zone in ZONES:
            check(
                fsum(leaves.loc[leaves.zone == zone, el + "_mol"]),
                active[goal][0][el, zone],
                1e-10,
            )
    return pd.DataFrame(output), leaves
