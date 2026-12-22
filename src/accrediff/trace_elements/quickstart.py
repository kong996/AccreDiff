"""Replay the validated Quickstart 03 + 05 inputs, using 06 only as an oracle."""

from math import fsum, isfinite
from pathlib import Path

import pandas as pd

from ..chemistry import KDCalculator, MolarMassCalculator
from ..constant import M_EARTH_KG
from ..differentiation import ForwardKDOSolver, KD_Params
from .core import CO, NI, Budget, O, check, domain, evolve, fractions, positive

CORE = ("Fe", "Ni", "Si", "O")
MANTLE = ("FeO", "NiO", "SiO2", "MgO", "Al2O3", "CaO")
MASS = {k: MolarMassCalculator().molar_mass(k) for k in CORE + MANTLE}
GOALS = {4189: "planets_1", 2768: "planets_2", 4755: "planets_3"}


def endmembers(tables, docs):
    ratios = pd.read_csv(
        tables / "Meteorites_composition.csv", index_col=0, float_precision="round_trip"
    )

    def load(key):
        data = pd.read_csv(
            docs / "M1.4_mass_budget" / f"M1.4.14_{key}.csv",
            float_precision="round_trip",
        )
        return data[data.profile == "quickstart"].set_index("zone")

    elements = load("elements")
    result = {}
    for zone, row in load("budget").iterrows():
        check(row.major, row.beta * fsum(MASS[k] * ratios[zone][k] for k in MASS))
        ni = row.beta * (ratios[zone].Ni + ratios[zone].NiO)
        check(elements.loc[zone, "Ni"], ni * NI * 1000)
        co = elements.loc[zone, "Co"] / 1000 / CO
        # Reserve exactly one oxygen per Co. Other tracers keep their stress reserve.
        locked = (
            row.eight + row.O_stress + row.other_locked + row.O_unassigned
        ) / 1000 - co * (CO + O)
        result[zone] = Budget(
            1.0,
            row.major / 1000,
            ni,
            co,
            co,
            locked,
            row.S / 1000,
            row.residual_unspecified / 1000,
        )
    return result


def solve(a, b, u, v, p, t, global_k=None, *, kd=None):
    """Native normalized amounts times Earth masses, as in 06."""
    # Keep 06 multiplication order for global impacts (x*k)*0.05.
    q = {}
    locked = {}
    for k in MASS:
        x, y = a[k] * a["m_e"], b[k] * b["m_e"]
        if k in CORE:
            q[k], locked[k] = y * u, x + y * (1 - u)
        else:
            q[k], locked[k] = (
                (x * v if global_k is None else x * global_k * 0.05) + y,
                x * (1 - v),
            )
    if kd is None:
        kd = KDCalculator()
    params = KD_Params(
        q["FeO"] + q["Fe"],
        q["NiO"] + q["Ni"],
        q["SiO2"] + q["Si"],
        q["Fe"] + q["Ni"] + 2 * q["Si"] - q["O"],
        kd.get_KD("Ni", p, t),
        kd.get_KD("Si", p, t),
        q["MgO"],
        2 * q["Al2O3"],
        q["CaO"],
    )
    res = ForwardKDOSolver(
        params, nonneg="clip", enforce_z_box=True, enforce_d_nonneg=True
    ).solve_x_for_KD_O(kd.get_KD("O", p, t), tol=1e-12, max_iter=300, grid_N=400)
    local = dict(
        q,
        FeO=res.x_,
        NiO=res.y_,
        SiO2=res.z_,
        Fe=res.a_,
        Ni=res.b_,
        Si=res.c_,
        O=res.d_,
    )
    check(params.Ni_t, res.b_ + res.y_)
    m = a["m_e"] + b["m_e"]
    return dict({k: (locked[k] + local[k]) / m for k in MASS}, m_e=m), local


def _step(key, bulk, local, budget, p, t, **options):
    positive(*(bulk[k] for k in MASS), bulk["m_e"])
    core = fsum(bulk[k] * MASS[k] for k in CORE)
    total = core + fsum(bulk[k] * MASS[k] for k in MANTLE)
    ni = bulk["Ni"] * MASS["Ni"]
    other = (core - ni) / (total - ni - bulk["NiO"] * MASS["Ni"])
    state, info = evolve(
        key, budget, local, p, t, core / total, other, development=True, **options
    )
    # Reconstruct the actual denominator before the native absolute floor.
    # Keep the original phase amounts for reference replay, including failures.
    metal = fsum(local[k] for k in CORE)
    silicate = fsum(local[k] for k in MANTLE) + local["Al2O3"]
    x = local["FeO"] / silicate if silicate else 0.0
    den = (1.148 * x + 1.319 * x**2) * metal**2
    info.update(
        oxygen_floor=den <= 1e-15,
        oxygen_kd_direct=local["Fe"] * local["O"] / den if den else None,
        major_kg=budget.major,
        locked_kg=budget.locked,
        free_kg=budget.free,
        sulfur_kg=budget.sulfur,
        non_Ni_core_fraction=other,
        Ni_pressure_ok=domain("Ni", p),
        Co_pressure_ok=domain("Co", p),
        local_Ni=local["Ni"],
        local_NiO=local["NiO"],
        key=key,
        native_mass_Mearth=bulk["m_e"],
        local_Fe=local["Fe"],
        local_FeO=local["FeO"],
        Ni_map_delta=(
            state.ni.core / state.ni.total - bulk["Ni"] / (bulk["Ni"] + bulk["NiO"])
        )
        if state.ni.total
        else None,
    )
    return state, info


def _calculator(coefficients):
    """Validate both branches even if the chosen history uses only one."""
    kd = KDCalculator()
    baseline = kd.params["Ni"]
    if coefficients is not None:
        if set(coefficients) != {"Ni", "Co"}:
            raise ValueError("expected Ni and Co branches")
        for element, branches in coefficients.items():
            if len(branches) != 2:
                raise ValueError("expected two pressure branches")
            kd.add_element(element, *branches)
    if not all(
        isfinite(v) for el in ("Ni", "Co") for branch in kd.params[el] for v in branch
    ):
        raise ValueError("nonfinite Ni or Co coefficient")
    return kd, kd.params["Ni"] != baseline


def replay(
    root,
    goal=4189,
    *,
    development=False,
    include_local=False,
    sources=None,
    versioned=False,
    coefficients=None,
    stop=None,
):
    """Replay a full tree or a prefix (no terminal state for a partial tree).

    Ni follows native chemistry even outside pressure support. Co stops at
    unsupported conditions. Neither path authorizes scientific prediction.
    """
    if development is not True:
        raise PermissionError("candidate parameters only")
    # Local to this run. A modified Ni law must also change initial differentiation.
    kd, custom_ni = _calculator(coefficients)
    sheet = GOALS[goal]
    tables = Path(root) / "examples/quickstart/Tables"
    docs = Path(root) / "docs/trace_elements"
    members = endmembers(tables, docs)
    lineage = docs / "M1.7_coupling"
    source = pd.read_csv(lineage / "M1.7.2_sources.csv", float_precision="round_trip")
    source = source[source.goal == goal]
    if sources is not None:
        source = sources.copy()
        if not source.goal.eq(goal).all():
            raise ValueError("wrong goal")
    if source.duplicated(["origin", "zone"]).any():
        raise ValueError("duplicate origin")
    metadata = ["carrier_at_cut", "a0_AU", "join_index", "join_Myr", "raw_line"]
    if (source.groupby("origin")[metadata].nunique(dropna=False) > 1).any().any():
        raise ValueError("inconsistent origin")
    if not source.zone.isin(members).all():
        raise ValueError("unknown composition")
    embryos = pd.read_csv(tables / "03_embryo_bulk_composition.csv").set_index(
        "i", verify_integrity=True
    )
    tree = pd.read_csv(lineage / "M1.7.1_events.csv")
    tree = tree[tree.sheet == sheet]
    events = pd.read_excel(tables / "05_impact_events.xlsx", sheet_name=sheet)
    reference = pd.read_excel(tables / "06_differentiation.xlsx", sheet_name=sheet)
    if stop is not None and (type(stop) is not int or not 0 <= stop <= len(events)):
        raise ValueError("stop must count collisions from zero to the full length")
    active = {}
    rows = []
    if source.empty or source[["origin", "carrier_at_cut"]].isna().any().any():
        raise ValueError("missing source history")
    for carrier, group in source.groupby("carrier_at_cut"):
        native = embryos.loc[carrier].to_dict()
        if custom_ni:
            # Repartition the conserved totals in 03 on its original normalized basis.
            _, local = solve(
                dict(native, m_e=0.0),
                dict(native, m_e=1.0),
                1.0,
                0.0,
                native["P"],
                native["T"],
                kd=kd,
            )
            native.update(local)
        pieces = []
        if group.zone.isna().any() or group.mass_Mearth.isna().any():
            raise ValueError("missing source")
        positive(*group.mass_Mearth)
        for zone in members:
            if (
                abs(native[zone] - fsum(group.loc[group.zone == zone, "mass_Mearth"]))
                > 1e-13
            ):
                raise ValueError("source mismatch")
        for zone, part in group.groupby("zone"):
            mass = fsum(part.mass_Mearth)
            pieces.append(
                Budget(
                    *(
                        value * (mass * M_EARTH_KG)
                        for value in vars(members[zone]).values()
                    )
                )
            )
        state, info = _step(
            f"init-{carrier}",
            native,
            native,
            Budget.combine(pieces),
            native["P"],
            native["T"],
            co_coefficients=kd.params["Co"],
        )
        if include_local:
            info.update({f"local_{k}": native[k] for k in MASS})
        rows.append(
            dict(info, target=carrier, kind="initial", time_Myr=4.928131416837783)
        )
        active[carrier] = native, state
    n_initial = len(rows)
    initial = Budget.combine(s.budget for _, s in active.values())
    for e, r, line in zip(
        events.itertuples(), reference.itertuples(), tree.itertuples(), strict=True
    ):
        if stop is not None and len(rows) - n_initial == stop:
            return None, pd.DataFrame(rows)
        target, impactor = e.target_id, e.impactor_id
        positive(e.Time, line.Myr, e.P_equil, e.T_equil)
        if (
            (target, impactor) != (line.target, line.impactor)
            or r.target_id != target
            or abs(e.Time - line.Myr) > 1e-10
            or e.Time != r.Time
            or e.Time < rows[-1]["time_Myr"]
        ):
            raise ValueError("event mismatch")
        if target == impactor or not {target, impactor} <= active.keys():
            raise ValueError("inactive parent")
        a, left = active[target]
        b, right = active[impactor]
        v, u = fractions(e.events, e.k_mantle)
        native, local = solve(
            a,
            b,
            u,
            v,
            e.P_equil,
            e.T_equil,
            e.k_mantle if e.events == "global" else None,
            kd=kd,
        )
        positive(*(getattr(r, k) for k in native))
        delta = max(abs(native[k] - getattr(r, k)) for k in native)
        if (not custom_ni and delta > 1e-12) or abs(native["m_e"] - r.m_e) > 1e-13:
            raise ValueError(f"06 mismatch {line.raw_line}: {delta}")
        budget = Budget.combine([left.budget, right.budget])
        state, info = _step(
            f"line-{line.raw_line}",
            native,
            local,
            budget,
            e.P_equil,
            e.T_equil,
            co_coefficients=kd.params["Co"],
            parents=(left, right),
            u=u,
            v=v,
        )
        if include_local:
            info.update({f"local_{k}": local[k] for k in MASS})
        rows.append(
            dict(
                info,
                pre_mass_kg=left.budget.kg,
                pre_Ni_core_mol=left.ni.core,
                pre_Ni_mantle_mol=left.ni.mantle,
                pre_Co_core_mol=left.co.core if left.co else None,
                pre_Co_mantle_mol=left.co.mantle if left.co else None,
                target=target,
                impactor=impactor,
                kind=e.events,
                time_Myr=e.Time,
                delta06=delta,
            )
        )
        del active[impactor]
        active[target] = native, state
    if set(active) != {goal}:
        raise ValueError("incomplete history")
    final = active[goal][1]
    for k, x in vars(initial).items():
        check(x, getattr(final.budget, k), 1e-10)
    check(initial.ni, final.ni.total, 1e-10)
    if final.co is not None:
        check(initial.co, final.co.total, 1e-10)
    history = pd.DataFrame(rows)
    if not versioned:
        history = history.drop(columns=["Ni_p_mantle", "Co_p_mantle"], errors="ignore")
    return final, history
