"""Replay the validated Quickstart 03 + 05 inputs, using 06 only as an oracle."""

from math import fsum, isfinite
from pathlib import Path

import pandas as pd

from ..chemistry import KDCalculator, MolarMassCalculator
from ..constant import M_EARTH_KG
from ..strict_quickstart import _equilibrate, coreless_initial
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
    """Mix mol/kg of the whole body times mass in Earth units, as in 06."""
    q = {}
    locked = {}
    for k in MASS:
        x, y = a[k] * a["m_e"], b[k] * b["m_e"]
        if k in CORE:
            q[k], locked[k] = y * u, x + y * (1 - u)
        else:
            q[k], locked[k] = (
                x * v + y,
                x * (1 - v),
            )
    # Only the incoming core can supply metal. Do not infer its absence
    # from the reducing budget or a small participating fraction.
    direct = not any(b[k] for k in CORE)
    if direct and (not b["conserved_zero"] or b["O_L"] != 0):
        raise ValueError("inconsistent coreless impactor")
    if kd is None:
        kd = KDCalculator()
    log = []
    local = _equilibrate(
        q,
        b["O_L"] * b["m_e"] * u,
        b["conserved_zero"],
        p,
        t,
        kd,
        log,
        no_metal_input=direct,
    )
    if direct:
        local["_no_metal_input"] = True
    elif log[0]["phase"] == "silicate_only":
        local["_equilibrium"] = log[0]
    m = a["m_e"] + b["m_e"]
    return (
        dict(
            {k: (locked[k] + local[k]) / m for k in MASS},
            m_e=m,
            O_L=(a["O_L"] * a["m_e"] + b["O_L"] * b["m_e"]) / m,
            conserved_zero=a["conserved_zero"] and b["conserved_zero"],
        ),
        local,
    )


def _step(key, bulk, local, budget, p, t, **options):
    positive(*(bulk[k] for k in MASS), bulk["m_e"])
    core = fsum(bulk[k] * MASS[k] for k in CORE)
    total = core + fsum(bulk[k] * MASS[k] for k in MANTLE)
    # The source budget already includes beta. The 03/06 concentrations
    # therefore require only the body mass, without a second normalization.
    kg = bulk["m_e"] * M_EARTH_KG
    check(budget.kg, kg)
    check(budget.major, kg * (total / 1000))
    check(budget.ni, kg * (bulk["Ni"] + bulk["NiO"]))
    ni = bulk["Ni"] * MASS["Ni"]
    other = (core - ni) / (total - ni - bulk["NiO"] * MASS["Ni"])
    direct = local.get("_no_metal_input", False)
    if direct:
        if any(local[k] for k in CORE) or "_equilibrium" in local:
            raise ValueError("inconsistent metal-free pool")
        options["phase"] = "silicate"
    state, info = evolve(
        key, budget, local, p, t, core / total, other, development=True, **options
    )
    # Initial local values are intensive. Impact pools already include m_e.
    scale = M_EARTH_KG if options.get("parents") else kg
    check(info["Ni_Q"], scale * (local["Ni"] + local["NiO"]))
    check(state.ni.core, kg * bulk["Ni"])
    check(state.ni.mantle, kg * bulk["NiO"])
    if options.get("extend_low") is True:
        info["Co_extrapolated"] = 3.5 < p < 5 and info.get("branch") == "M01"
    phase = local.get("_equilibrium", {}).get("phase", "two_phase")
    metal = fsum(local[k] for k in CORE)
    silicate = fsum(local[k] for k in MANTLE) + local["Al2O3"]
    x = local["FeO"] / silicate if silicate else 0.0
    den = 1.148 * x + 1.319 * x**2
    if direct:
        phase = "silicate_only"
        info.update(
            branch=(
                "direct_mantle_mix" if options.get("parents") else "coreless_initial"
            ),
            logKD=None,
        )
    info.update(
        no_metal_input=direct,
        phase=phase,
        oxygen_floor=False,
        oxygen_kd_direct=(
            (local["Fe"] / metal) * (local["O"] / metal) / den
            if metal and den
            else None
        ),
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
            (state.ni.core / state.ni.total - bulk["Ni"] / (bulk["Ni"] + bulk["NiO"]))
            if state.ni.total
            else None
        ),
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
    extend_low=False,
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
    source = pd.read_csv(
        docs / "Quickstart_KE/sources.csv", float_precision="round_trip"
    )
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
    embryos = pd.read_csv(
        tables / "03_embryo_bulk_composition.csv", float_precision="round_trip"
    ).set_index("i", verify_integrity=True)
    if not (
        pd.api.types.is_bool_dtype(embryos.conserved_zero)
        and embryos.conserved_zero.eq(embryos.O_L.eq(0)).all()
    ):
        raise ValueError("invalid O_L provenance")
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
        if native["CI_ratio"] == 1 and not any(native[z] for z in ("EF", "EC", "OC")):
            if not coreless_initial(native) or not native["conserved_zero"]:
                raise ValueError("stale pure CI inventory: regenerate Quickstart 03")
            if group.loc[group.zone.ne("CI"), "mass_Mearth"].ne(0).any():
                raise ValueError("non-CI material in coreless seed")
            native["_no_metal_input"] = True
        elif not any(native[k] for k in CORE):
            raise ValueError("unverified coreless seed")
        elif custom_ni:
            # Repartition the conserved totals in 03 in mol/kg of the whole body.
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
            extend_low=extend_low,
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
        positive(*(getattr(r, k) for k in (*MASS, "m_e")))
        delta = max(abs(native[k] - getattr(r, k)) for k in (*MASS, "m_e"))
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
            extend_low=extend_low,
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
