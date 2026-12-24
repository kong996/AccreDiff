"""Stage A development acceptance. References never supply the partition fractions."""

import csv
from math import fsum, nextafter
from pathlib import Path

import pandas as pd
import pytest

from accrediff.constant import M_EARTH_KG
from accrediff.trace_elements import (
    Budget,
    Pair,
    State,
    co_split,
    evolve,
    fractions,
    replay,
)
from accrediff.trace_elements.core import CO, NI, O, check
from accrediff.trace_elements.quickstart import endmembers

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "docs/trace_elements"
LOCAL = {"Ni": 3.0, "NiO": 1.0, "Fe": 2.0, "FeO": 1.0}


def make(ni=1.0, co=1.0, oxygen=1.0):
    return Budget(1, 0.5, ni, co, oxygen, 0.1, 0.05, 0.35 - co * CO - oxygen * O)


def init(name, p=10, budget=None, **kw):
    return evolve(
        name, budget or make(), LOCAL, p, 2500, 0.3, 0.3, development=True, **kw
    )


def merge(a, b, u=0.3, v=0.4):
    return evolve(
        "event",
        Budget.combine((a.budget, b.budget)),
        LOCAL,
        10,
        2500,
        0.3,
        0.3,
        parents=(a, b),
        u=u,
        v=v,
        development=True,
    )


def cases():
    with (DOC / "M1.10_freeze/Co_oracle.csv").open() as f:
        return list(csv.DictReader(f))


@pytest.mark.parametrize("row", cases())
def test_co_oracle(row):
    args = [float(row[k]) for k in ["Co_mol", "P_GPa", "T_K", "Fe_mol", "FeO_mol"]]
    if row["branch"] == "reject":
        with pytest.raises(ValueError, match="pressure"):
            co_split(*args, development=True)
        return
    x, L = co_split(*args, development=True)
    assert L == pytest.approx(float(row["log10_KD"]), abs=1e-10)
    assert x.core == pytest.approx(float(row["Co_metal_mol"]), rel=1e-12)
    assert x.mantle == pytest.approx(float(row["Co_sil_mol"]), rel=1e-12)


def test_permission():
    with pytest.raises(PermissionError):
        co_split(1, 2, 2000, 1, 1)
    with pytest.raises(PermissionError):
        replay(ROOT)
    with pytest.raises(PermissionError):
        evolve("id", make(), LOCAL, 10, 2500, 0.3, 0.3)


@pytest.mark.parametrize(
    "p", [nextafter(3.5, 5), nextafter(5, 3), nextafter(100, 101), -1, float("nan")]
)
def test_pressure_edges(p):
    with pytest.raises(ValueError):
        co_split(1, p, 2000, 1, 1, development=True)


def test_minor_phase():
    pair, _ = co_split(1e100, 0, 5, 1, 1, development=True)
    assert pair.mantle == pytest.approx(10**-260.36, rel=1e-10, abs=0)
    with pytest.raises(ArithmeticError):
        co_split(1, 0, 5, 1, 1, development=True)


@pytest.mark.parametrize(
    "kind,k,v,u",
    [("small", None, 0, 0.7), ("partial", 0.4, 0.4, 0.3), ("global", 0.4, 0.02, 0.7)],
)
def test_split(kind, k, v, u):
    assert fractions(kind, k) == pytest.approx((v, u))
    a, _ = init("a", 2)
    b, _ = init("b", 8)
    state, d = merge(a, b, u, v)
    for el, prob in [("Ni", 0.75), ("Co", d["Co_p"])]:
        left, right, y = [getattr(s, el.lower()) for s in (a, b, state)]
        assert y.core == pytest.approx(
            left.core
            + v * prob * left.mantle
            + (1 - u + u * prob) * right.core
            + prob * right.mantle,
            rel=1e-12,
        )
        check(left.total + right.total, y.total)
    assert d["O_before"] - d["O_after"] == pytest.approx(d["net_O_mol"], abs=1e-12)
    assert d["S_core_min"] <= d["S_core_max"]
    assert a.ni == Pair(0.75, 0.25)


@pytest.mark.parametrize(
    "kind,k", [("partial", None), ("global", -1), ("partial", 1.1), ("hit-and-run", 1)]
)
def test_invalid(kind, k):
    with pytest.raises(ValueError):
        fractions(kind, k)


def test_gap_isolation_and_restart():
    a, _ = init("a", 4)
    b, _ = init("b")
    saved = State(a.budget, a.ni, a.co, a.blocked)
    c, d = merge(saved, b)
    assert c.co is None and d["Ni_status"] == "development"
    assert c.blocked == (("Co", "a", "pressure"),)
    assert "Co_ppm" not in d
    assert merge(a, b) == (c, d)
    with pytest.raises(ValueError):
        merge(a, a)


def test_invalid_inventory():
    with pytest.raises(ValueError):
        init("bad", budget=make(oxygen=0))
    with pytest.raises(ValueError):
        evolve("bad", make(), LOCAL, 10, 2500, 0.01, 0.9, development=True)
    with pytest.raises(ValueError):
        Pair(-1, 1)
    with pytest.raises(ValueError):
        check(0, 1e-300)
    with pytest.raises(ValueError):
        check(1, 1 + 2e-12)
    x, d = evolve(
        "bad", make(), {"Ni": 1, "NiO": 0}, 1, 2500, 0.3, 0.3, development=True
    )
    assert x.co is None and d["blocked"][0][-1] == "missing Fe exchange"


def test_zero_and_single():
    a, d = init("z", 4, make(0, 0, 0))
    assert a.co == a.ni == Pair(0, 0) and "Ni_p" not in d
    b, _ = init("b", phase="silicate")
    assert b.co == Pair(0, 1)
    c, _ = init("c", phase="metal")
    assert c.ni == Pair(1, 0)
    y, d = merge(b, c, u=0, v=0)
    assert y.co == Pair(1, 1) and "logKD" not in d


def test_zone_closure():
    zones = endmembers(ROOT / "examples/quickstart/Tables", DOC)
    assert set(zones) == {"EF", "EC", "OC", "CI"}
    for z in zones.values():
        assert z.oxygen == z.co
        assert z.kg == 1
        assert z.major > 0.6


@pytest.mark.parametrize(
    "goal,n,m,ni,co",
    [(4189, 143, 142, 0, 0), (2768, 97, 96, 5, 12), (4755, 27, 26, 0, 4)],
)
def test_real(goal, n, m, ni, co, inventory_reference):
    s, d = replay(ROOT, goal, development=True, versioned=True)
    assert len(d) == n + m and sum(d.kind == "initial") == n
    assert (~d.Ni_pressure_ok).sum() == ni and (~d.Co_pressure_ok).sum() == co
    assert d.delta06.max() < 1e-13
    assert d.Ni_map_delta.notna().all() and d.Ni_map_delta.abs().max() < 1e-12
    # With beta, 03 and 06 now supply mol/kg of the whole body. Check
    # absolute phase inventories independently of the exchange-law oracle.
    tables = ROOT / "examples/quickstart/Tables"
    initial = pd.read_csv(
        tables / "03_embryo_bulk_composition.csv", float_precision="round_trip"
    ).set_index("i")
    sheet = {4189: "planets_1", 2768: "planets_2", 4755: "planets_3"}[goal]
    history = pd.read_excel(tables / "06_differentiation.xlsx", sheet_name=sheet)
    native = pd.concat([initial.loc[d.loc[d.kind == "initial", "target"]], history])
    for body, row in zip(native.itertuples(), d.itertuples(), strict=True):
        kg = body.m_e * M_EARTH_KG
        check(kg, row.mass_kg)
        check(kg * body.Ni, row.Ni_core_mol)
        check(kg * body.NiO, row.Ni_mantle_mol)
    assert d.Ni_balance_rel.max() <= 1e-12 and d.Co_balance_rel.max() <= 1e-12
    assert d.iloc[-1].Ni_status == ("native_only" if ni else "development")
    ref, _ = inventory_reference(goal, "Ni")
    for x in ref[ref.goal == goal].itertuples():
        end = x.snapshot == "end"
        r = d.iloc[-1] if end else d[(d.time_Myr - x.time_Myr).abs() < 1e-10].iloc[0]
        prefix = "pre_" if x.snapshot == "pre" else ""
        assert abs(r[prefix + "mass_kg"] / M_EARTH_KG - x.mass_Mearth) < 1e-13
        for side in ["core", "mantle"]:
            assert (
                abs(
                    r[prefix + "Ni_" + side + "_mol"] * NI / M_EARTH_KG
                    - getattr(x, "Ni_" + side + "_Mearth")
                )
                < 1e-15
            )
    if co:
        assert s.co is None and pd.isna(d.iloc[-1].Co_ppm)
        assert (
            "Co",
            "init-" + ("61" if goal == 2768 else "4755"),
            "pressure",
        ) in s.blocked
        return
    assert not s.blocked and d.Co_ppm.notna().all()
    assert (d.S_core_min <= d.S_core_max).all()
    assert d.iloc[-1].Ni_ppm == pytest.approx(1657.6411646456781, rel=1e-10)
    assert d.iloc[-1].Co_ppm == pytest.approx(90.49528723210435, rel=1e-10)
    # Independent S4 with arbitrary phase totals, reconstructed via exchange KD.
    for row in d.itertuples():
        if row.phase == "silicate_only":
            assert row.no_metal_input and pd.isna(row.logKD)
            assert row.branch == (
                "coreless_initial" if row.kind == "initial" else "direct_mantle_mix"
            )
            assert row.Ni_p == row.Co_p == 0
            assert row.Co_p_mantle == 1 and pd.isna(row.oxygen_kd_direct)
            continue
        kd = 10**row.logKD
        D = kd * (row.local_Fe / 7) / (row.local_FeO / 13)
        assert abs(D * 7 / (13 + D * 7) - row.Co_p) < 1e-12
    check(s.co.mantle, fsum(d.net_O_mol), 1e-10)


def test_4189_independent_co_history():
    """Recover local Fe by subtracting bypass from archived 06, without solve()."""
    from accrediff.chemistry import KDCalculator

    tables = ROOT / "examples/quickstart/Tables"
    initial = pd.read_csv(
        DOC / "Quickstart_KE/initial.csv", float_precision="round_trip"
    ).set_index("carrier")
    native = pd.read_csv(tables / "03_embryo_bulk_composition.csv").set_index("i")
    archived = pd.read_excel(tables / "06_differentiation.xlsx")
    events = pd.read_csv(DOC / "M1.7_coupling/M1.7.3_events.csv").query(
        "sheet=='planets_1'"
    )
    _, rows = replay(ROOT, 4189, development=True)
    solver = KDCalculator()

    def mantle(q, a, x, p, t):
        if a == 0:
            return q
        return q * x / (x + a * solver.get_KD("Co", p, t))

    bodies = {}
    for row in rows[rows.kind == "initial"].itertuples():
        body = native.loc[row.target]
        ref = initial.loc[row.target]
        q = ref.leaf_mass_Mearth * M_EARTH_KG * ref.Co_bulk_g_per_kg / (1000 * CO)
        m = mantle(q, body.Fe, body.FeO, body.P, body["T"])
        bodies[row.target] = (body, q - m, m)
        check(m, row.Co_mantle_mol, 1e-10)
    for e, bulk, row in zip(
        events.itertuples(),
        archived.itertuples(),
        rows[rows.kind != "initial"].itertuples(),
        strict=True,
    ):
        a, c, m = bodies[e.target]
        b, d, n = bodies.pop(e.impactor)
        u, v = e.impactor_core, e.target_mantle
        fe = bulk.Fe * bulk.m_e - a.Fe * a.m_e - (1 - u) * b.Fe * b.m_e
        feo = bulk.FeO * bulk.m_e - (1 - v) * a.FeO * a.m_e
        if b.Fe == b.Ni == b.Si == b.O == 0:
            assert abs(fe) < 1e-15 and d == 0
            fe = 0
        q = m * v + n + d * u
        y = (1 - v) * m + mantle(q, fe, feo, e.P_GPa, e.T_K)
        x = c + m + d + n - y
        check(y, row.Co_mantle_mol, 1e-10)
        check(x, row.Co_core_mol, 1e-10)
        bodies[e.target] = (bulk, x, y)
    assert set(bodies) == {4189}


def test_inconsistent_silicate_only_inventory():
    from accrediff.trace_elements.quickstart import solve

    bodies = (
        pd.read_csv(
            ROOT / "examples/quickstart/Tables/03_embryo_bulk_composition.csv",
            float_precision="round_trip",
        )
        .set_index("i")
        .to_dict("index")
    )
    # Historic case A included metal. Keep the disappearing-phase proof
    # regression distinct from the current zero-input mixing branch.
    a, b = bodies[4189], bodies[6654]
    assert b["Fe"] == b["Si"] == b["Ni"] == b["O"] == 0
    b.update(
        FeO=3.2598364664321617,
        NiO=0.05088895475170603,
        SiO2=3.80889960292414,
        Fe=0.052250872035800595,
        Ni=0.1296684947060281,
        Si=4.857745561165304e-07,
        O=0.1819203382909409,
    )
    p, t = 28.07196205467444, 2598.093961509415
    _, local = solve(a, b, 0.7, 0, p, t)
    local["_equilibrium"]["lower_bound"] = -1
    with pytest.raises(ValueError, match="single-phase proof"):
        evolve("test", make(), local, p, t, 0.3, 0.3, development=True)
    with pytest.raises(ArithmeticError, match="inconsistent inherited"):
        solve(a, dict(b, O=0), 0.7, 0, p, t)
