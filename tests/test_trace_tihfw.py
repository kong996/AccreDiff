from math import fsum, log, log10
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from accrediff.constant import M_EARTH_KG, Elements
from accrediff.differentiation_sulfur import Ma2001TernaryActivity
from accrediff.trace_elements import Pair, replay_tihfw
from accrediff.trace_elements import tungsten as w
from accrediff.trace_elements.core import check
from accrediff.trace_elements.lithophile import solve_ratios

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "docs/trace_elements"
LAB = DOC / "M1.3_literature_review/assessments"
METAL = {"Fe": 0.86, "Ni": 0.06, "Si": 0.04, "O": 0.04, "C": 0.0, "S": 0.0}
WT = {"FeO": 8, "CaO": 4, "SiO2": 45, "Al2O3": 4, "MgO": 38, "Na2O": 1}
CASE = {
    "p": 10,
    "t": 2500,
    "metal": METAL,
    "silicate_mol": 2.0,
    "feo_mol": 0.12,
    "oxide_wt": WT,
    "development": True,
}


def test_w_tables():
    lab = pd.read_csv(LAB / "W_Huang2021_S4.csv")
    assert len(lab) == 259
    for x in lab.itertuples():
        assert abs(log10(x.D_W / x.D_Fe**3) - x.logKD) < 1e-10
        assert (
            abs(w.log_k("Huang", x.P_GPa, x.T_K, nbo_t=x.NBO_T) - x.predicted_logK)
            < 1e-10
        )
    tab = pd.read_csv(LAB / "W_Jennings2021_T4.csv")
    assert len(tab) == 53
    for x in tab.itertuples():
        recovered = x.logKD + log10(x.gamma_W) - 3 * log10(x.gamma_Fe)
        assert abs(recovered - x.reconstructed) < 1e-10
        assert abs(recovered - x.logK) < 0.01404
    with pytest.raises(ValueError):
        w.log_k("Huang", 10, 2500)
    assert w.log_d(0, -3) - w.log_d(0, -2) == 1.5


@pytest.mark.parametrize(
    "key,cross,self_term",
    [
        ("Si", 18.3, 8.6),
        ("O", 4.16, -10.51),
        ("Ni", 0, 0.119),
        ("C", -7.38, 12.83),
        ("S", 6.47, -5.66),
    ],
)
@pytest.mark.parametrize("solute", [0, 0.01])
def test_w_ma(key, cross, self_term, solute):
    x = dict.fromkeys([*METAL, "W"], 0.0)
    x.update(Fe=0.95 - solute, W=solute)
    x[key] = 0.05
    ref = Ma2001TernaryActivity(
        solvent="Fe",
        solute2="W",
        solute3=key,
        x2=solute,
        x3=0.05,
        epsilon_db={"W": {"W": 0, key: cross}, key: {key: self_term}},
        gamma0_db={"W": 3},
    )
    for el, value in zip(["Fe", "W"], w.activities(3200, x), strict=True):
        assert value == pytest.approx(
            ref.ln_gamma(el) * 1873 / 3200 / log(10), abs=1e-14
        )


@pytest.mark.parametrize(
    "k,x",
    [
        ("MgO", 12),
        ("Al2O3", 20),
        ("FeO", 0.5),
        ("CaO", 10),
        ("Na2O", None),
        ("SiO2", 55),
        ("Na2O", 2),
    ],
)
def test_w_boundaries(k, x):
    with pytest.raises(ValueError, match=k):
        w.jennings_case(1e-5, **(CASE | {"oxide_wt": WT | {k: x}}))


def test_rejection():
    with pytest.raises(PermissionError):
        replay_tihfw(ROOT)
    with pytest.raises(PermissionError):
        w.jennings_case(0.001, **(CASE | {"development": False}))
    for key in ["S", "C"]:
        with pytest.raises(ValueError):
            w.jennings_case(0.001, **(CASE | {"metal": METAL | {key: 0.01}}))
    for key in ["Fe", "O"]:
        with pytest.raises(ValueError):
            w.activities(3000, {k: v for k, v in METAL.items() if k != key})
    with pytest.raises(ValueError):
        w.activities(2000, dict(METAL, Mo=0, W=0))


@pytest.mark.parametrize("q", [0.0, 1e-12, 1e-5, 0.01])
def test_w_exchange(q):
    eq = w.jennings_case(q, **CASE)
    check(q, eq.phases.total)
    if not q:
        assert eq.log_kd is None
        return
    M, S = 1 + eq.phases.core, 2 + eq.phases.mantle
    x = {k: v / M for k, v in METAL.items()}
    fe, gw = w.activities(2500, dict(x, W=eq.phases.core / M))
    D = (eq.phases.core / M) / (eq.phases.mantle / S)
    assert abs(log10(D) - eq.log_d) < 1e-10
    assert (
        abs(log10(D * (0.12 / S / x["Fe"]) ** 3) + gw - 3 * fe - (0.61 - 4091 / 2500))
        < 1e-10
    )
    assert eq.residual_fraction <= 1e-12 and eq.evaluations <= 64


def test_oxygen():
    a, b = Pair(0.0001, 0.00001), Pair(0.00003, 0.00008)
    y, o, eq = w.collision_case(a, b, u=0.3, v=0.4, available_o=0.003, **CASE)
    check(y.total, a.total + b.total)
    check(o + 3 * y.mantle, 0.003 + 3 * (a.mantle + b.mantle))
    check(eq.phases.total, 0.4 * a.mantle + 0.3 * b.core + b.mantle)
    with pytest.raises(ValueError):
        w.collision_case(a, Pair(0.001, 0), u=1, v=0, available_o=0, **CASE)


def test_certified_single_phase():
    d = np.array([[0.05, 0], [0, 0.03]])
    q = np.ones_like(d)
    with pytest.raises(ValueError):
        solve_ratios(d, q, 0)
    with pytest.raises(ValueError):
        solve_ratios(d, q, 1e-30, phase="silicate_only")
    metal, sil, steps = solve_ratios(d, q, 0, phase="silicate_only", dual=True)
    assert steps == 0 and (metal == 0).all() and (sil == 1).all()
    row = {"local_" + k: float(k in w.MANTLE) for k in w.CORE + w.MANTLE}
    with pytest.raises(ValueError):
        w.audit(row)
    row["phase"] = "silicate_only"
    assert w.audit(row)["W_status"] == "blocked"
    with pytest.raises(ValueError):
        w.audit(row | {"local_Fe": 1e-30})


def test_tihf_iteration():
    d = np.array([[0.05, 0], [0, 0.03]])
    q = np.array([[0.02, 0.07], [0.02, 0.07]])
    p, n = solve_ratios(d, q, 0.1, (1.0, 10.0))
    assert n <= 64
    for i in range(2):
        check(
            p[i, i] / (1 - p[i, i]),
            d[i, i] * (1 + sum(q[i] * p[i])) / (10 + sum(q[i] * (1 - p[i]))),
            1e-10,
        )
        assert p[i, 1 - i] == 0
    with pytest.raises(ValueError):
        solve_ratios(-d, q, 0.1)
    with pytest.raises(ValueError):
        solve_ratios(d, q, 0.1, (1, 0))


@pytest.mark.parametrize(
    "goal,events,eligible", [(4189, 285, 260), (2768, 193, 177), (4755, 53, 49)]
)
def test_history(goal, events, eligible, coreless_events):
    h, m = replay_tihfw(ROOT, goal, development=True)
    assert len(h) == events and h.W_delta_logKD.count() == eligible
    # The beta-weighted 2768 line-5359 crosses the dilute Fe threshold.
    assert h.W_delta_logKD.notna().equals(h.X_Fe.gt(0.75))
    if goal == 2768:
        assert h.set_index("key").at["line-5359", "X_Fe"] > 0.75
    single = h[h.phase == "silicate_only"]
    assert set(single.key) == coreless_events[goal]
    assert single.native_ratio.eq(0).all() and single.iterations.eq(0).all()
    assert (
        single[
            [
                "X_Fe",
                "X_Si",
                "X_O",
                "IW_X",
                "log_gamma_Fe",
                "log_gamma_W",
                "W_delta_logKD",
            ]
        ]
        .isna()
        .all()
        .all()
    )
    assert h.max_balance.max() <= 1e-12
    assert (h.W_status == "blocked").all() and h.Jennings_flags.str.contains(
        "missing_Na2O"
    ).all()
    assert "W_mantle_mol" not in h
    assert len(m) == {4189: 126, 2768: 42, 4755: 14}[goal]
    sources = pd.read_csv(DOC / "Quickstart_KE/sources.csv")
    ids = sources.loc[sources.goal == goal, "carrier_at_cut"]
    init = pd.read_csv(DOC / "Quickstart_KE/initial.csv", float_precision="round_trip")
    init = init[init.carrier.isin(ids)]
    for el in ["Ti", "Hf", "W"]:
        q = (
            fsum(init.leaf_mass_Mearth * init[el + "_bulk_g_per_kg"])
            * M_EARTH_KG
            / Elements[el]
        )
        check(
            q, h.iloc[-1][el + ("_D0_mantle_mol" if el != "W" else "_bulk_mol")], 1e-10
        )
    # Independent reverse weighting of frozen carrier amounts for each fixed-D case.
    events = pd.read_csv(DOC / "M1.7_coupling/M1.7.3_events.csv").set_index("raw_line")
    cols = [k for k in h if k.endswith("_core_mol") and "_max_" not in k]
    active = {}
    for _, row in h.iterrows():
        if row.kind != "initial":
            event = events.loc[int(row.key.split("-")[1])]
            impactor = active.pop(event.impactor)
            if row.phase == "silicate_only":
                locked = active[row.target] + (1 - event.impactor_core) * impactor
                np.testing.assert_allclose(
                    row[cols].to_numpy(float), locked, rtol=1e-12, atol=0
                )
        active[row.target] = row[cols].to_numpy(float)
    for r in m.query(
        "comparison=='D0_vs_finite_fixed' and snapshot=='end'"
    ).itertuples():
        weights = {goal: (0.0, 1.0)}
        expected = []
        for row in reversed(list(h.itertuples())):
            c, s = weights.pop(row.target)
            eq = c + (s - c) / (1 + r.apparent_DX * row.native_ratio)
            if row.kind == "initial":
                a = init[init.carrier == row.target].iloc[0]
                expected.append(
                    eq
                    * a.leaf_mass_Mearth
                    * M_EARTH_KG
                    * a[r.element + "_bulk_g_per_kg"]
                    / Elements[r.element]
                )
            else:
                k = events.loc[int(row.key.split("-")[1])]
                weights[row.target] = (c, s + k.target_mantle * (eq - s))
                weights[k.impactor] = (c + k.impactor_core * (eq - c), eq)
        assert not weights
        check(fsum(expected), r.reference_mol, 1e-10)
    if goal == 4189:
        assert (m.query("comparison=='fixed_vs_scaled'").within_budget).all()
        cases = m.query("comparison=='D0_vs_finite_scaled' and snapshot=='end'")
        assert cases.query("element=='Ti'").within_budget.sum() == 7
        assert not cases.query("element=='Hf' and zero_CS").within_budget.any()
        x = cases[cases.run == "X17"].iloc[0]
        assert x.inventory_rel < 0.01 and x.retention_max > 0.005
