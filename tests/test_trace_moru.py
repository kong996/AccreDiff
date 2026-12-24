"""Mo model and Ru whole-body development verification."""

from math import fsum, log, log10
from pathlib import Path

import pandas as pd
import pytest

from accrediff.constant import M_EARTH_KG, Elements
from accrediff.differentiation_sulfur import Ma2001TernaryActivity
from accrediff.trace_elements import Pair, replay_moru
from accrediff.trace_elements.core import check
from accrediff.trace_elements.molybdenum import (
    activities,
    collision_case,
    filters,
    jennings_case,
    jennings_log_kd,
    log_k,
)

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "docs/trace_elements"
DATA = DOC / "M1.3_literature_review/assessments"
BASE = {"Fe": 0.86, "Ni": 0.06, "Si": 0.04, "O": 0.04, "C": 0.0, "S": 0.0}
CASE = {
    "p": 10,
    "t": 2500,
    "metal": BASE,
    "silicate_mol": 2.0,
    "feo_mol": 0.12,
    "feo_wt": 7.0,
    "na2o_wt": 0.2,
    "development": True,
}


def test_huang():
    rows = pd.read_csv(DATA / "Mo_Huang2021_S3.csv")
    assert len(rows) == 138
    for r in rows.itertuples():
        assert (
            abs(log_k("Huang", r.P_GPa, r.T_K, nbo_t=r.NBO_T) - r.predicted_logK)
            < 1e-10
        )
        assert abs(log10(r.D_Mo / r.D_Fe**2) - r.logKD) < 1e-10
    with pytest.raises(ValueError, match="NBO"):
        log_k("Huang", 5, 2000)
    with pytest.raises(ValueError):
        log_k("Gu", 5, 2000)


def test_table4():
    rows = pd.read_csv(DATA / "Mo_Jennings2021_T4.csv")
    assert len(rows) == 21
    for r in rows.itertuples():
        result = jennings_log_kd(
            r.recalculated_logK, log10(r.gamma_Fe), log10(r.gamma_Mo)
        )
        assert abs(result - r.logKD) < 1e-10
        assert abs(r.logK - r.recalculated_logK) < 0.00861


@pytest.mark.parametrize(
    "key,cross,self_term",
    [
        ("Si", 22, 8.6),
        ("O", 1.26, -10.51),
        ("Ni", 0, 0.119),
        ("C", -7.03, 12.83),
        ("S", 2.27, -5.66),
    ],
)
@pytest.mark.parametrize("mo", [0, 0.012])
def test_ma_ternary_limit(key, cross, self_term, mo):
    x = dict.fromkeys([*BASE, "Mo"], 0.0)
    x.update(Fe=0.94 - mo, Mo=mo)
    x[key] = 0.06
    expected = Ma2001TernaryActivity(
        solvent="Fe",
        solute2="Mo",
        solute3=key,
        x2=mo,
        x3=0.06,
        epsilon_db={"Mo": {"Mo": 3.94, key: cross}, key: {key: self_term}},
    )
    a, b = activities(2500, x)
    for got, el in [(a, "Fe"), (b, "Mo")]:
        assert got == pytest.approx(
            expected.ln_gamma(el) * 1873 / 2500 / log(10), abs=1e-14
        )


def test_metal_effect():
    x = dict(BASE, Mo=0.0)
    assert jennings_log_kd(0, *activities(1873, x)) < 0
    for el, sign in [("C", 1), ("S", -1)]:
        y = dict(x, Fe=0.85)
        y[el] = 0.01
        assert (
            sign
            * (
                jennings_log_kd(0, *activities(1873, y))
                - jennings_log_kd(0, *activities(1873, x))
            )
            > 0
        )
        assert "active_C_or_S" in filters(y, 5, 0)
    with pytest.raises(ValueError):
        activities(1873, BASE)
    with pytest.raises(ValueError):
        activities(1873, dict(x, Fe=0.7))


@pytest.mark.parametrize(
    "bad",
    [
        {"na2o_wt": None},
        {"na2o_wt": 2},
        {"feo_wt": 0.5},
        {"metal": dict(BASE, Fe=0.42)},
        {"metal": dict(BASE, S=0.01)},
        {"metal": dict(BASE, C=0.01)},
        {"t": 0},
        {"feo_mol": 0},
    ],
)
def test_domain(bad):
    with pytest.raises(ValueError):
        jennings_case(1e-6, **(CASE | bad))


def test_permissions():
    with pytest.raises(PermissionError):
        jennings_case(1e-5, **(CASE | {"development": False}))
    with pytest.raises(PermissionError):
        replay_moru(ROOT, ru_mode=4)
    with pytest.raises(ValueError):
        replay_moru(ROOT, development=True)
    with pytest.raises(ValueError):
        replay_moru(ROOT, development=True, ru_mode=2)


@pytest.mark.parametrize("q", [0.0, 1e-12, 1e-5, 0.02])
def test_s4(q):
    r = jennings_case(q, **CASE)
    check(q, r.phases.total)
    if not q:
        assert r.log_kd is None
        return
    assert (
        r.evaluations <= 64 and r.residual_dex <= 1e-10 and r.residual_fraction <= 1e-12
    )
    M = 1 + r.phases.core
    S = 2 + r.phases.mantle
    x = {k: v / M for k, v in BASE.items()}
    fe, mo = activities(2500, dict(x, Mo=r.phases.core / M))
    d = r.phases.core / M / (r.phases.mantle / S)
    assert abs(log10(d) - r.log_d) < 1e-10
    assert (
        abs(
            log10(d * (0.12 / S / x["Fe"]) ** 2)
            + mo
            - 2 * fe
            - (1.47 - (1448 + 671) / 2500)
        )
        < 1e-10
    )


def test_collision():
    body = Pair(1e-4, 2e-5)
    oxygen = 0.1
    for u, v in [(0.7, 0), (0.3, 0.8), (0.7, 0.04)]:
        old = body
        body, oxygen, r = collision_case(
            body, Pair(1e-5, 2e-6), u=u, v=v, available_o=oxygen, **CASE
        )
        check(old.total + 1.2e-5, body.total)
        assert body.core >= old.core
        check(v * old.mantle + u * 1e-5 + 2e-6, r.phases.total)
    with pytest.raises(ValueError, match="oxygen"):
        collision_case(Pair(1e-5, 0), Pair(1e-5, 0), u=1, v=0, available_o=0, **CASE)


@pytest.mark.parametrize(
    "goal,n,k,valid",
    [(4189, 285, 1052, 260), (2768, 193, 444, 177), (4755, 53, 101, 49)],
)
def test_real(goal, n, k, valid, coreless_events):
    h, l = replay_moru(ROOT, goal, development=True, ru_mode=4)
    assert len(h) == n and len(l) == k and h.iloc[-1].origins == k
    assert h.delta_logKD_dilute.count() == valid
    # The beta-weighted 2768 line-5359 crosses the dilute Fe threshold.
    assert h.delta_logKD_dilute.notna().equals(h.X_Fe.gt(0.75))
    if goal == 2768:
        assert h.set_index("key").at["line-5359", "X_Fe"] > 0.75
    assert (h.Mo_phase_status == "blocked").all()
    assert h.Jennings_flags.str.contains("missing_Na2O").all()
    assert not any(("mantle" in c or "core" in c) for c in h.columns)
    assert (h.Ru_mode == 4).all()
    single = h.phase.eq("silicate_only")
    assert set(h.loc[single, "key"]) == coreless_events[goal]
    assert h.loc[~single, ["X_S", "X_C"]].eq(0).all().all()
    for flag in ("Jennings_flags", "Huang_flags"):
        assert h[flag].str.contains("no_two_phase").equals(single)
    assert h.loc[single, "FeO_wt_native"].gt(0).all()
    missing = ["X_" + x for x in ("Fe", "Ni", "Si", "O", "S", "C", "Mo")]
    missing += ["log_gamma_Fe", "log_gamma_Mo", "delta_logKD_dilute"]
    assert h.loc[single, missing].isna().all().all()
    # Compare independent initial carrier ledger to all three final masses.
    frozen = pd.read_csv(
        DOC / "Quickstart_KE/initial.csv", float_precision="round_trip"
    )
    frozen = frozen[frozen.carrier.isin(l.carrier_at_cut)]
    for el in ["Mo", "Ru"]:
        expected = (
            fsum(frozen.leaf_mass_Mearth * frozen[el + "_bulk_g_per_kg"])
            * M_EARTH_KG
            / Elements[el]
        )
        check(expected, h.iloc[-1][el + "_bulk_mol"], 1e-10)
        check(1, fsum(l[el + "_bulk_share"]))
        active = {}
        for row in h.to_dict("records"):
            q = row[el + "_bulk_mol"]
            if row["kind"] == "initial":
                check(fsum(l.loc[l.carrier_at_cut == row["target"], el + "_mol"]), q)
            else:
                check(active.pop(row["target"]) + active.pop(row["impactor"]), q)
            active[row["target"]] = q
        assert set(active) == {goal}
