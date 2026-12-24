import json
from math import log10
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from accrediff.trace_elements import evaluate_mo_case, evaluate_moru, evaluate_nico
from accrediff.trace_elements import moru_evaluation as module

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "docs/trace_elements"


@pytest.mark.parametrize("goal,n", [(4189, 1), (2768, 0), (4755, 1)])
def test_scopes(goal, n):
    bulk, d, s, supply = evaluate_moru(ROOT, goal, development=True, ru_mode=4)
    assert len(bulk) == 6 and len(d) == 12 and len(s) == 4
    assert bulk.reservoir.eq("whole_planet").all() and not bulk.formal_eligible.any()
    assert d.reservoir.eq("silicate").all() and not d.formal_eligible.any()
    assert s.diagnostic_n.eq(n).all() and s.Mo_Ru_n.eq(0).all()
    assert (
        not s.rankable.any()
        and s[["joint_log_rmse", "formal_log_rmse", "Mo_Ru_log_rmse"]]
        .isna()
        .all()
        .all()
    )
    assert s.set_index("set_id").at["BSM_T13", "Mo_Ru_reference_n"] == 1
    mo = d[d.element == "Mo"].set_index("set_id")
    assert mo.at["BSM_T13", "comparison"] == "missing_reference"
    assert pd.isna(mo.at["BSM_T13", "reference_ppm"])
    assert mo.phase_reason.str.contains("missing_Na2O").all()
    ru = d[d.element == "Ru"].set_index("set_id")
    assert ru.at["BSM_T13", "reference_ppm"] == pytest.approx(0.0026)
    assert ru["mode"].eq(4).all() and ru.status.eq("bulk_only").all()
    assert (
        d[d.element != "Ni"][["ratio", "residual_dex", "prediction_ppm"]]
        .isna()
        .all()
        .all()
    )
    c1 = pd.read_csv(DOC / "Stage_C_Ni_Co/residuals.csv")
    old = c1[(c1.element == "Ni") & (c1.goal == goal)]
    # Check the archive independently, then compare both current pathways
    # against strict Ni predictions using the original reference concentrations.
    np.testing.assert_allclose(
        old.residual_dex,
        np.log10(old.prediction_ppm / old.reference_ppm),
        atol=1e-12,
        rtol=0,
        equal_nan=True,
    )
    # Independent 06 reconstruction from mol NiO/kg and the major-phase CMF.
    # 2768 remains blocked by the pressure screen.
    ppm = {4189: 1657.6411646456781, 2768: np.nan, 4755: 515.9488106026877}[goal]
    expected = np.log10(ppm / old.set_index("set_id").reference_ppm)
    current = evaluate_nico(ROOT, goal, development=True)[0]
    for table in (current, d):
        ni = table[table.element == "Ni"].set_index("set_id")
        assert set(ni.index) == set(expected.index)
        np.testing.assert_allclose(
            expected,
            ni.loc[expected.index, "residual_dex"].astype(float),
            atol=1e-12,
            rtol=0,
            equal_nan=True,
        )
    np.testing.assert_allclose(
        supply.groupby(["element", "grouping"]).bulk_share.sum(), 1, atol=1e-12, rtol=0
    )
    for el in module.TRIO:
        inputs = (
            pd.read_csv(DOC / "Quickstart_KE/sources.csv", float_precision="round_trip")
            .query("goal==@goal")
            .copy()
        )
        abundances = (
            pd.read_csv(DOC / "M1.4_mass_budget/M1.4.14_elements.csv")
            .query("profile=='quickstart'")
            .set_index("zone")
        )
        amount = inputs.mass_Mearth * inputs.zone.map(abundances[el])
        inputs["bulk_share"] = amount / amount.sum()
        for kind, index in [("zone", "zone"), ("batch", "join_index")]:
            expected = inputs.groupby(index)[["bulk_share"]].sum()
            actual = supply[
                (supply.element == el) & (supply.grouping == kind)
            ].set_index(index)
            np.testing.assert_allclose(
                actual.loc[expected.index, "bulk_share"],
                expected.bulk_share,
                atol=1e-12,
                rtol=0,
            )
    if goal == 4189:
        for el, x, earth, mars in [
            ("Mo", 1.41337540901574, 1.87, 1.6),
            ("Ru", 1.0538964064484377, 1.31, 1.3),
        ]:
            row = bulk[bulk.element == el].set_index("planet")
            for planet, ref in [("Earth", earth), ("Mars", mars)]:
                assert row.at[planet, "reference_ppm"] == ref
                assert row.at[planet, "residual_dex"] == pytest.approx(
                    log10(x / ref), abs=1e-12
                )


@pytest.mark.parametrize("mode", [None, 1, 2, 3])
def test_non_mode4(mode):
    with pytest.raises(ValueError):
        evaluate_moru(ROOT, development=True, ru_mode=mode)


def test_permission():
    with pytest.raises(PermissionError):
        evaluate_moru(ROOT, ru_mode=4)


@pytest.mark.parametrize("case", ["history", "drop", "forged"])
def test_joint_integrity(monkeypatch, case):
    e, s, t = module.trace_moru(ROOT, development=True, ru_mode=4)
    if case == "history":
        e.loc[0, "P_GPa"] += 1
    if case == "drop":
        s = s.drop(s[(s.snapshot == "end") & (s.element == "Ru")].index[0])
    if case == "forged":
        s.loc[s.element == "Ru", "mantle_mol"] = 0.0
    monkeypatch.setattr(module, "trace_moru", lambda *args, **kwargs: (e, s, t))
    with pytest.raises(ValueError):
        evaluate_moru(ROOT, development=True, ru_mode=4)


@pytest.mark.parametrize(
    "case", ["good", "missing", "oxygen", "duplicate", "no_opt_in"]
)
def test_fixture(case):
    args = json.loads((DOC / "Stage_C_Mo_Ru/fixture.json").read_text())
    for k in ("history", "leaves"):
        args[k] = pd.DataFrame(args[k])
    if case == "missing":
        args["conditions"]["d"]["na2o_wt"] = None
    if case == "oxygen":
        args["leaves"]["oxygen_mol"] = 0.0
    if case == "duplicate":
        args["leaves"].loc[1, "zone"] = "EF"
    if case != "good":
        with pytest.raises(PermissionError if case == "no_opt_in" else ValueError):
            evaluate_mo_case(**args, development=case != "no_opt_in")
        return
    result = evaluate_mo_case(**args, development=True)
    old = pd.read_csv(
        DOC / "Stage_B_Mo_Ru/synthetic_sources.csv", float_precision="round_trip"
    )
    assert result["mantle_mol"] == pytest.approx(old.mantle_mol.sum(), rel=1e-10, abs=0)
    assert result["max_residual_dex"] < 1e-10
    assert abs(result["oxygen_error_mol"]) < 1e-18
    assert result["mantle_mol_share_error"] < 1e-10
    assert result["core_mol_share_error"] < 1e-10
    assert not result["formal_eligible"] and "prediction_ppm" not in result
