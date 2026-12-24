from math import log10
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from accrediff.constant import Elements
from accrediff.trace_elements import evaluate_vcr, lab_coverage
from accrediff.trace_elements import vcr_evaluation as module
from accrediff.trace_elements.vcr_evaluation import retention_constraint

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "docs/trace_elements"


@pytest.mark.parametrize(
    "goal,n,ok,below,gap",
    [(4189, 285, 77, 123, 0), (2768, 193, 58, 70, 15), (4755, 53, 17, 19, 5)],
)
def test_real(goal, n, ok, below, gap, new_vcr_states, coreless_events):
    b, d, s, h, c, l = evaluate_vcr(ROOT, goal, development=True)
    assert len(b) == 6 and len(d) == 8 and len(s) == len(h) == 4
    assert d.status.eq("blocked").all() and not d.prediction_available.any()
    assert d.observation_available.sum() == 7
    assert d[d.comparison == "missing_reference"].element.tolist() == ["V"]
    assert d[["prediction_ppm", "residual_dex", "ratio"]].isna().all().all()
    assert s.diagnostic_n.eq(0).all() and not s.rankable.any()
    assert s[["diagnostic_log_rmse", "formal_log_rmse"]].isna().all().all()
    assert h[["ratio_prediction", "residual_dex"]].isna().all().all()
    assert h[h.required_RV_over_RCr.isna()].set_id.tolist() == ["BSM_T13"]
    for _, t in b.groupby("planet"):
        t = t.set_index("quantity")
        assert t.at["V/Cr", "prediction"] == pytest.approx(
            t.at["V", "prediction"] / t.at["Cr", "prediction"], rel=1e-12
        )
        assert (
            abs(
                t.at["V/Cr", "residual_dex"]
                - t.at["V", "residual_dex"]
                + t.at["Cr", "residual_dex"]
            )
            < 1e-12
        )
    old = pd.read_csv(
        DOC / f"Stage_A_V_Cr/{goal}_sources.csv", float_precision="round_trip"
    ).set_index("origin")
    masses = (
        pd.read_csv(DOC / "Quickstart_KE/sources.csv", float_precision="round_trip")
        .query("goal==@goal")
        .set_index("origin")
        .mass_Mearth
    )
    for el, frame in c.groupby("element"):
        tab = frame.set_index("branch")
        assert frame.states.sum() == n and frame.continuous.sum() == ok
        assert tab.at["below", "states"] == below and tab.at["gap", "states"] == gap
        assert abs(frame.initial_supply_share.sum() - 1) < 1e-12
        amounts = old[el + "_bulk_mol"] * masses / old.mass_Mearth
        outside = ~old[el + "_initial_branch"].isin(["M01", "M02"])
        assert (
            abs(
                tab.loc[["below", "gap", "above"], "initial_supply_share"].sum()
                - amounts[outside].sum() / amounts.sum()
            )
            < 1e-12
        )
    assert (
        len(l) == 4 * ok - 2 * len(coreless_events[goal] & new_vcr_states[goal])
        and l.scope.eq("subtree_only").all()
    )
    assert not l.formal_eligible.any()
    ref = pd.read_csv(DOC / f"Stage_A_V_Cr/{goal}_events.csv").set_index("key")
    assert (
        set(l.state_key)
        == set(ref[ref.status == "development_only"].index) | new_vcr_states[goal]
    )
    ref = (
        pd.read_csv(DOC / "Quickstart_KE/vcr_local.csv", float_precision="round_trip")
        .query("goal==@goal")
        .set_index("key")
    )
    for r in l.itertuples():
        a = ref.loc[r.state_key]
        assert r.V_n == 3 and r.Cr_n == 2
        for el, power in [("V", 0.75), ("Cr", 0.5)]:
            if r.state_key in coreless_events[goal]:
                assert (
                    pd.isna(r.IW_X)
                    and pd.isna(getattr(r, el + "_logDX"))
                    and r.delta_IW == 0
                )
                assert pd.isna(a[r.model + "_" + el + "_logKD"])
                continue
            assert (
                abs(
                    getattr(r, el + "_logDX")
                    - (a[r.model + "_" + el + "_logKD"] - power * r.IW_X)
                )
                < 1e-10
            )
        assert r.silicate_V_Cr == pytest.approx(
            r.V_mantle_mol * Elements["V"] / (r.Cr_mantle_mol * Elements["Cr"]),
            rel=1e-12,
        )
        if r.delta_IW == 0:
            expect = (
                a[r.model + "_V_mantle_mol"]
                * Elements["V"]
                / (a[r.model + "_Cr_mantle_mol"] * Elements["Cr"])
            )
            assert abs(log10(r.silicate_V_Cr / expect)) < 1e-10
    if goal == 4189:
        assert abs(h.iloc[0].required_RV_over_RCr - 1.541186) < 1e-6
        assert set(l.loc[l.state_key == "line-5267", "model"]) == {"S3", "base"}
        x = l[(l.state_key == "line-5318") & (l.model == "S3")].set_index("delta_IW")
        assert (
            x.at[-1, "silicate_V_Cr"] < x.at[0, "silicate_V_Cr"]
            and x.at[1, "silicate_V_Cr"] < x.at[0, "silicate_V_Cr"]
        )
        assert abs(x.at[-1, "V_zone_max"] - 0.019653104517012784) < 1e-10


def test_lab():
    t = lab_coverage(ROOT)
    assert t[t.selection == "all"].n.sum() == 249
    assert t[t.branch == "gap"].n.sum() == 7
    assert t[t.branch == "gap"].corrected_rmse_dex.isna().all()
    low = t[(t.selection == "X_C=0") & (t.branch == "M01")].set_index("element")
    assert low.n.to_dict() == {"Cr": 22, "V": 17}
    np.testing.assert_allclose(
        low.loc[["V", "Cr"], "base_rmse_dex"], [0.253673, 0.132126], atol=1e-6, rtol=0
    )
    assert low.min_GPa.eq(0.5).all() and low.max_GPa.eq(3).all()


@pytest.mark.parametrize("a,b", [(0, 1), (1, 0), (1, -1), (float("nan"), 1)])
def test_invalid_constraint(a, b):
    with pytest.raises(ValueError):
        retention_constraint(a, b)


def test_relative_not_fraction():
    assert retention_constraint(0.04, 0.02) == 2


def test_no_implicit():
    with pytest.raises(PermissionError):
        evaluate_vcr(ROOT)


@pytest.mark.parametrize("case", ["inherited", "valence", "redox", "duplicate"])
def test_contamination(monkeypatch, case):
    e, s, t, p, r = module.trace_vcr(ROOT, 4755, development=True)
    if case == "inherited":
        e.loc[e.status == "development_only", "inherited"] = True
    elif case == "valence":
        p.loc[p.element == "V", "effective_n"] = 2
    elif case == "redox":
        r.loc[0, "D_factor"] = 1.0
    else:
        s = pd.concat([s, s.iloc[[0]]])
    monkeypatch.setattr(module, "trace_vcr", lambda *a, **kw: (e, s, t, p, r))
    with pytest.raises(ValueError):
        evaluate_vcr(ROOT, 4755, development=True)
