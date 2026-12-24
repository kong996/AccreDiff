from dataclasses import replace
from math import log10
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from accrediff.trace_elements import evaluate_nico
from accrediff.trace_elements.evaluation import (
    Eligibility,
    cmf_distance,
    compare,
    log_rmse,
    references,
    residual,
)
from accrediff.trace_elements.nico_evaluation import history_flags
from accrediff.trace_elements.provenance import metrics

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def src():
    return pd.read_csv(
        ROOT / "docs/trace_elements/Stage_B_Ni_Co/sources.csv",
        float_precision="round_trip",
    ).query("goal==4189 and element=='Ni' and snapshot=='end'")


@pytest.mark.parametrize(
    "case",
    [
        "duplicate",
        "partial",
        "drop",
        "negative",
        "imbalance",
        "all_missing",
        "wrong_batch",
        "empty",
    ],
)
def test_closed_population(src, case):
    x = src.copy()
    i = x.origin == 5796
    if case == "duplicate":
        x = pd.concat([x, x[i]])
    if case == "partial":
        x.loc[i, "mantle_mol"] = np.nan
    if case == "drop":
        x = x[~i]
    if case == "negative":
        x.loc[i, "core_mol"] = -1
    if case == "imbalance":
        x.loc[i, "core_mol"] = 0
    if case == "all_missing":
        x[["core_mol", "mantle_mol"]] = np.nan
    if case == "wrong_batch":
        x.loc[i, "join_index"] = 0
    if case == "empty":
        x = x.iloc[:0]
    with pytest.raises(ValueError):
        metrics(x, ["zone"], expected=src)


def test_original_and_blocked(src):
    a = metrics(src, ["zone"], expected=src).set_index("zone")
    assert a.at["OC", "mantle_share"] == pytest.approx(0.3576469228418263, abs=1e-12)
    blocked = src.assign(status="blocked", core_mol=np.nan, mantle_mol=np.nan)
    assert metrics(blocked, ["zone"], expected=src).mantle_share.isna().all()


def test_dex():
    a = residual(2, 1)[1]
    b = residual(0.5, 1)[1]
    assert a == -b == log10(2)
    assert log_rmse([a, b]) == pytest.approx(log10(2))
    assert log_rmse([]) is None
    assert residual(0, 1) == (0, None, "zero_prediction")
    assert residual(1, None, "missing")[1] is None
    assert residual(1, 2, "upper_limit")[2] == "upper_limit"
    for x, y in [(-1, 2), (1, 0), (np.inf, 1), (1, np.nan)]:
        with pytest.raises(ValueError):
            residual(x, y)


@pytest.mark.parametrize(
    "c,a,b", [(0.23, 1, -1), (0.21, 0, -3), (0.24, 2, 0), (0.26, 4, 0)]
)
def test_structure(c, a, b):
    assert cmf_distance(c, 0.2, 0.22)[0] == pytest.approx(a)
    assert cmf_distance(c, 0.24, 0.26)[0] == pytest.approx(b)
    assert cmf_distance(0.325, 0.325, 0.325) == (0, 0, 0)
    with pytest.raises(ValueError):
        cmf_distance(1, 0.2, 0.22)


def test_policy():
    sets = references(ROOT)
    r, t = sets["BSE_PO14"]
    policy = Eligibility("A", "valid", True, True, True, True, True)
    # Synthetic positive control only, no persistent approvals.
    fake = {"BSE_PO14": (r._replace(approved=True), t)}

    def score(p):
        return compare(
            {"Ni": 3720, "Co": 51}, {"Ni": policy, "Co": p}, fake, ("Ni", "Co")
        )[1].iloc[0]

    assert score(policy).formal_log_rmse == pytest.approx(log10(2))
    for kw in (
        {"level": "B"},
        {"approved": False},
        {"frozen": False},
        {"joint_domain": False},
        {"closed": False},
        {"status": "synthetic"},
        {"comparable": False},
        {"extrapolated": ("a",)},
    ):
        row = score(replace(policy, **kw))
        assert not row.rankable and row.formal_n == 1 and pd.isna(row.formal_log_rmse)
    events = pd.DataFrame(
        {"key": ["a", "b", "c"], "Co_extrapolated": [True, True, False]}
    )
    assert history_flags(events, "Co") == ("a", "b")
    assert not history_flags(events, "Ni")
    assert not sets["BSE_PO14"][0].approved
    detail, summary = compare({"Mo": 0.05}, {"Mo": policy}, sets, ("Mo",))
    assert detail.set_index("set_id").at["BSM_T13", "comparison"] == "missing_reference"
    assert summary.common_coverage.eq(0).all()


@pytest.mark.parametrize("goal,count", [(4189, 2), (2768, 0), (4755, 1)])
def test_real(goal, count):
    d, s, c, a = evaluate_nico(ROOT, goal, development=True)
    assert len(d) == 8 and len(s) == 4 and len(c) == 3
    assert not s.rankable.any() and s.formal_log_rmse.isna().all()
    assert s.diagnostic_n.eq(count).all() and s.coverage.eq(count / 2).all()
    assert c.cmf.nunique() == 1
    if goal == 4189:
        d = d.set_index(["set_id", "element"])
        for key, ni, co in [
            ("BSE_PO14", 1860, 102),
            ("BSE_M25", 1960, 105),
            ("BSM_YM20", 360, 96),
            ("BSM_T13", 330, 71),
        ]:
            vals = [log10(1657.6411646456781 / ni), log10(90.49528723210435 / co)]
            np.testing.assert_allclose(
                d.loc[key].loc[["Ni", "Co"], "residual_dex"], vals, atol=1e-12, rtol=0
            )
            assert s.set_index("set_id").at[
                key, "diagnostic_log_rmse"
            ] == pytest.approx(np.sqrt(np.mean(np.square(vals))), abs=1e-12)
        np.testing.assert_allclose(
            c.delta_pp,
            [-5.157862078980295, 5.342137921019705, 1.342137921019705],
            atol=1e-10,
            rtol=0,
        )
    else:
        assert d[d.element == "Co"].prediction_ppm.isna().all()
        if not count:
            assert s.diagnostic_log_rmse.isna().all()
            assert a.iloc[0].status == "native_only"


def test_no_implicit_run():
    with pytest.raises(PermissionError):
        evaluate_nico(ROOT)


@pytest.mark.parametrize("batch", ["Ni_Co", "Mo_Ru", "Ti_Hf_W", "V_Cr"])
def test_summary_schema(batch):
    from accrediff.trace_elements.evaluation import normalize_population

    folder = ROOT / "docs/trace_elements" / ("Stage_B_" + batch)
    for name in ("zones", "batches", "stages"):
        frame = normalize_population(
            pd.read_csv(folder / (name + ".csv"), dtype={"run": str})
        )
        assert frame.run.map(type).eq(str).all()
        if batch == "V_Cr":
            assert frame.model.eq("bulk").all()
        if batch == "Ti_Hf_W":
            assert "132" in set(frame.run)
            with pytest.raises(ValueError):
                normalize_population(frame.drop(columns="run"))
