from pathlib import Path

import pytest

from accrediff.trace_elements.core import co_split, domain
from accrediff.trace_elements.vanadium_chromium import base_log_kd, pressure
from accrediff.trace_elements.vcr_history import replay_vcr


@pytest.mark.parametrize(
    "element,a,b,c,limit", [("V", -1.5, -2200, -17, 100), ("Cr", -0.3, -2900, 130, 74)]
)
def test_low_branch(element, a, b, c, limit):
    for p in (0.08, 0.5, 3, 3.1, 4.999):
        if pressure(element, p) in ("below", "gap"):
            with pytest.raises(ValueError):
                base_log_kd(element, p, 2300)
        assert base_log_kd(element, p, 2300, extend_low=True) == pytest.approx(
            a + (b + c * p) / 2300, abs=1e-14
        )
    for p in (5, limit):
        assert base_log_kd(element, p, 2300, extend_low=True) == base_log_kd(
            element, p, 2300
        )
    for p in (0, limit + 0.01):
        with pytest.raises(ValueError):
            base_log_kd(element, p, 2300, extend_low=True)


def test_co_gap():
    assert not domain("Co", 4)
    with pytest.raises(ValueError):
        co_split(1, 4, 2200, 1, 1, development=True)
    _, kd = co_split(1, 4, 2200, 1, 1, development=True, extend_low=True)
    assert kd == pytest.approx(0.36 + (1800 - 92 * 4) / 2200, abs=1e-14)
    with pytest.raises(ValueError):
        co_split(1, 101, 2200, 1, 1, development=True, extend_low=True)


@pytest.mark.parametrize(
    "goal,n,co,vc", [(4189, 285, 0, 116), (2768, 193, 12, 76), (4755, 53, 4, 21)]
)
def test_extended_history(goal, n, co, vc):
    frame, _ = replay_vcr(
        Path(__file__).resolve().parents[1], goal, development=True, extend_low=True
    )
    assert len(frame) == n and frame.status.eq("development_only").all()
    assert frame.Co_extrapolated.sum() == co
    for el in ("V", "Cr"):
        assert frame[el + "_extrapolated"].sum() == vc
        for model in ("base", "S3"):
            key = model + "_" + el
            assert (
                frame.loc[frame.phase == "silicate_only", key + "_logKD"].isna().all()
            )
            assert frame[key + "_mantle_mol"].between(0, frame[el + "_bulk_mol"]).all()
