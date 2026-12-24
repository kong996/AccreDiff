from pathlib import Path

import numpy as np
import pytest

from accrediff.trace_elements.terminal import terminal_report


@pytest.mark.parametrize("goal", [4189, 2768, 4755])
def test_mantle_sources(goal):
    summary, zones, radial, stages = terminal_report(
        Path(__file__).resolve().parents[1], goal, development=True, ru_mode=4
    )
    available = {"Ni", "Ti", "Hf"} | ({"Co"} if goal == 4189 else set())
    assert len(summary) == 9
    assert set(summary.loc[summary.has_mantle_sources, "element"]) == available
    assert not summary.formal_eligible.any()
    for table in (zones, radial, stages):
        assert set(table.element) == available
    for el, g in radial.groupby("element"):
        assert g.a0_AU.is_monotonic_increasing and g.a0_AU.is_unique
        assert g.mantle_cdf.is_monotonic_increasing
        assert g.mantle_cdf.iloc[-1] == pytest.approx(1, abs=1e-12)
        assert zones[zones.element == el].mantle_share.sum() == pytest.approx(
            1, abs=1e-12
        )
        d = stages[stages.element == el].set_index("stage").mantle_share
        assert d.IIa + d.IIb == pytest.approx(d.II, abs=1e-12)
        assert d.I + d.II + d.III == pytest.approx(1, abs=1e-12)
    assert np.isnan(summary.loc[~summary.has_mantle_sources, "retention"]).all()


def test_explicit_mode():
    with pytest.raises(PermissionError):
        terminal_report(".", 4189, development=True)
