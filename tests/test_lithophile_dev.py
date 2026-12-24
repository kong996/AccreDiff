"""Explicit low-pressure Co histories for the Ti/Hf stress tests."""

from pathlib import Path

import numpy as np
import pytest

from accrediff.trace_elements import lithophile

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("goal,n,nsnap", [(4189, 285, 3), (2768, 193, 3), (4755, 53, 1)])
def test_scaled_history_and_end_provenance(goal, n, nsnap):
    events, reports = lithophile.replay_tihfw(
        ROOT, goal, development=True, extend_low=True
    )
    assert len(events) == n and events.model.eq("scaled").all()
    assert events.loc[events.phase == "two_phase", "iterations"].between(1, 64).all()
    assert events.loc[events.phase == "silicate_only", "iterations"].eq(0).all()
    assert events.max_balance.max() <= 1e-12
    lab, leaves, _, _ = lithophile.inputs(ROOT, goal)
    assert len(reports) == 3 * nsnap * len(lab)
    assert set(reports.comparison) == {
        "D0_vs_finite_fixed",
        "D0_vs_finite_scaled",
        "fixed_vs_scaled",
    }
    end = reports[reports.snapshot == "end"]
    comparison = end[end.comparison == "D0_vs_finite_scaled"]
    assert len(comparison) == len(lab)
    assert (end.loc[end.comparison == "fixed_vs_scaled", "inventory_rel"] > 0).any()
    # Keep sensitivity failures visible even when every iteration converges.
    assert not comparison.within_budget.all()
    final = events.iloc[-1]
    for row in comparison.itertuples():
        el = row.element
        tag = f"{el}_{row.run}"
        core = final[tag + "_core_mol"]
        mantle = final[tag + "_mantle_mol"]
        assert core > 0 and mantle > 0
        np.testing.assert_allclose(core + mantle, leaves[el].sum(), rtol=1e-12, atol=0)
        assert final[el + "_D0_core_mol"] == 0
        np.testing.assert_allclose(row.reference_mol, mantle, rtol=1e-12, atol=0)
        np.testing.assert_allclose(
            row.mantle_mol, final[el + "_D0_mantle_mol"], rtol=1e-12, atol=0
        )


def test_scaled_history_opt_in_and_incomplete_co(monkeypatch):
    with pytest.raises(PermissionError):
        lithophile.replay_tihfw(ROOT, 4755, extend_low=True)
    events, reports = lithophile.replay_tihfw(ROOT, 4755, development=True)
    assert events.model.eq("native_fixed").all()
    assert reports.comparison.eq("D0_vs_finite_fixed").all()
    replay = lithophile.replay

    def incomplete(*args, **kwargs):
        assert kwargs["extend_low"] is True
        state, frame = replay(*args, **kwargs)
        frame.loc[frame.index[0], "Co_p"] = np.nan
        return state, frame

    monkeypatch.setattr(lithophile, "replay", incomplete)
    with pytest.raises(ValueError, match="complete Co history"):
        lithophile.replay_tihfw(ROOT, 4755, development=True, extend_low=True)
