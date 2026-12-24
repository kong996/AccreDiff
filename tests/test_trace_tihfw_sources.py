"""Paired attribution budgets and absolute-mol W(VI) chain."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from accrediff.trace_elements import lithophile, trace_tihfw, w_phase_case
from accrediff.trace_elements.provenance import metrics

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "docs/trace_elements"


def test_permission():
    with pytest.raises(PermissionError):
        trace_tihfw(ROOT)


@pytest.mark.parametrize("goal,n,k", [(4189, 1052, 3), (2768, 444, 3), (4755, 101, 1)])
def test_tree(goal, n, k, monkeypatch):
    events, s, stages, c = trace_tihfw(ROOT, goal, development=True)
    assert not events.approved.any() and events.W_status.eq("blocked").all()
    assert events.W_source_rel.max() < 1e-10
    w = s[s.element == "W"]
    assert (
        w[["core_mol", "mantle_mol", "retention", "relative_contribution"]]
        .isna()
        .all()
        .all()
    )
    assert len(w[w.snapshot == "end"]) == n and w.snapshot.nunique() == k
    assert w[w.snapshot == "end"].bulk_mol.sum() == pytest.approx(
        events.W_bulk_mol.iloc[-1], rel=1e-10
    )
    assert stages[stages.element == "W"].mantle_share.isna().all()
    assert ("scaled" in set(s.model)) == (goal == 4189)
    archived = pd.read_csv(DOC / f"Stage_A_Ti_Hf_W/{goal}_comparisons.csv")
    keys = [
        "goal",
        "snapshot",
        "comparison",
        "element",
        "run",
        "apparent_DX",
        "zero_CS",
        "within_budget",
    ]
    pd.testing.assert_frame_equal(c[keys], archived[keys], rtol=1e-10, atol=1e-12)

    def analytical(d, q, ratio, base, *, phase):
        # Each stress test varies only one D. Eliminating the phase ratio
        # gives q_i(D-1)p² + (s+sum(q)+D(m-q_i))p - Dm = 0.
        assert ((d > 0).sum(axis=1) <= 1).all()
        assert (ratio == 0) == (phase == "silicate_only")
        if base is None:
            return d * ratio / (1 + d * ratio), 0
        metal, sil = base
        a = q * (d - 1)
        b = sil + q.sum(axis=1, keepdims=True) + d * (metal - q)
        return 2 * d * metal / (b + np.sqrt(b * b + 4 * a * d * metal)), 0

    monkeypatch.setattr(lithophile, "solve_ratios", analytical)
    _, ref = lithophile.replay_tihfw(ROOT, goal, development=True)
    # Direct silicate fractions can change argmax among co-carried leaves.
    # Require BOTH IDs to attain the maximum on the same initial carrier.
    for i in c.index[c.worst_origin != ref.worst_origin]:
        row = c.loc[i]
        ids = [row.worst_origin, ref.loc[i, "worst_origin"]]
        subset = s[
            (s.element == row.element)
            & (s.snapshot == row.snapshot)
            & s.origin.isin(ids)
        ]
        assert subset.carrier_at_cut.nunique() == 1
        left, _, right = row.comparison.partition("_vs_")

        def retention(model, subset=subset, row=row, ids=ids):
            run = "D0" if model == "D0" else row.run
            return (
                subset[(subset.model == model) & (subset.run == run)]
                .set_index("origin")
                .loc[ids, "retention"]
            )

        diff = (retention(left) - retention(right.removeprefix("finite_"))).abs()
        np.testing.assert_allclose(diff, row.retention_max, atol=1e-14, rtol=0)
    pd.testing.assert_frame_equal(
        c.drop(columns="worst_origin"),
        ref.drop(columns="worst_origin"),
        rtol=1e-10,
        atol=1e-12,
    )
    for _, frame in s[s.element != "W"].groupby(
        ["element", "model", "run", "snapshot"]
    ):
        assert frame.origin.is_unique
        np.testing.assert_allclose(
            frame.core_mol + frame.mantle_mol, frame.bulk_mol, rtol=1e-12, atol=0
        )
        for col in ["core_mol", "mantle_mol"]:
            np.testing.assert_allclose(
                frame[col], frame["reverse_" + col], rtol=1e-10, atol=0
            )
        if frame.model.iloc[0] == "D0":
            assert frame.core_share.isna().all()
            np.testing.assert_allclose(frame.mantle_share, frame.bulk_share, rtol=1e-12)
        else:
            comparison = "D0_vs_finite_" + frame.model.iloc[0]
            row = c[
                (c.element == frame.element.iloc[0])
                & (c.run == frame.run.iloc[0])
                & (c.comparison == comparison)
                & (c.snapshot == frame.snapshot.iloc[0])
            ].iloc[0]
            assert abs(row.retention_max - (1 - frame.retention).abs().max()) < 1e-12
            delta = frame.bulk_share - frame.mantle_share
            assert (
                abs(row.zone_max - delta.groupby(frame.zone).sum().abs().max()) < 1e-12
            )
    with pytest.raises(ValueError, match="mixed"):
        metrics(s[(s.element == "Hf") & (s.snapshot == "end")])
    if goal == 4189:
        final = c[(c.snapshot == "end") & (c.comparison == "D0_vs_finite_scaled")]
        assert final.groupby("element").within_budget.sum().to_dict() == {
            "Hf": 1,
            "Ti": 7,
        }
        assert len(final[final.zero_CS]) == 3
        assert (final[final.zero_CS].retention_max > 0.005).all()


def fixture_w():
    h = pd.DataFrame(
        {
            "key": list("abcde"),
            "kind": ["initial"] * 3 + ["partial", "small"],
            "time_Myr": [0, 0, 0, 1, 2],
            "target": [1, 2, 3, 1, 1],
            "impactor": [0, 0, 0, 2, 3],
            "u": [1, 1, 1, 0.3, 0.7],
            "v": [1, 1, 1, 0.4, 0],
        }
    )
    leaves = pd.DataFrame(
        {
            "carrier_at_cut": [1, 1, 2, 3],
            "origin": [1, 1, 2, 3],
            "zone": ["EF", "EC", "OC", "CI"],
            "bulk_mol": [1e-6, 2e-6, 4e-6, 3e-6],
            "oxygen_mol": [3e-6, 6e-6, 12e-6, 9e-6],
        }
    )
    conditions = {
        key: {
            "p": 5 + i,
            "t": 2500,
            "metal": {
                "Fe": 0.86,
                "Ni": 0.06,
                "Si": 0.04,
                "O": 0.04,
                "C": 0.0,
                "S": 0.0,
            },
            "silicate_mol": 2.0,
            "feo_mol": 0.12,
            "oxide_wt": {
                "FeO": 8,
                "CaO": 4,
                "SiO2": 45,
                "Al2O3": 4,
                "MgO": 38,
                "Na2O": 1,
            },
        }
        for i, key in enumerate(h.key)
    }
    return h, leaves, conditions


def test_w_chain():
    events, s = w_phase_case(*fixture_w(), 1, development=True)
    assert events.residual_dex.max() <= 1e-10
    assert events.W_status.eq("synthetic").all()
    a, b, c, d, e = events.itertuples()
    expected = [a.W_p_mantle * (0.6 + 0.4 * d.W_p_mantle)] * 2 + [
        (0.3 * b.W_p + b.W_p_mantle) * d.W_p_mantle,
        (0.7 * c.W_p + c.W_p_mantle) * e.W_p_mantle,
    ]
    np.testing.assert_allclose(s.mantle_mol / s.bulk_mol, expected, rtol=1e-12, atol=0)
    for phase in ("core_mol", "mantle_mol"):
        np.testing.assert_allclose(s[phase], s["reverse_" + phase], rtol=1e-12, atol=0)
    assert abs(e.free_O_mol + 3 * s.mantle_mol.sum() - s.oxygen_mol.sum()) < 1e-18


@pytest.mark.parametrize(
    "failure", ["domain", "missing", "oxygen", "permission", "native", "active_s"]
)
def test_w_rejections(failure):
    h, l, conditions = fixture_w()
    if failure == "domain":
        conditions["d"]["oxide_wt"].pop("Na2O")
    if failure == "missing":
        conditions.pop("e")
    if failure == "oxygen":
        l["oxygen_mol"] = 0.0
    if failure == "native":
        h["W_status"] = "blocked"
    if failure == "active_s":
        conditions["d"]["metal"]["S"] = 0.01
    with pytest.raises(PermissionError if failure == "permission" else ValueError):
        w_phase_case(h, l, conditions, 1, development=failure != "permission")
