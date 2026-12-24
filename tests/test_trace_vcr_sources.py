"""Stage B4: never assign terminal phases across a gap in the merger tree."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from accrediff.trace_elements import trace_vcr
from accrediff.trace_elements.provenance import Transfer, metrics
from accrediff.trace_elements.vcr_sources import shifted

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "docs/trace_elements"


@pytest.mark.parametrize(
    "goal,n,b,eligible,below,gap",
    [
        (4189, 1052, 159, 77, 123, 0),
        (2768, 444, 94, 58, 70, 15),
        (4755, 101, 32, 17, 19, 5),
    ],
)
def test_vcr_sources(goal, n, b, eligible, below, gap, new_vcr_states):
    e, s, d, p, r = trace_vcr(ROOT, goal, development=True)
    assert e.V_branch.eq("below").sum() == below and e.Cr_branch.eq("gap").sum() == gap
    ok = e[e.status == "development_only"].set_index("key")
    two = ok[ok.phase == "two_phase"]
    assert len(ok) == eligible and set(p.state_key) == set(ok.index)
    assert set(r.state_key) == set(two.index)
    assert len(r) == 4 * len(two) and not e.approved.any()
    assert not ok.inherited.any() and not two.local_status.eq("outside").any()
    assert (
        s[["core_mol", "mantle_mol", "retention", "relative_contribution"]]
        .isna()
        .all()
        .all()
    )
    assert d.mantle_share.isna().all()
    a = pd.read_csv(
        DOC / f"Stage_A_V_Cr/{goal}_sources.csv", float_precision="round_trip"
    ).set_index("origin")
    ref = pd.read_csv(
        DOC / f"Stage_A_V_Cr/{goal}_events.csv", float_precision="round_trip"
    ).set_index("key")
    assert (
        set(ok.index)
        == set(ref[ref.status == "development_only"].index) | new_vcr_states[goal]
    )
    ref = (
        pd.read_csv(DOC / "Quickstart_KE/vcr_local.csv", float_precision="round_trip")
        .query("goal==@goal")
        .set_index("key")
    )
    assert set(ok.index) == set(ref.index)
    masses = (
        pd.read_csv(DOC / "Quickstart_KE/sources.csv", float_precision="round_trip")
        .query("goal==@goal")
        .set_index("origin")
        .mass_Mearth
    )
    for el in ("V", "Cr"):
        amounts = a[el + "_bulk_mol"] * masses / a.mass_Mearth
        a[el + "_bulk_share"] = amounts / amounts.sum()
    end = s[s.snapshot == "end"]
    for el, frame in end.groupby("element"):
        src = frame.set_index("origin")
        assert len(src) == n and src.join_index.nunique() == b
        assert src.index.equals(a.index)
        np.testing.assert_allclose(src.bulk_share, a[el + "_bulk_share"], rtol=1e-12)
        assert src.coverage.isin(
            ["initial_pressure", "collision_pressure", "inherited"]
        ).all()
        assert src.first_failed_state.isin(e[e.status == "blocked"].key).all()
        assert src.coverage.eq("initial_pressure").equals(
            ~src[el + "_initial_branch"].isin(["M01", "M02"])
            & ~src.carrier_at_cut.map(lambda i: f"init-{i}" in new_vcr_states[goal])
        )
        stage = d[d.element == el].set_index("group").bulk_share
        assert abs(stage.I + stage.II + stage.III - 1) < 1e-12
        assert abs(stage.IIa + stage.IIb - stage.II) < 1e-12
    for (key, el), frame in p.groupby(["state_key", "element"]):
        base = frame[frame.model == "base"].set_index("origin")
        s3 = frame[frame.model == "S3"].set_index("origin")
        assert len(base) == ok.at[key, "origins"] and base.index.equals(s3.index)
        assert len(base) == base.index.nunique()
        assert (
            abs(
                (base.retention - s3.retention).abs().max()
                - ref.at[key, el + "_retention_max"]
            )
            < 1e-12
        )
        delta = (base.mantle_share - s3.mantle_share).groupby(base.zone).sum()
        assert abs(delta.abs().max() - ref.at[key, el + "_zone_max"]) < 1e-12
        if key not in two.index:
            assert (
                s3.retention_delta_minus1.isna().all()
                and s3.retention_delta_plus1.isna().all()
            )
            continue
        for suffix in ("plus1", "minus1"):
            assert abs(s3["mantle_share_delta_" + suffix].sum()) < 1e-12
        assert s3.retention_delta_minus1.max() <= 1e-12
        assert s3.retention_delta_plus1.min() >= -1e-12
    for col in ("core_mol", "mantle_mol"):
        np.testing.assert_allclose(p[col], p["reverse_" + col], rtol=1e-10, atol=0)
    np.testing.assert_allclose(p.core_mol + p.mantle_mol, p.bulk_mol, rtol=1e-12)
    assert (r.inventory_delta * r.delta_IW >= -1e-12).all()
    assert r[r.state_key.str.startswith("init-")].share_max.max() < 1e-12
    if goal == 4189:
        assert ok.kind.ne("initial").sum() == 8
        assert ok.at["line-5267", "phase"] == "silicate_only"
        assert (e.local_status.eq("pressure_ok") & e.status.eq("blocked")).sum() == 90
        assert all(end.loc[end.origin == 4722, "first_failed_state"] == "init-4722")
        with pytest.raises(ValueError, match="mixed"):
            metrics(p[(p.element == "V") & (p.model == "base")])


@pytest.mark.parametrize("element,n", [("V", 3), ("Cr", 2)])
@pytest.mark.parametrize("delta", [-1, 0, 1])
def test_redox_transfer(element, n, delta):
    t = Transfer("result", ("target", "incoming"), 0.3, 0.4, 0.7, 0.3)
    u = shifted(t, element, delta)
    factor = 10 ** (-n * delta / 4)
    assert u.metal / u.silicate == pytest.approx(7 / 3 * factor, rel=1e-12)
    assert u.forward(5, 10, False)[1] == pytest.approx(6 + 4 / (1 + 7 / 3 * factor))
    assert u.forward(5, 10, True)[1] == pytest.approx(11.5 / (1 + 7 / 3 * factor))
    assert t.metal == 0.7


def test_permission():
    with pytest.raises(PermissionError):
        trace_vcr(ROOT)
