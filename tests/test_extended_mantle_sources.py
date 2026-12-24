"""Low-pressure source accounting, separate from strict release references."""

from pathlib import Path

import numpy as np
import pytest

from accrediff.trace_elements.terminal import extended_mantle_sources

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize(
    "goal,n,co,vc", [(4189, 1052, 0, 116), (2768, 444, 12, 76), (4755, 101, 4, 21)]
)
def test_mantle_provenance(goal, n, co, vc):
    sources, totals, zones, stages, radial = extended_mantle_sources(
        ROOT, goal, development=True, extend_low=True
    )
    assert len(sources) == n * 5
    assert not totals.formal_eligible.any()
    assert set(zip(totals.element, totals.model, strict=True)) == {
        ("Co", "Co"),
        ("Cr", "base"),
        ("V", "base"),
        ("Cr", "S3"),
        ("V", "S3"),
    }
    for r in totals.itertuples():
        assert r.local_extrapolations == (co if r.element == "Co" else vc)
        src, z, s, c = [
            t[(t.element == r.element) & (t.model == r.model)]
            for t in (sources, zones, stages, radial)
        ]
        assert len(src) == src.origin.nunique() == n
        for phase in ("core_mol", "mantle_mol"):
            np.testing.assert_allclose(
                src[phase], src["reverse_" + phase], rtol=1e-10, atol=0
            )
        np.testing.assert_allclose(
            src.mantle_share, src.mantle_mol / r.mantle_mol, rtol=1e-12
        )
        assert r.retention == pytest.approx(r.mantle_mol / r.bulk_mol, abs=1e-12)
        np.testing.assert_allclose(
            z.set_index("zone").mantle_share.sort_index(),
            src.groupby("zone").mantle_share.sum(),
            rtol=1e-12,
        )
        assert c.a0_AU.is_unique and c.a0_AU.is_monotonic_increasing
        assert c.mantle_cdf.is_monotonic_increasing
        np.testing.assert_allclose(
            c.mantle_cdf, src.groupby("a0_AU").mantle_share.sum().cumsum(), rtol=1e-12
        )
        assert c.mantle_cdf.iloc[-1] == pytest.approx(1, abs=1e-12)
        d = s.set_index("group").mantle_share
        assert d.II == pytest.approx(d.IIa + d.IIb, abs=1e-12)
        assert d.I + d.II + d.III == pytest.approx(1, abs=1e-12)
        if goal == 4755:
            assert "LGI" not in d
        else:
            assert d.pre + d.LGI + d.post == pytest.approx(1, abs=1e-12)
        if goal == 4189 and r.element == "Co":
            assert d.I == pytest.approx(0.2551417229975758, abs=1e-12)
            assert d.LGI == pytest.approx(0.6267085778218195, abs=1e-12)


def test_extension_requires_opt_in():
    with pytest.raises(PermissionError):
        extended_mantle_sources(ROOT, 4189, development=True)
    with pytest.raises(PermissionError):
        extended_mantle_sources(ROOT, 4189, extend_low=True)
