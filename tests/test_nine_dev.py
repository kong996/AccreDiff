from pathlib import Path

import numpy as np
import pytest

from accrediff.trace_elements.nine_dev import _pool, nine_report

ROOT = Path(__file__).resolve().parents[1]


def test_guards():
    with pytest.raises(PermissionError):
        nine_report(ROOT, 4189)
    with pytest.raises(ValueError, match="conserved zero"):
        _pool({"phase": "two_phase", "local_Fe": 0.1, "local_Ni": 0.4}, False)
    with pytest.raises(ValueError, match="uncertified"):
        _pool({"phase": "silicate_only"}, False)
    assert (
        _pool({"phase": "two_phase", "local_Fe": 0.1, "local_Ni": 0.4}, True)
        == "zero_OL_Ni_rich_upper_bound"
    )


@pytest.mark.parametrize(
    "goal,n,direct,single", [(4189, 285, 5, 4), (2768, 193, 7, 7), (4755, 53, 2, 2)]
)
def test_complete_tree(goal, n, direct, single):
    report = nine_report(ROOT, goal, development=True, strict=True, ru_model="Laurenz")
    s = report["summary"].set_index("element")
    assert len(s) == 9 and not s.formal_eligible.any()
    event = report["events"]
    assert len(event) == 9 * n
    assert not report["strict"].blocked.any()
    assert report["strict"]["flags"].eq("coreless_initial").sum() == direct
    assert report["strict"]["flags"].eq("direct_mantle_mix").sum() == single
    np.testing.assert_array_equal(
        event.loc[event.key.str.startswith("init-") & event.no_metal_input, "core_mol"],
        0,
    )
    if goal == 4189:
        first = event[event.key.eq("line-5641")]
        assert len(first) == 9 and first.phase.eq("two_phase").all()
        assert first[first.element.eq("Ni")].core_mol.item() > 0
    np.testing.assert_allclose(
        event.bulk_mol, event.core_mol + event.mantle_mol, rtol=1e-10
    )
    np.testing.assert_allclose(
        event.oxygen_reserved_mol,
        event.oxygen_free_mol + event.oxygen_bound_mol,
        rtol=1e-10,
    )
    assert (event.residual_kg >= 0).all()
    assert (event.ru_oxygen_kg > 0).all()
    m = event[event.element.isin(["Mo", "W", "Ru"])]
    upper = m[m["flags"].isin(["coreless_initial", "direct_mantle_mix"])]
    assert len(upper) == 3 * (direct + single)
    assert upper.D_local.isna().all() and upper.logKD.isna().all()
    np.testing.assert_allclose(upper.core_mol, upper.locked_core_mol)
    np.testing.assert_allclose(
        upper.mantle_mol, upper.locked_mantle_mol + upper.participated_mol
    )
    assert m.D_local.notna().sum() == 3 * (n - direct - single)
    assert len(report["sensitivity"]) > 0
    for e, t in report["sources"].groupby("element"):
        assert t.origin.is_unique
        np.testing.assert_allclose(
            t.mantle_mol.sum(), s.loc[e, "mantle_mol"], rtol=1e-10
        )
        np.testing.assert_allclose(t.mantle_share.sum(), 1)
        radius = report["radial"].query("element==@e")
        assert radius.mantle_cdf.is_monotonic_increasing
        assert radius.mantle_cdf.iloc[-1] == pytest.approx(1)
        stages = report["stages"].query("element==@e").set_index("stage").mantle_share
        assert stages.I + stages.II + stages.III == pytest.approx(1)
        assert stages.IIa + stages.IIb == pytest.approx(stages.II)
    for model, affected in [("S3", {"Mo"}), ("pyrolite", {"Mo", "W"})]:
        alt = nine_report(
            ROOT, goal, development=True, model=model, ru_model="Laurenz"
        )["summary"].set_index("element")
        assert set(s.index[s.mantle_ppm != alt.mantle_ppm]) == affected


def test_trace_rejects_even_subtolerance_non_ci_source():
    import pandas as pd

    from accrediff.trace_elements.quickstart import replay

    data = pd.read_csv(
        ROOT / "docs/trace_elements/Quickstart_KE/sources.csv",
        float_precision="round_trip",
    )
    src = data[data.goal == 4189]
    extra = (
        src[src.carrier_at_cut == 5186].iloc[:1].assign(zone="EC", mass_Mearth=1e-25)
    )
    with pytest.raises(ValueError, match="non-CI material"):
        replay(
            ROOT,
            4189,
            sources=pd.concat([src, extra], ignore_index=True),
            development=True,
            stop=0,
        )


@pytest.mark.parametrize(
    "goal,ppb,n",
    [(4189, 5.996165357, 12), (2768, 4.667395438, 127), (4755, 5.066934906, 3)],
)
def test_default_veneer(goal, ppb, n):
    r = nine_report(ROOT, goal, development=True)
    ru = r["events"].query("element=='Ru'")
    assert ru.ru_model.eq("Dauphas").all() and ru.f_lv.eq(0.005).all()
    assert ru.ru_oxygen_kg.eq(0).all()
    pending = ru["flags"].eq("awaiting_main_delivery")
    assert (
        pending.any()
        and ru.loc[pending, ["core_mol", "mantle_mol", "mantle_ppm"]].isna().all().all()
    )
    np.testing.assert_allclose(ru.unassigned_mol[pending], ru.bulk_mol[pending])
    main = ru[~pending]
    np.testing.assert_allclose(main.core_mol + main.mantle_mol, main.bulk_mol)
    assert main.mantle_ppm.iloc[-1] * 1000 == pytest.approx(ppb, abs=1e-8)
    src = r["sources"].query("element=='Ru'")
    assert (src.lv_fraction > 0).sum() == n
    assert np.average(src.lv_fraction, weights=src.mass_kg) == pytest.approx(0.005)
    np.testing.assert_allclose(src.bulk_mol * src.lv_fraction, src.mantle_mol)
    assert r["stages"].query(
        "element=='Ru' and stage=='III'"
    ).mantle_share.item() == pytest.approx(1)
    assert r["radial"].query("element=='Ru'").mantle_cdf.iloc[-1] == pytest.approx(1)


@pytest.mark.parametrize("fraction,third", [(0.001, 1), (0.01, 0.52741486), (1, None)])
def test_adjustable_veneer(fraction, third):
    r = nine_report(ROOT, 4189, development=True, f_lv=fraction)
    src = r["sources"].query("element=='Ru'")
    assert np.average(src.lv_fraction, weights=src.mass_kg) == pytest.approx(fraction)
    if third is None:
        assert src.core_mol.eq(0).all()
    else:
        assert r["stages"].query(
            "element=='Ru' and stage=='III'"
        ).mantle_share.item() == pytest.approx(third)


def test_veneer_parameters():
    for value in [True, 0, -0.01, 1.01, np.nan, np.inf, "0.005"]:
        with pytest.raises(ValueError, match="f_lv"):
            nine_report(ROOT, 4189, development=True, f_lv=value)
    with pytest.raises(ValueError):
        nine_report(ROOT, 4189, development=True, ru_model="unknown")
