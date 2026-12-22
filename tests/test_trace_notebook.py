from pathlib import Path

import numpy as np
import pytest

from accrediff.chemistry import KDCalculator
from accrediff.trace_elements import trace_nico
from accrediff.trace_elements.quickstart import replay

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("element", ["Ni", "Co"])
def test_interactive_parameters(element):
    kd = KDCalculator()
    params = {k: kd.params[k].copy() for k in ("Ni", "Co")}
    a, b, c = params[element][1]
    params[element][1] = (a + 0.01, b, c)
    full, source, _ = trace_nico(ROOT, development=True, coefficients=params, stop=142)
    short, empty, _ = trace_nico(ROOT, development=True, coefficients=params, stop=10)
    assert len(short) == 153 and empty.empty
    np.testing.assert_array_equal(
        short.oxygen_floor_history, full.oxygen_floor_history[:153]
    )
    np.testing.assert_array_equal(short[element + "_ppm"], full[element + "_ppm"][:153])
    _, original = replay(ROOT, development=True)
    assert full.iloc[-1][element + "_ppm"] != original.iloc[-1][element + "_ppm"]
    assert full.iloc[0][element + "_ppm"] != original.iloc[0][element + "_ppm"]
    if element == "Co":
        np.testing.assert_array_equal(full.Ni_ppm, original.Ni_ppm)
    end = source.query("snapshot=='end' and element==@element")
    assert len(end) == 1052
    assert end.mantle_mol.sum() == pytest.approx(
        full.iloc[-1][element + "_mantle_mol"], rel=1e-12
    )
    assert kd.params == KDCalculator().params


def test_stop_limits():
    state, initial = replay(ROOT, development=True, stop=0)
    assert state is None and len(initial) == 143
    for bad in [-1, 143, 1.5]:
        with pytest.raises(ValueError):
            replay(ROOT, development=True, stop=bad)


def test_no_cross_experiment_aggregation():
    import pandas as pd

    from accrediff.trace_elements.provenance import metrics

    kd = KDCalculator()
    params = {k: kd.params[k].copy() for k in ("Ni", "Co")}
    baseline, original, stages = trace_nico(ROOT, development=True)
    prefix, _, _ = trace_nico(ROOT, development=True, coefficients=params, stop=1)
    identity = baseline.experiment_id.iloc[0]
    for table in (prefix, original, stages):
        assert table.experiment_id.eq(identity).all()
    params["Co"][1] = (0.70, 1500, -33)
    _, experiment, _ = trace_nico(ROOT, development=True, coefficients=params)
    subset = "snapshot == 'end' and element == 'Co'"
    a = original.query(subset)
    b = experiment.query(subset)
    grouped = metrics(a, ["zone"])
    assert grouped.experiment_id.eq(identity).all()
    assert grouped.oxygen_floor_history.all()
    mixed = pd.concat([a[a.zone != "OC"], b[b.zone == "OC"]])
    with pytest.raises(ValueError, match="mixed populations"):
        metrics(mixed, ["zone"])
    with pytest.raises(ValueError, match="missing experiment"):
        metrics(a.assign(experiment_id=None))
    with pytest.raises(ValueError, match="missing experiment"):
        metrics(a.assign(experiment_id=" "))


def test_small_metal_phase_is_visible_through_ancestry():
    h, sources, stages = trace_nico(ROOT, development=True)
    row = h.loc[h.oxygen_floor]
    assert row.key.tolist() == ["line-5267"]
    assert row.oxygen_kd_direct.item() == pytest.approx(0.45056310445555)
    assert h.oxygen_floor_history.iloc[-1]
    assert not h.loc[h.kind == "initial", "oxygen_floor_history"].any()
    for frame in (sources, stages):
        assert frame.loc[frame.snapshot == "end", "oxygen_floor_history"].all()


def test_invalid_unused_coefficient_is_rejected():
    kd = KDCalculator()
    params = {el: kd.params[el] for el in ("Ni", "Co")}
    params["Ni"][1] = (np.nan, 2700, -61)
    with pytest.raises(ValueError, match="nonfinite"):
        replay(ROOT, development=True, stop=0, coefficients=params)
