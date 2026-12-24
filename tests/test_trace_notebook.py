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
    np.testing.assert_array_equal(
        short.silicate_only_history, full.silicate_only_history[:153]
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
    assert not grouped.oxygen_floor_history.any()
    assert grouped.silicate_only_history.all()
    mixed = pd.concat([a[a.zone != "OC"], b[b.zone == "OC"]])
    with pytest.raises(ValueError, match="mixed populations"):
        metrics(mixed, ["zone"])
    with pytest.raises(ValueError, match="missing experiment"):
        metrics(a.assign(experiment_id=None))
    with pytest.raises(ValueError, match="missing experiment"):
        metrics(a.assign(experiment_id=" "))


def test_silicate_only_uses_reserved_oxygen_and_preserves_bypass(coreless_events):
    h, sources, stages = trace_nico(ROOT, development=True, stop=142)
    single = h.phase.eq("silicate_only")
    assert set(h.loc[single, "key"]) == coreless_events[4189]
    assert h.no_metal_input.equals(single)
    seed = h[single & h.kind.eq("initial")]
    assert seed.CMF.eq(0).all()
    assert seed[["Ni_core_mol", "Co_core_mol"]].eq(0).all().all()
    assert h.loc[h.key.eq("line-5641"), "CMF"].item() > 0
    assert not h.oxygen_floor.any() and not h.oxygen_floor_history.any()
    assert h.loc[single, ["oxygen_kd_direct", "logKD"]].isna().all().all()
    event = h.loc[h.key.eq("line-5267")].iloc[0]
    assert event.local_Fe == event.local_Ni == event.local_Si == event.local_O == 0
    assert event.Co_pressure_ok and event.Ni_pressure_ok
    for el in ("Ni", "Co"):
        assert event[el + "_p"] == 0
        assert event[el + "_Q"] > 0
        assert event[el + "_core_mol"] == event[el + "_locked_core"] > 0
        assert event[el + "_mantle_mol"] == pytest.approx(
            event[el + "_locked_mantle"] + event[el + "_Q"], rel=1e-12
        )
    parent = h.loc[h.key.eq("init-6654")].iloc[0]
    assert event.net_O_mol == pytest.approx(event.u * parent.Co_core_mol, rel=1e-12)
    assert event.net_O_mol == 0
    assert event.O_before == pytest.approx(event.O_after, rel=1e-12)
    ancestry = {}
    for row in h.itertuples():
        ancestry[row.key] = row.phase == "silicate_only" or any(
            ancestry[k] for k in row.parents
        )
        assert row.silicate_only_history == ancestry[row.key]
    assert h.silicate_only_history.sum() == 81
    assert h.silicate_only_history.iloc[-1]
    for frame in (sources, stages):
        assert not frame.oxygen_floor_history.any()
        assert frame.loc[frame.snapshot == "end", "silicate_only_history"].all()


def test_invalid_unused_coefficient_is_rejected():
    kd = KDCalculator()
    params = {el: kd.params[el] for el in ("Ni", "Co")}
    params["Ni"][1] = (np.nan, 2700, -61)
    with pytest.raises(ValueError, match="nonfinite"):
        replay(ROOT, development=True, stop=0, coefficients=params)


def test_quickstart_checkout_guard(monkeypatch, capsys):
    import json
    import re
    import sys

    import accrediff

    directory = ROOT / "examples/quickstart"
    notebooks = sorted(directory.glob("0[1-8]_*.ipynb"))
    assert len(notebooks) == 8
    monkeypatch.chdir(directory)
    monkeypatch.setattr(sys, "path", sys.path.copy())
    for path in notebooks:
        first = json.loads(path.read_text(encoding="utf-8"))["cells"][1]
        code = "".join(first["source"])
        # Exercise the common bootstrap separately from plotting dependencies.
        start = code.index("root = Path.cwd()")
        end = code.index('print(f"AccreDiff', start)
        bootstrap = code[start:end] + code[end:].splitlines()[0]

        env = {"Path": Path, "sys": sys, "re": re}
        exec(bootstrap, env)  # noqa: S102 - tracked bootstrap
        label = f"AccreDiff {accrediff.__version__} · src/accrediff/__init__.py"
        assert label in capsys.readouterr().out
        assert label in str(first["outputs"])
        with monkeypatch.context() as patch:
            patch.setattr(accrediff, "__version__", "wrong")
            with pytest.raises(RuntimeError, match="Restart"):
                exec(bootstrap, env)  # noqa: S102 - tracked bootstrap
        with monkeypatch.context() as patch:
            patch.setattr(accrediff, "__file__", str(ROOT / "foreign/__init__.py"))
            with pytest.raises(RuntimeError, match="Restart"):
                exec(bootstrap, env)  # noqa: S102 - tracked bootstrap
