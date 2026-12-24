"""Public API contracts across the strict solver transition."""

import json
import os
from hashlib import sha256
from pathlib import Path

import pandas as pd
import pytest

import accrediff as ad
from accrediff.differentiation import KD_Params


@pytest.mark.parametrize("suffix", ["_ratio", ""])
def test_early_mixing_uses_the_supplied_inventory_basis(suffix):
    # The second endmember contains twice as many moles per kg of each species.
    a = {
        "MgO": 1.0,
        "Al2O3": 0.04,
        "CaO": 0.05,
        "FeO": 0.3,
        "NiO": 0.01,
        "SiO2": 0.9,
        "Fe": 0.55,
        "Ni": 0.05,
        "Si": 0.02,
        "O": 0.0,
    }
    b = {k: 2 * v for k, v in a.items()}
    frame = pd.DataFrame(
        [
            {
                "i": 1,
                "P": 10.0,
                "T": ad.P_to_T(10.0),
                "A" + suffix: 0.25,
                "B" + suffix: 0.75,
            }
        ]
    )
    ad.EarlyComUpdater(
        frame, {"A": a, "B": b}, list(a), m_ratio=bool(suffix)
    ).batch_update()
    r = frame.iloc[0]
    for k in ("MgO", "Al2O3", "CaO"):
        assert r[k] == pytest.approx(1.75 * a[k])
    for oxide, metal in (("FeO", "Fe"), ("NiO", "Ni"), ("SiO2", "Si")):
        assert r[oxide] + r[metal] == pytest.approx(1.75 * (a[oxide] + a[metal]))
    assert r.O_L == pytest.approx(1.75 * (a["Fe"] + a["Ni"] + 2 * a["Si"]))
    assert r.Fe + r.Ni + 2 * r.Si - r.O == pytest.approx(r.O_L)


def test_deprecated_controls_do_not_change_strict_results_or_allow_clipping():
    p = KD_Params(8.0, 1.5, 3.25, 2.5, 1.5, 0.1875, 1.0, 1.0, 1.0)
    default = ad.ForwardKDOSolver(p).solve_x_for_KD_O(0.116)
    for mode in ("clip", "softplus", "none"):
        solver = ad.ForwardKDOSolver(
            p, nonneg=mode, enforce_z_box=True, enforce_d_nonneg=True
        )
        assert solver.solve_x_for_KD_O(0.116, grid_N=400) == default
        with pytest.raises(ad.EquilibriumError):
            solver.forward_solve(0.0)
        with pytest.raises(ad.EquilibriumError):
            solver.solve_x_for_KD_O(0.116, max_iter=1)


def test_failed_iw_search_discards_previous_equilibrium():
    p = KD_Params(8.0, 1.5, 3.25, 2.5, 1.5, 0.1875, 1.0, 1.0, 1.0)
    target = ad.ForwardKDOSolver(p).solve_x_for_KD_O(0.116).iw
    outer = ad.OLSolver(p, 0.116, target, ad.ForwardKDOSolver)
    assert outer.solve((2.4, 2.6))[0] == pytest.approx(2.5, abs=1e-5)
    assert outer.get_final_result()[1] == pytest.approx(target, abs=1e-5)
    with pytest.raises(RuntimeError, match="No valid inner equilibrium"):
        outer.solve((20.0, 21.0))
    with pytest.raises(RuntimeError, match="No cached result"):
        outer.get_final_result()


def test_historical_major_example_rejects_changed_note02(tmp_path, monkeypatch):
    examples = Path(__file__).resolve().parents[1] / "examples"
    name = "note_02_early_composition.csv"
    source = examples / "Accrection" / "Tables" / name
    notebook = examples / "Differentiation" / "A_Major_Differentiation.ipynb"
    cells = json.loads(notebook.read_text())["cells"]
    work = tmp_path / "Differentiation"
    work.mkdir()
    copy = tmp_path / "Accrection" / "Tables" / name
    copy.parent.mkdir(parents=True)
    copy.write_bytes(source.read_bytes())
    monkeypatch.chdir(work)
    env = {"os": os, "pd": pd, "sha256": sha256, "Path": Path}
    load = "".join(cells[4]["source"])
    exec(load, env)  # noqa: S102 - repository notebook input cell
    assert len(env["early_components"]) == 1244
    copy.write_bytes(source.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="bundled note_02"):
        exec(load, env)  # noqa: S102 - repository notebook input cell
