"""Run the notebook workflows without overwriting bundled example outputs."""
import json
from math import fsum
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import accrediff as ad

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
ACC = EXAMPLES / "Accrection"
QUICK = EXAMPLES / "quickstart"
ZONES = ["EF", "EC", "OC", "CI"]


def cells(path):
    return {i: "".join(cell["source"]) for i, cell in
            enumerate(json.loads(path.read_text(encoding="utf8"))["cells"])
            if cell["cell_type"] == "code"}


def test_growth_workflow(tmp_path, monkeypatch):
    monkeypatch.setenv("MPLBACKEND", "Agg")
    import matplotlib.pyplot as plt
    monkeypatch.setattr(plt, "show", lambda: None)
    work = tmp_path / "Accrection"
    work.mkdir()
    (tmp_path / "dataset").symlink_to(EXAMPLES / "dataset", target_is_directory=True)
    monkeypatch.chdir(work)
    code = cells(ACC / "D_Planetary_Evolution.ipynb")
    env = {}
    for src in code.values():
        exec(src, env)
    result = pd.read_csv(env["save_file"]).set_index("Planet_ID")
    source = pd.read_csv(ACC / "Tables/note_02_source.csv", index_col="i")
    assert list(result.index) == [4189, 4755]
    for pid, label, count, times, tau in [
        (4189, "Earth_like", 158, [7.840295, 35.396989, 35.627805], 19.06453),
        (4755, "Mars_like", 31, [5.277535, 7.272617, 11.066720], 5.48246),
    ]:
        branch = env[label]
        row = result.loc[pid]
        assert len(branch) == row.N_accretion_events == count
        assert (branch.product_id == pid).all()
        mass = source.at[pid, "m_e"]
        assert row.Final_Mass_Mearth == pytest.approx(mass)
        np.testing.assert_allclose(branch.M_ratio, (branch.m_ei + branch.m_ej) / mass)
        np.testing.assert_allclose(branch[ZONES].sum(axis=1), branch.Mass, rtol=1e-5)
        np.testing.assert_allclose([row[z + "_frac_final"] for z in ZONES],
                                   source.loc[pid, ZONES].astype(float), atol=1e-12)
        np.testing.assert_allclose([row[f"Time_{f}pct_Myr"] for f in (40, 60, 80)],
                                   times, atol=1e-5)
        assert row.Growth_tau_Myr == pytest.approx(tau, abs=1e-4)
    print(result.to_string())
    env["plt"].close("all")

    # Synthetic side branch, unequal masses and a surviving ID of zero.
    tree = pd.DataFrame(dict(indexi=[1, 0], indexj=[2, 1], product_id=[1, 0],
                             time=[1., 2.], m_ei=[2., 4.], m_ej=[1., 3.]))
    initial = {i: dict(zip(ZONES, values)) for i, values in enumerate(
        [[4, 0, 0, 0], [0, 2, 0, 0], [0, 0, 1, 0]])}
    traced = env["trace_history_with_composition"](ad.CollisionTracer(tree), 0,
                                                   initial, ZONES)
    np.testing.assert_allclose(traced.iloc[-1][[z + "_frac" for z in ZONES]],
                               np.array([4, 2, 1, 0]) / 7)
    planets = pd.DataFrame(dict(Class=["Earth_like", "Earth_like", "Mars_like"],
                                m_e=[1.1, .85, .12]), index=[7, 8, 0])
    histories = {"Mars_like_1": pd.DataFrame(dict(product_id=[0], Time=[1.], Mass=[.12]))}
    for subset in [planets, planets.tail(1)]:
        pid, branch = env["select_branch"]("Mars_like", subset, histories)
        assert pid == 0 and branch.M_ratio.iloc[0] == 1
    env["df_planets"] = planets.iloc[:0]
    for idx in (13, 15, 17, 23):
        exec(code[idx], env)
    assert pd.read_csv(env["save_file"]).empty


def atoms(v):
    mg, al, ca, feo, nio, sio, fe, ni, si, o = v
    return np.array([mg, 2*al, ca, feo+fe, nio+ni, sio+si,
                     mg+3*al+ca+feo+nio+2*sio+o])


def test_mass_and_element_budgets(monkeypatch):
    monkeypatch.chdir(QUICK)
    code = cells(QUICK / "06_Differentiation.ipynb")
    env = {}
    for idx in (1, 3, 5):
        exec(code[idx], env)
    histories = pd.read_excel("Tables/04_accretion_history.xlsx", sheet_name=None)
    # Replace stale 05 in memory only.
    for key, frame in histories.items():
        events = ad.ImpactEventProcessor(frame).update_global_melting_process()
        env["impact_dict"][key] = ad.update_partial_melting_process(events)
    exec(code[7], env)
    early = env["early_components"].set_index("i")
    mete = pd.read_csv("Tables/Meteorites_composition.csv", index_col=0)
    budget = pd.read_csv(EXAMPLES.parent / "docs/trace_elements/M1.4_mass_budget/M1.4.14_budget.csv")
    beta = budget.query("profile == 'quickstart'").set_index("zone").beta
    # Check each complete four-source sum without relying on platform BLAS.
    weights = early[[z + "_ratio" for z in ZONES]].to_numpy(dtype=float)
    components = mete.mul(beta, axis=1)[list(ZONES)].to_numpy(dtype=float)
    assert np.isfinite(weights).all() and np.isfinite(components).all()
    bulk = np.array([
        [fsum(w * n for w, n in zip(row, species, strict=True))
         for species in components]
        for row in weights
    ])
    assert np.isfinite(bulk).all()
    np.testing.assert_allclose(list(map(atoms, bulk)), list(map(atoms, early[mete.index].values)),
                               rtol=0, atol=1e-12)
    errors, residuals, inherited = [], [], 0
    for key, frame in histories.items():
        lib = {i: (r.m_e, atoms(r[mete.index].values)) for i, r in early.iterrows()}
        written = set()
        output = env["df_dict"][key]
        assert len(output) == len(frame)
        for h, (_, r) in zip(frame.itertuples(), output.iterrows()):
            assert r.target_id == h.product_id and r.Time == h.Time
            impactor = h.indexj if h.indexi == h.product_id else h.indexi
            inherited += int(impactor in written)
            written.add(h.product_id)
            m, x = lib.pop(h.indexi)
            n, y = lib.pop(h.indexj)
            assert abs(r.m_e - (m+n)) < 1e-12
            v = atoms(r[mete.index].to_numpy(dtype=float))
            errors.append(abs(h.Mass - r.m_e) / r.m_e)
            residuals.append(np.max(abs(v - (m*x+n*y)/(m+n))))
            lib[h.product_id] = (r.m_e, v)
    print("Events, inherited impactors, maximum mass and inventory errors:",
          len(errors), inherited, max(errors), max(residuals))
    assert (len(errors), inherited) == (264, 67)
    assert max(errors) < 5e-6
    assert max(residuals) < 1e-12
