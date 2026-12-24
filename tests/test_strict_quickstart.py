"""Read-only strict replay of all Quickstart 03 and 06 inputs."""

from dataclasses import replace
from math import fsum, isfinite
from pathlib import Path

import pandas as pd
import pytest

from accrediff.differentiation import ForwardKDOSolver
from accrediff.strict_quickstart import run_strict_quickstart

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "examples" / "quickstart" / "Tables"
LINEAGE = ROOT / "docs" / "trace_elements" / "M1.7_coupling" / "M1.7.1_events.csv"
SINGLE = {5267, 5551, 5770, 5780, 5277, 5529}
METAL = ("Fe", "Ni", "Si", "O")


@pytest.fixture(scope="module")
def replay():
    return run_strict_quickstart(TABLES)


def test_all_states_and_zero_provenance(replay):
    h = replay.diagnostics
    initial = h.loc[h.stage == "03"]
    impacts = h.loc[h.stage == "06"]
    assert len(h) == 1508
    assert len(initial) == len(replay.initial) == 1244
    assert initial.phase.eq("two_phase").all()
    assert initial.conserved_zero.sum() == 271
    assert initial.conserved_zero.tolist() == replay.initial.CI_ratio.eq(1).tolist()
    assert impacts.conserved_zero.sum() == 13
    assert (impacts.conserved_zero & impacts.phase.eq("two_phase")).sum() == 7
    assert h.conserved_zero.tolist() == h.O_L.eq(0.0).tolist()
    assert h.balance_rel.max() <= 1e-12
    assert impacts.merger_balance_rel.max() <= 1e-12
    assert impacts.groupby("sheet").size().to_dict() == {
        "planets_1": 142,
        "planets_2": 96,
        "planets_3": 26,
    }
    for row in h.itertuples():
        p, r = row.params, row.result
        if r.phase == "silicate_only":
            assert row.conserved_zero and r.lower_bound > row.target_kd
            assert (r.a_, r.b_, r.c_, r.d_) == (0, 0, 0, 0)
            assert (r.x_, r.y_, r.z_) == (p.Fe_t, p.Ni_t, p.Si_t)
            assert r.iw is None and r.residuals is None and r.KD_O_ is None
            continue
        assert r.phase == "two_phase"
        assert all(isfinite(value) and value > 0 for value in amounts(r))
        metal = fsum([r.a_, r.b_, r.c_, r.d_])
        silo = fsum([r.x_, r.y_, r.z_, p.u, p.m, p.n])
        feo = r.x_ / silo
        # Independent evaluation from phase fractions, with no denominator floor.
        rel = (
            r.b_ * r.x_ / (r.y_ * r.a_ * p.KD_Ni),
            r.c_ * r.x_**2 * metal / (r.z_ * r.a_**2 * silo * p.KD_Si),
            (r.a_ / metal)
            * (r.d_ / metal)
            / ((1.148 * feo + 1.319 * feo**2) * row.target_kd),
        )
        assert all(abs(v - 1) <= 1e-12 for v in rel), (row.target_id, row.row, rel)


def amounts(r):
    return r.a_, r.b_, r.c_, r.d_, r.x_, r.y_, r.z_


def inventory(row):
    return (
        row.FeO + row.Fe,
        row.NiO + row.Ni,
        row.SiO2 + row.Si,
        fsum([row.FeO, row.NiO, 2 * row.SiO2, row.O]),
        row.MgO,
        row.Al2O3,
        row.CaO,
    )


def test_lineage_locked_metal_and_inventory(replay):
    tree = pd.read_csv(LINEAGE)
    old = pd.read_excel(TABLES / "06_differentiation.xlsx", sheet_name=None)
    leaves = {r.i: r for r in replay.initial.itertuples()}
    singles = set()
    for sheet, table in replay.events.items():
        events = tree.loc[tree.sheet == sheet]
        records = replay.diagnostics.loc[replay.diagnostics.sheet == sheet]
        assert table.columns.tolist() == old[sheet].columns.tolist()
        active = leaves.copy()
        ancestry = {i: [i] for i in leaves}
        ol = {i: q.O_L * q.m_e for i, q in leaves.items()}
        for e, q, h, previous in zip(
            events.itertuples(),
            table.itertuples(),
            records.itertuples(),
            old[sheet].itertuples(),
            strict=True,
        ):
            assert (q.target_id, h.impactor_id) == (e.target, e.impactor)
            assert q.Time == previous.Time and q.target_id == previous.target_id
            for species in (*METAL, "FeO", "NiO", "SiO2", "MgO", "Al2O3", "CaO"):
                assert getattr(q, species) == pytest.approx(
                    getattr(previous, species), rel=1e-12, abs=0
                )
            assert abs(q.m_e - previous.m_e) <= 1e-13
            a, b = active[e.target], active.pop(e.impactor)
            u = 0.3 if h.kind == "partial" else 0.7
            assert h.O_L == pytest.approx(ol[e.impactor] * u, rel=1e-12, abs=0)
            ol[e.target] += ol.pop(e.impactor)
            assert h.total_OL == pytest.approx(ol[e.target], rel=1e-12, abs=0)
            if h.phase == "silicate_only":
                singles.add(e.raw_line)
            for key, local in zip(METAL, amounts(h.result)[:4]):
                locked = getattr(a, key) * a.m_e + (1 - u) * getattr(b, key) * b.m_e
                assert getattr(q, key) * q.m_e == pytest.approx(
                    locked + local, rel=1e-12, abs=0
                )
            active[e.target] = q
            ancestry[e.target].extend(ancestry.pop(e.impactor))
            # Compare with all original leaves, not just the preceding product.
            origins = [leaves[i] for i in ancestry[e.target]]
            for j, value in enumerate(inventory(q)):
                initial = fsum(inventory(v)[j] * v.m_e for v in origins)
                assert value * q.m_e == pytest.approx(initial, rel=1e-10, abs=0)
    assert singles == SINGLE


@pytest.mark.parametrize("factor", [1e-6, 10.0, 1000.0])
def test_unit_scale_for_every_state(replay, factor):
    for h in replay.diagnostics.itertuples():
        p = h.params
        scaled = replace(
            p,
            **{
                k: getattr(p, k) * factor
                for k in ("Fe_t", "Ni_t", "Si_t", "O_L", "u", "m", "n")
            },
        )
        r = ForwardKDOSolver(scaled).solve_x_for_KD_O(
            h.target_kd, conserved_zero=h.conserved_zero
        )
        assert r.phase == h.phase
        for v, ref in zip(amounts(r), amounts(h.result)):
            assert v / factor == pytest.approx(ref, rel=1e-10, abs=0), (h.sheet, h.row)
