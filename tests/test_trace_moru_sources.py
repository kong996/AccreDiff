"""Stage B Mo conditional transfer and Mode 4 whole-body attribution."""

from pathlib import Path

import pandas as pd
import pytest

from accrediff.trace_elements import mo_phase_case, trace_moru
from accrediff.trace_elements.provenance import bulk_paths

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "docs/trace_elements"


@pytest.mark.parametrize(
    "goal,n,b,k", [(4189, 1052, 159, 3), (2768, 444, 94, 3), (4755, 101, 32, 1)]
)
def test_planets(goal, n, b, k):
    events, rows, stages = trace_moru(ROOT, goal, development=True, ru_mode=4)
    assert events.Mo_status.eq("blocked").all() and events.Ru_mode.eq(4).all()
    assert events.Jennings_flags.str.contains("missing_Na2O").all()
    assert events.Huang_flags.str.contains("missing_NBO_T").all()
    assert not events.approved.any()
    assert (
        rows[["core_mol", "mantle_mol", "retention", "relative_contribution"]]
        .isna()
        .all()
        .all()
    )
    assert stages[["core_share", "mantle_share"]].isna().all().all()
    ref = pd.read_csv(
        DOC / f"Stage_A_Mo_Ru/{goal}_sources.csv", float_precision="round_trip"
    ).set_index("origin")
    ni = (
        pd.read_csv(DOC / "Quickstart_KE/batches.csv")
        .query("goal==@goal")
        .set_index("main_event")
    )
    masses = (
        pd.read_csv(DOC / "Quickstart_KE/sources.csv", float_precision="round_trip")
        .query("goal==@goal")
        .set_index("origin")
        .mass_Mearth
    )
    for name in ("Mo", "Ru"):
        ref[name + "_mol"] *= masses / ref.mass_Mearth
        ref[name + "_bulk_share"] = ref[name + "_mol"] / ref[name + "_mol"].sum()
    ref.mass_Mearth = masses
    ref.mass_kg = masses * 5.9722e24
    for el in ("Mo", "Ru"):
        assert events[el + "_source_rel"].max() < 1e-10
        data = rows[rows.element == el]
        assert data.snapshot.nunique() == k
        end = data[data.snapshot == "end"].set_index("origin")
        assert len(end) == n and end.index.equals(ref.index)
        assert (end.bulk_mol / ref[el + "_mol"] - 1).abs().max() < 1e-12
        assert (end.bulk_share - ref[el + "_bulk_share"]).abs().max() < 1e-12
        batches = end.groupby("join_index").mass_share.sum()
        assert len(batches) == b and (batches - ni.mass_share).abs().max() < 1e-12
        for _, frame in data.groupby("snapshot"):
            assert frame.bulk_share.sum() == pytest.approx(1, abs=1e-12)
            assert frame.bulk_mol.sum() == pytest.approx(
                events.set_index("key").at[frame.state_key.iloc[0], el + "_bulk_mol"],
                rel=1e-10,
            )
        d = stages[stages.element == el].set_index("group").bulk_share
        assert abs(d.I + d.II + d.III - 1) < 1e-12 and abs(d.IIa + d.IIb - d.II) < 1e-12
        if k == 3:
            assert abs(d.pre + d.LGI + d.post - 1) < 1e-12
        if goal == 4189:
            assert d.LGI == pytest.approx(
                0.401341 if el == "Mo" else 0.403491, abs=1e-6
            )
    bad = ref.reset_index()
    bad.loc[0, "Ru_mol"] *= 2
    with pytest.raises(ValueError, match="inventory mismatch"):
        bulk_paths(events, bad, ("Mo", "Ru"), {"end": events.iloc[-1].key})


def test_gates():
    with pytest.raises(PermissionError):
        trace_moru(ROOT, ru_mode=4)
    with pytest.raises(ValueError, match="mode 4"):
        trace_moru(ROOT, development=True)


@pytest.fixture
def chain():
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
            "oxygen_mol": [2e-6, 4e-6, 8e-6, 6e-6],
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
            "feo_wt": 7.0,
            "na2o_wt": 0.2,
        }
        for i, key in enumerate(h.key)
    }
    return h, leaves, conditions


def test_conditional_chain(chain):
    events, s = mo_phase_case(*chain, 1, development=True)
    assert events.residual_dex.max() <= 1e-10
    assert events.Mo_status.eq("synthetic").all()
    assert ((s.core_mol + s.mantle_mol) / s.bulk_mol - 1).abs().max() < 1e-12
    for phase in ("core_mol", "mantle_mol"):
        assert (s[phase] / s["reverse_" + phase] - 1).abs().max() < 1e-12
    a, b, c, d, e = events.itertuples()
    expected = [a.Mo_p_mantle * (0.6 + 0.4 * d.Mo_p_mantle)] * 2 + [
        (0.3 * b.Mo_p + b.Mo_p_mantle) * d.Mo_p_mantle,
        (0.7 * c.Mo_p + c.Mo_p_mantle) * e.Mo_p_mantle,
    ]
    assert list(s.mantle_mol / s.bulk_mol) == pytest.approx(expected, rel=1e-12, abs=0)
    assert abs(e.free_O_mol + 2 * s.mantle_mol.sum() - s.oxygen_mol.sum()) < 1e-18


@pytest.mark.parametrize(
    "failure", ["domain", "missing", "oxygen", "permission", "native", "active_s"]
)
def test_phase_rejection(chain, failure):
    h, l, conditions = chain
    if failure == "domain":
        conditions["d"]["na2o_wt"] = None
    if failure == "missing":
        conditions.pop("e")
    if failure == "oxygen":
        l["oxygen_mol"] = 0.0
    if failure == "native":
        h["simulation"] = "quickstart"
    if failure == "active_s":
        conditions["d"]["metal"]["S"] = 0.01
    with pytest.raises(PermissionError if failure == "permission" else ValueError):
        mo_phase_case(h, l, conditions, 1, development=failure != "permission")
