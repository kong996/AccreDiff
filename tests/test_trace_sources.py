from pathlib import Path

import pandas as pd
import pytest

from accrediff.constant import M_EARTH_KG
from accrediff.trace_elements import Budget, evolve, trace_nico
from accrediff.trace_elements.core import CO, NI, O
from accrediff.trace_elements.provenance import Transfer, metrics, versions

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "docs/trace_elements"


def read(name):
    return pd.read_csv(DOC / "M1.7_coupling" / name, float_precision="round_trip")


def test_opt_in():
    with pytest.raises(PermissionError):
        trace_nico(ROOT)


@pytest.mark.parametrize(
    "goal,n,b", [(4189, 1052, 159), (2768, 444, 94), (4755, 101, 32)]
)
def test_history(goal, n, b, inventory_reference):
    events, rows, stages = trace_nico(ROOT, goal, development=True)
    end = rows[rows.snapshot == "end"]
    assert end.origin.nunique() == n and end.join_index.nunique() == b
    assert not events.approved.any()
    for el, src in end.groupby("element"):
        assert len(src) == n
        assert src.bulk_share.sum() == pytest.approx(1, abs=1e-12)
        if goal != 4189 and el == "Co":
            assert (
                src.status.eq("blocked").all()
                and src.reason.str.contains("pressure").all()
            )
            assert src.mantle_share.isna().all() and src.core_mol.isna().all()
            assert stages[stages.element == el].mantle_share.isna().all()
            continue
        assert src.status.eq("native_only" if goal == 2768 else "development").all()
        for phase in ("core", "mantle"):
            x = src[phase + "_mol"]
            assert (x - src["reverse_" + phase + "_mol"]).abs().max() / x.sum() < 1e-10
        assert ((src.mantle_mol + src.core_mol) / src.bulk_mol - 1).abs().max() < 1e-10
        assert (
            src.relative_contribution * src.mass_share - src.mantle_share
        ).abs().max() < 1e-12
        d = stages[(stages.element == el) & (stages.scheme == "D17_overlap")].set_index(
            "group"
        )
        assert (
            abs(
                d.loc["IIa", "mantle_share"]
                + d.loc["IIb", "mantle_share"]
                - d.loc["II", "mantle_share"]
            )
            < 1e-12
        )
        if goal == 4189:
            pilot = pd.read_csv(DOC / "Stage_A_acceptance/4189_pilot.csv")
            expected = pilot[pilot.element == el].set_index("zone")
            _, leaves = inventory_reference(goal, el)
            by_zone = leaves.groupby("zone")[["bulk", "mantle", "share"]].sum()
            expected["bulk_share"] = by_zone.bulk / by_zone.bulk.sum()
            expected["retention"] = by_zone.mantle / by_zone.bulk
            expected["mantle_share"] = by_zone.share
            actual = metrics(src, ["zone"]).set_index("zone")
            for k in ("retention", "bulk_share", "mantle_share"):
                assert (actual[k] - expected[k]).abs().max() < 1e-10
    ni = rows[rows.element == "Ni"]
    snap, leaves = inventory_reference(goal, "Ni")
    # Check every origin against the independent g/kg supply before aggregation.
    supply = leaves.set_index("origin", verify_integrity=True).bulk.sort_index()
    final = ni[ni.snapshot == "end"].set_index("origin", verify_integrity=True)
    delivered = final.bulk_mol.sort_index() * NI / M_EARTH_KG
    assert delivered.index.equals(supply.index)
    assert ((delivered / supply - 1).abs() < 1e-12).all()
    for r in snap[snap.goal == goal].itertuples():
        part = ni[ni.snapshot == r.snapshot]
        assert abs(part.observation_Myr.iloc[0] - r.time_Myr) < 1e-10
        for phase in ("core", "mantle"):
            assert (
                abs(
                    part[phase + "_mol"].sum()
                    * NI
                    / M_EARTH_KG
                    / getattr(r, "Ni_" + phase + "_Mearth")
                    - 1
                )
                < 1e-10
            )
    batch = pd.read_csv(DOC / "Quickstart_KE/batches.csv", float_precision="round_trip")
    actual = ni[ni.snapshot == "end"].groupby("join_index").mantle_share.sum()
    intervals = batch[batch.goal == goal].set_index("main_event")
    expected = leaves.groupby("join_index").share.sum()
    assert expected.index.equals(intervals.index)
    assert (
        actual.index.equals(expected.index) and (actual - expected).abs().max() < 1e-10
    )
    ref = read("M1.7.5_stages.csv")
    actual = stages[stages.element == "Ni"].set_index(["scheme", "group"])
    expected = ref[ref.goal == goal].set_index(["scheme", "group"])
    for scheme, group in expected.index:
        if scheme == "LGI":
            j = snap.set_index("snapshot").at["pre", "main_event"]
            idx = intervals.index
            weights = {"pre": idx < j, "LGI": idx == j, "post": idx > j}[group]
        else:
            lo, hi = {
                "I": (0, 0.6),
                "II": (0.6, 0.995),
                "III": (0.995, 1),
                "IIa": (0.6, 0.9),
                "IIb": (0.9, 0.995),
            }[group]
            weights = (
                intervals.x_post.clip(lo, hi) - intervals.x_pre.clip(lo, hi)
            ) / intervals.mass_share
        expected.at[(scheme, group), "mass_share"] = (
            intervals.mass_share * weights
        ).sum()
        expected.at[(scheme, group), "final_mantle_Ni_share"] = (
            leaves.groupby("join_index").share.sum() * weights
        ).sum()
    assert actual.index.equals(expected.index)
    assert (actual.mantle_share - expected.final_mantle_Ni_share).abs().max() < 1e-10
    assert (actual.mass_share - expected.mass_share).abs().max() < 1e-10


def test_mixed_origin():
    s = pd.read_csv(DOC / "Quickstart_KE/sources.csv", float_precision="round_trip")
    s = s[s.goal == 4189].copy()
    parts = s[s.origin.isin([4995, 2868])].copy()
    s.loc[parts.index, "mass_Mearth"] -= 0.0002
    parts["mass_Mearth"] = 0.0002
    parts["zone"] = parts.zone.iloc[::-1].values
    mixed = pd.concat([s, parts], ignore_index=True)
    _, rows, _ = trace_nico(ROOT, development=True, sources=mixed)
    src = rows[(rows.snapshot == "end") & (rows.element == "Co")]
    assert len(src) == 1054 and src.origin.nunique() == 1052
    assert (src.groupby("origin").component_fraction.sum() - 1).abs().max() < 1e-12
    assert src[src.origin == 4995].zone.nunique() == 2
    with pytest.raises(ValueError, match="origin coverage"):
        trace_nico(ROOT, development=True, sources=s.iloc[1:])
    with pytest.raises(ValueError, match="duplicate origin"):
        trace_nico(
            ROOT,
            development=True,
            sources=pd.concat([s, parts.assign(zone=parts.zone.iloc[::-1].values)]),
        )


def test_minor_transfer():
    budget = Budget(1, 0.5, 1, 1, 1, 0.1, 0.05, 0.35 - CO - O)
    _, r = evolve(
        "a",
        budget,
        {"Ni": 1, "NiO": 1, "Fe": 1, "FeO": 1e-18},
        2,
        2000,
        0.3,
        0.3,
        development=True,
    )
    assert r["Co_p"] == 1 and r["Co_p_mantle"] > 0
    t = Transfer("c", ("a", "b"), 1.0, 1.0, r["Co_p"], r["Co_p_mantle"])
    assert (
        t.forward(0.0, 1.0, False)[1] == t.transpose(0.0, 1.0)[0][1] == r["Co_p_mantle"]
    )


def test_analytic_chain():
    t = Transfer("c", ("a", "b"), 0.3, 0.4, 0.75, 0.25)
    assert t.forward(2, 8, False) == pytest.approx((4.4, 5.6))
    assert t.forward(6, 4, True) == pytest.approx((8.55, 1.45))
    second = Transfer("e", ("c", "d"), 0.7, 0.5, 0.6, 0.4)
    left, _ = second.transpose(0, 1)
    a, b = t.transpose(*left)
    assert (2 * a[0] + 8 * a[1], 6 * b[0] + 4 * b[1]) == pytest.approx(
        (5.6 * 0.7, 1.45 * 0.7)
    )


def test_same_time_and_reuse():
    h = pd.DataFrame(
        {
            "key": list("abcd"),
            "time_Myr": [1] * 4,
            "target": [1, 2, 1, 1],
            "impactor": [0, 0, 2, 2],
            "kind": ["initial", "initial", "partial", "global"],
        }
    )
    assert versions(h.iloc[:3], 1).iloc[-1].parents == ("a", "b")
    with pytest.raises(ValueError, match="inactive"):
        versions(h, 1)
    with pytest.raises(ValueError):
        versions(h.iloc[:3].assign(key=list("aba")), 1)


def test_unknown_and_zero():
    df = pd.DataFrame(
        [
            {
                "goal": 1,
                "simulation": "s",
                "composition": "v",
                "snapshot": "end",
                "status": "development",
                "element": "Co",
                "zone": None,
                "mass_kg": 1,
                "bulk_mol": 0,
                "core_mol": 0,
                "mantle_mol": 0,
            }
        ]
    )
    out = metrics(df, ["zone"])
    assert len(out) == 1 and out.mass_share.iloc[0] == 1
    assert out.retention.isna().all() and out.mantle_share.isna().all()
