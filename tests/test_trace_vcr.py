"""Stage A V/Cr branch, S3 interaction, inventory and history checks."""

from dataclasses import replace
from math import fsum, log10, nextafter
from pathlib import Path

import pandas as pd
import pytest

from accrediff.chemistry import KDCalculator
from accrediff.constant import M_EARTH_KG, Elements
from accrediff.trace_elements import Pair, replay_vcr
from accrediff.trace_elements.core import check
from accrediff.trace_elements.vanadium_chromium import (
    Local,
    base_log_kd,
    interaction,
    log_d,
    merge,
    pressure,
    solve,
)
from accrediff.trace_elements.vcr_history import laboratory

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "docs/trace_elements"
DATA = DOC / "M1.3_literature_review/assessments"
LOCAL = Local(40, 3000, 1, 3, 0.85, 0.30, 0.03, 0.08)
TOTAL = {"V": 0.002, "Cr": 0.01}


@pytest.mark.parametrize("el,n,upper", [("V", 3, 100), ("Cr", 2, 74)])
def test_effective_valence(el, n, upper):
    for p in [0.5, 3, 5, upper]:
        L = base_log_kd(el, p, 2500)
        assert abs(L - log10(KDCalculator().get_KD(el, p, 2500))) < 1e-10
        assert log_d(el, L, -3) - log_d(el, L, -2) == pytest.approx(n / 4)
    for p in [
        0,
        0.1,
        nextafter(0.5, 0),
        nextafter(3, 4),
        4,
        nextafter(5, 4),
        nextafter(upper, 101),
    ]:
        with pytest.raises(ValueError):
            base_log_kd(el, p, 2500)
    assert interaction(el, 3000, 0.02, 0, 0) == (0, 0)


def test_branch_boundary_and_silicon():
    assert pressure("V", 75) == "M02" and pressure("Cr", 75) == "above"
    assert interaction("Cr", 3000, 0.01, 0, 0.04)[1] < 0
    o, si = interaction("V", 3000, 0.01, 0.03, 0.08)
    assert o > 0 > si
    with pytest.raises(ValueError):
        interaction("V", 3000, 0.5, 0.25, 0.25)
    with pytest.raises(ValueError):
        log_d("Cr", 1, float("nan"))


@pytest.mark.parametrize("case", ["S1_fixed", "S3_fixed", "S3_full"])
def test_fischer(case):
    r = solve(
        LOCAL,
        TOTAL,
        development=True,
        corrected=case != "S1_fixed",
        fixed=case.endswith("fixed"),
    )
    assert (
        r.residual_dex <= 1e-10 and r.residual_fraction <= 1e-12 and r.evaluations <= 64
    )
    ref = pd.read_csv(DATA / "Fischer2017_S4.csv", float_precision="round_trip")
    for x in ref[ref.case == case].itertuples():
        p = r.phases[x.element]
        assert (
            abs(p.core - x.metal_mol) < 1e-14 and abs(p.mantle - x.silicate_mol) < 1e-14
        )
        assert abs(r.log_kd[x.element] - x.logKD) < 1e-10
        assert abs(log_d(x.element, r.log_kd[x.element], r.iw_x) - log10(x.D)) < 1e-10
        check(TOTAL[x.element], p.total)


def test_low_pressure():
    for p in [0.5, 2, 3]:
        local = replace(LOCAL, p=p)
        r = solve(local, TOTAL, development=True)
        assert r == solve(local, TOTAL, development=True, corrected=False)
        a = KDCalculator().get_KD("Cr", p, local.t) * local.fe
        check(a / (a + local.feo), r.phases["Cr"].core / TOTAL["Cr"])


@pytest.mark.parametrize("p", [0.1, 3.6, 4.9999, 75, 110])
def test_no_fallback(p):
    with pytest.raises(ValueError, match="pressure"):
        solve(replace(LOCAL, p=p), TOTAL, development=True)


@pytest.mark.parametrize(
    "bad",
    [{"fe": 0}, {"feo": 0}, {"metal": 0.3}, {"oxygen": -0.1}, {"t": float("nan")}],
)
def test_invalid(bad):
    with pytest.raises(ValueError):
        replace(LOCAL, **bad)


def test_zero_and_authorization():
    with pytest.raises(PermissionError):
        solve(LOCAL, TOTAL)
    with pytest.raises(PermissionError):
        replay_vcr(ROOT)
    zero = solve(replace(LOCAL, p=0.1), {"V": 0, "Cr": 0}, development=True)
    assert not zero.log_kd
    only_v = solve(replace(LOCAL, p=75), dict(TOTAL, Cr=0), development=True)
    assert only_v.phases["Cr"].total == 0 and only_v.phases["V"].total == pytest.approx(
        0.002
    )
    with pytest.raises(ValueError):
        solve(LOCAL, {"Cr": 1}, development=True)


@pytest.mark.parametrize("u,v", [(0.7, 0), (0.3, 0.6), (0.7, 0.025)])
def test_four_reservoirs(u, v):
    a = {k: Pair(x * 0.7, x * 0.3) for k, x in TOTAL.items()}
    b = {k: Pair(x * 0.8, x * 0.2) for k, x in TOTAL.items()}
    out, free, eq = merge(LOCAL, a, b, u=u, v=v, free_o=0.1, development=True)
    net = 0
    for k, f in [("V", 1.5), ("Cr", 1)]:
        check(out[k].total, TOTAL[k] * 2)
        check(out[k].core, a[k].core + (1 - u) * b[k].core + eq.phases[k].core)
        net += f * (out[k].mantle - a[k].mantle - b[k].mantle)
    check(0.1 - net, free)
    with pytest.raises(ValueError, match="oxygen"):
        merge(LOCAL, a, b, u=u, v=v, free_o=0, development=True)


def test_archive():
    d = laboratory(ROOT)
    assert d.element.value_counts().to_dict() == {"V": 112, "Cr": 137}
    assert d.formula_delta.abs().max() < 1e-10
    assert (
        len(d[d.branch == "gap"]) == 7
        and d.loc[d.branch == "gap", "corrected"].isna().all()
    )
    for k, limit, n, base, full in [
        ("V", 0.000239, 35, 0.385, 0.137),
        ("Cr", 0.000125, 35, 0.167, 0.105),
    ]:
        sub = d[d.element == k]
        assert sub.rebuild_error.abs().max() < limit
        sample = sub[(sub.branch == "M02") & (sub.X_C == 0)]
        assert len(sample) == n
        for col, expected in [("base_error", base), ("corrected_error", full)]:
            assert abs(sample[col].pow(2).mean() ** 0.5 - expected) < 0.00051


@pytest.mark.parametrize(
    "goal,size,valid,below,gap",
    [(4189, 285, 77, 123, 0), (2768, 193, 58, 70, 15), (4755, 53, 17, 19, 5)],
)
def test_history(goal, size, valid, below, gap, coreless_events):
    h, l = replay_vcr(ROOT, goal, development=True)
    assert len(h) == size and h.status.eq("development_only").sum() == valid
    assert h.iloc[-1].status == "blocked"
    single = h.phase.eq("silicate_only")
    assert set(h.loc[single, "key"]) == coreless_events[goal]
    ok = h.status.eq("development_only")
    assert h.local_phase_status.eq("no_two_phase").equals(single & ~ok)
    assert h.local_phase_status.eq("silicate_only").equals(single & ok)
    assert (single & ok).sum() == {4189: 6, 2768: 9, 4755: 2}[goal]
    assert (
        h.loc[single & ok, ["base_V_p", "base_Cr_p", "S3_V_p", "S3_Cr_p"]]
        .eq(0)
        .all()
        .all()
    )
    assert h.loc[h.inherited_no_two_phase, "status"].eq("blocked").all()
    assert h.loc[single, "X_FeO"].gt(0).all()
    missing = [
        "IW_X_native",
        "X_Fe",
        "X_O",
        "X_Si",
        "V_logDX_dilute",
        "Cr_logDX_dilute",
    ]
    assert h.loc[single, missing].isna().all().all()
    ref = pd.read_csv(DOC / "Quickstart_KE/initial.csv", float_precision="round_trip")
    ref = ref[ref.carrier.isin(l.carrier_at_cut)]
    expected = pd.read_csv(DOC / "M1.8_applicability/pressure.csv")
    for k in ["V", "Cr"]:
        col = h[k + "_branch"]
        assert col.eq("below").sum() == below and col.eq("gap").sum() == gap
        assert h[k + "_KD_delta"].max() < 1e-10
        assert h.loc[h.status == "blocked", "S3_" + k + "_mantle_mol"].isna().all()
        assert h["S3_" + k + "_balance_rel"].max() < 1e-12
        check(
            fsum(ref.leaf_mass_Mearth * ref[k + "_bulk_g_per_kg"])
            * M_EARTH_KG
            / Elements[k],
            h.iloc[-1][k + "_bulk_mol"],
            1e-10,
        )
        for r in expected[
            (expected.goal == goal) & (expected.element == k)
        ].itertuples():
            keys = set(
                h.loc[
                    (h.kind.eq("initial") == (r.stage == "initial"))
                    & col.isin(["below", "gap", "above"]),
                    "key",
                ]
                .str.split("-")
                .str[-1]
            )
            assert keys == set(r.carrier_or_raw_line.split("|"))
    if goal == 4189:
        main = h[(h.target == goal) & (h.kind != "initial")].iloc[0]
        assert (
            main.key == "line-5267"
            and not main.inherited
            and main.status == "development_only"
        )
        assert h.query("key=='init-4722'").iloc[0].V_branch == "below"


@pytest.mark.parametrize("k,n", [("V", 3), ("Cr", 2)])
def test_redox_partial_derivative(k, n):
    # Change only FeO with fixed phase totals and KD.
    more_oxidized = replace(LOCAL, feo=LOCAL.feo * 10**0.5)

    def odds(case):
        x = solve(case, TOTAL, development=True, corrected=False, fixed=True)
        return x.phases[k].core / x.phases[k].mantle

    check(10 ** (n / 4), odds(LOCAL) / odds(more_oxidized))


def test_oxygen_stress_and_stable_minor_phase():
    r = solve(replace(LOCAL, feo=1.0e-24), TOTAL, development=True)
    for k, part in r.phases.items():
        assert part.mantle > 0
        assert part.core == TOTAL[k]
    # Even with eSi=0, Cr's Si conversion changes the coupled solution.
    a = solve(LOCAL, TOTAL, development=True)
    b = solve(replace(LOCAL, silicon=0), TOTAL, development=True)
    assert a.log_kd["Cr"] != b.log_kd["Cr"]
