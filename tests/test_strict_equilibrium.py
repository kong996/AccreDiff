"""Independent checks for the strict, sulfur-free equilibrium path."""

from dataclasses import replace
from decimal import Decimal, localcontext
from math import isfinite, log10

import pytest

from accrediff.differentiation import KD_Params
from accrediff.strict_equilibrium import EquilibriumError, solve_strict

# Quickstart 06 inputs before changing the solver, with the independently
# conserved O_L of zero in place of the CSV / phase-reconstruction residue.
# Columns: line, F, N, S, KD_Ni, KD_Si, MgO, AlO1.5, CaO, KD_O, lower bound.
# The bounds were evaluated with rational endpoints on 16 intervals and
# upward-rounded sqrt. Only the values needed for these tests are retained.
CASES = [
    (
        5267,
        0.00023681840940669433,
        1.017681090553216e-5,
        0.0002736361852403042,
        6.92036164243495,
        0.00012702320818004566,
        0.00028198545804361324,
        2.2362688749995774e-5,
        1.6326940669397416e-5,
        0.23718955361522076,
        0.43186369303608646,
    ),
    (
        5551,
        0.00019273083378404594,
        8.272686818518416e-6,
        0.00022270413372063987,
        16.907588633035633,
        4.004525424992325e-5,
        0.00022949935198232735,
        1.8200309378764976e-5,
        1.3287998358061005e-5,
        0.13496591350483927,
        0.32648509304988654,
    ),
    (
        5770,
        0.0010740526406121833,
        1.7208161146586325e-5,
        0.005452947453722395,
        14.46673769041191,
        4.829470938577709e-5,
        0.005729703390244867,
        0.0004828085976019096,
        0.00035203254665162545,
        0.14848234538023986,
        1.886809856536159,
    ),
    (
        5780,
        0.00024311519022458323,
        1.0449132540497962e-5,
        0.0002809101636447051,
        5.49042599308984,
        0.000231635227722504,
        0.00028948138232677453,
        2.29571485593805e-5,
        1.6760954224147962e-5,
        0.29239751237346495,
        0.4507777461069045,
    ),
    (
        5277,
        0.00017340950519085743,
        7.439610100829457e-6,
        0.00020038182573876642,
        60.95928951385035,
        1.0023243726636555e-5,
        0.0002064959388022092,
        1.6376037401395952e-5,
        1.1956102150394384e-5,
        0.09395222063501008,
        0.1559644477593234,
    ),
    (
        5529,
        0.00022818197819057166,
        9.80345413468686e-6,
        0.0002636593196986392,
        32.051443073859645,
        1.2776951094330618e-5,
        0.00027170417529297745,
        2.1547337746797556e-5,
        1.5731655030770736e-5,
        0.0843689296636583,
        0.23738148462773134,
    ),
]


@pytest.fixture(params=CASES, ids=lambda row: f"line-{row[0]}")
def collision(request):
    _, f, n, s, k, h, u, m, ca, target, bound = request.param
    return KD_Params(f, n, s, 0.0, k, h, u, m, ca), target, bound


def scaled(p, factor):
    return replace(
        p,
        **{
            name: factor * getattr(p, name)
            for name in ("Fe_t", "Ni_t", "Si_t", "O_L", "u", "m", "n")
        },
    )


@pytest.mark.parametrize("factor", [1e-10, 1.0, 1000.0])
def test_single_phase_requires_certificate_and_zero_provenance(collision, factor):
    p, target, bound = collision
    p = scaled(p, factor)
    with pytest.raises(EquilibriumError):
        solve_strict(p, target)
    r = solve_strict(p, target, conserved_zero=True)
    assert r.phase == "silicate_only"
    assert r.lower_bound > target
    assert r.lower_bound == pytest.approx(bound, rel=1e-12, abs=0)
    assert (r.x_, r.y_, r.z_) == (p.Fe_t, p.Ni_t, p.Si_t)
    assert (r.a_, r.b_, r.c_, r.d_) == (0, 0, 0, 0)
    assert (r.KD_O_, r.residual, r.residuals, r.iw) == (None, None, None, None)


def test_roundoff_is_not_evidence_of_a_physical_metal_inventory(collision):
    p, target, _ = collision
    for sign in (-1, 1):
        contaminated = replace(p, O_L=sign * 1e-16 * p.Fe_t)
        for flag in (False, True):
            with pytest.raises(EquilibriumError):
                solve_strict(contaminated, target, conserved_zero=flag)


def check_original_equations(p, target, r):
    """Use the original phase fractions and independently sum the O inventory."""
    assert r.phase == "two_phase"
    assert all(isfinite(e) and abs(e) <= 1e-12 for e in r.residuals)
    assert len(r.residuals) == 3
    assert r.KD_O_ == pytest.approx(target, rel=1e-12, abs=0)
    with localcontext() as ctx:
        ctx.prec = 75
        x, y, z, a, b, c, d = map(Decimal, (r.x_, r.y_, r.z_, r.a_, r.b_, r.c_, r.d_))
        assert min(x, y, z, a, b, c, d) > 0
        f, n, s, ol = map(Decimal, (p.Fe_t, p.Ni_t, p.Si_t, p.O_L))
        for amount, inventory in [
            (x + a, f),
            (y + b, n),
            (z + c, s),
            (x + y + 2 * z + d, f + n + 2 * s - ol),
        ]:
            assert abs(amount / inventory - 1) < Decimal("2e-15")
        met = a + b + c + d
        sil = x + y + z + sum(map(Decimal, (p.u, p.m, p.n)))
        fe, feo = a / met, x / sil
        activity = Decimal("1.148") * feo + Decimal("1.319") * feo**2
        kd = (
            (b / met) * feo / ((y / sil) * fe),
            (c / met) * feo**2 / ((z / sil) * fe**2),
            fe * (d / met) / activity,
        )
        for actual, expected in zip(kd, (p.KD_Ni, p.KD_Si, target)):
            assert abs(actual / Decimal(expected) - 1) < Decimal("1.001e-12")
        assert r.iw == pytest.approx(2 * log10(float(feo / fe)), abs=1e-12)


# A zero-inventory initialization that *does* have a two-phase solution.
CI = KD_Params(
    0.2852894840539527,
    0.015552470793756748,
    0.3280828764680285,
    0.0,
    161.7787731891951,
    1.5686528241650805e-5,
    0.3380934307944557,
    0.02681229810122081,
    0.01957558883919595,
)
CI_TARGET = 0.16961674731081652


@pytest.mark.parametrize(
    "p,target",
    [
        (CI, CI_TARGET),
        (KD_Params(8.0, 1.5, 3.25, 2.5, 1.5, 0.1875, 1.0, 1.0, 1.0), 0.116),
        (replace(CI, KD_Si=1e-20), CI_TARGET),
    ],
)
def test_two_phase_direct_residuals_and_unit_invariance(p, target):
    reference = None
    for factor in (1.0, 1e-10, 10.0, 1000.0, 1e10):
        q = scaled(p, factor)
        r = solve_strict(q, target, conserved_zero=(q.O_L == 0))
        check_original_equations(q, target, r)
        values = tuple(v / factor for v in (r.x_, r.y_, r.z_, r.a_, r.b_, r.c_, r.d_))
        if reference is None:
            reference = values
        else:
            assert values == pytest.approx(reference, rel=2e-10, abs=0)


def test_exhaustion_cannot_authorize_single_phase_or_a_grid_point():
    with pytest.raises(EquilibriumError):
        solve_strict(CI, CI_TARGET, max_iter=1, conserved_zero=True)


@pytest.mark.parametrize("target", [0.0, -1.0, float("inf"), float("nan")])
def test_reject_invalid_targets_even_with_provenance(collision, target):
    p, _, _ = collision
    with pytest.raises(EquilibriumError):
        solve_strict(p, target, conserved_zero=True)


@pytest.mark.parametrize(
    "field,value",
    [
        ("Fe_t", 0.0),
        ("u", -1.0),
        ("Si_t", float("nan")),
        ("KD_Ni", float("inf")),
        ("KD_Si", -0.1),
        ("O_L", 10.0),
    ],
)
def test_reject_unphysical_inputs(field, value):
    with pytest.raises(EquilibriumError):
        solve_strict(replace(CI, **{field: value}), CI_TARGET)


# O_L reconstructed from the unmodified Quickstart tables with the legacy
# CSV parser. The positive 5780 residue produces a spurious root above 1 ulp.
CSV_DRIFT = {
    5267: -7.792703114739563e-20,
    5551: 1.7787691892340307e-20,
    5770: -1.0333801956502464e-19,
    5780: 6.268043809681823e-20,
    5277: -8.470329472543003e-21,
    5529: 6.776263578034403e-21,
}


@pytest.mark.parametrize("row", CASES, ids=lambda row: str(row[0]))
def test_legacy_csv_noise_does_not_create_a_two_phase_solution(row):
    line, f, n, s, k, h, u, m, ca, target, _ = row
    p = KD_Params(f, n, s, CSV_DRIFT[line], k, h, u, m, ca)
    for factor in (1e-8, 1.0, 1000.0):
        with pytest.raises(EquilibriumError):
            solve_strict(scaled(p, factor), target)


def test_truthy_string_is_not_a_zero_certificate():
    with pytest.raises(EquilibriumError):
        solve_strict(CI, CI_TARGET, conserved_zero="False")


def test_public_strict_solver_and_model_scope():
    import accrediff as ad

    direct = solve_strict(CI, CI_TARGET, conserved_zero=True)
    assert (
        ad.ForwardKDOSolver(CI).solve_x_for_KD_O(CI_TARGET, conserved_zero=True)
        == direct
    )
    with pytest.raises(ad.EquilibriumError):
        ad.ForwardKDOSolver(CI, KD_oxygen="unknown").solve_x_for_KD_O(CI_TARGET)
    for invalid in (1.2, False, -1):
        with pytest.raises(ad.EquilibriumError):
            ad.ForwardKDOSolver(CI).solve_x_for_KD_O(CI_TARGET, max_iter=invalid)


def test_small_fixed_feo_is_retained():
    from accrediff.differentiation import ForwardKDOSolver

    kd, state = ForwardKDOSolver(CI).compute_KD_O_from_x(1e-30)
    assert isfinite(kd) and kd > 0
    assert state["x_"] == pytest.approx(1e-30, rel=1e-15, abs=0)
