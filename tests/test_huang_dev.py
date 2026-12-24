"""Independent checks for development-only local Mo, W and Ru exchange."""

from math import log, log1p, log10

import pytest

from accrediff.trace_elements.huang_dev import partition


@pytest.fixture
def row():
    return {
        "phase": "two_phase",
        "P_GPa": 11,
        "T_K": 2473,
        "local_Fe": 82,
        "local_O": 5,
        "local_Si": 8,
        "local_Ni": 5,
        "local_MgO": 50,
        "local_CaO": 3,
        "local_FeO": 12,
        "local_NiO": 1,
        "local_SiO2": 40,
        "local_Al2O3": 4,
    }


def test_huang_dilute_exchange(row):
    # Ma Eq. 23 with O and Si, keeping the ordered pair terms separate.
    a, b = 0.05, 0.08
    u, v = 1 / (1 - a), 1 / (1 - b)
    cross = (
        -a * b * (1 + log1p(-a) / a + log1p(-b) / b)
        + a * b * (1 + log1p(-b) / b - u)
        + b * a * (1 + log1p(-a) / a - v)
        + 0.5 * a * a * b * b * (u + v - 1)
        - a * a * b * b * (u + v + 0.5 * a * u * u - 1)
        - b * b * a * a * (v + u + 0.5 * b * v * v - 1)
    )
    scale = 1873 / 2473
    fe = scale / log(10) * (-(a + log1p(-a)) + 12.4 * (b + log1p(-b)) - 7 * cross)
    ratio = 0.82 * 114 / 12
    nbo = 2 * (50 + 3 + 12 + 1 - 4) / 48
    mo = 4.1 - (5563 + 215 * 11) / 2473 - 0.60 * (nbo - 2.7)
    w = 1.8 - (6942 + 84 * 11) / 2473 - 0.69 * (nbo - 2.7)
    for element, model, expected in (
        (
            "Mo",
            "full",
            mo + fe + 2 * log10(ratio) + scale * (-17 * log10(0.95) + 29 * log10(0.92)),
        ),
        ("Mo", "S3", mo + fe + 2 * log10(ratio)),
        ("W", "full", w + 2 * fe + 3 * log10(ratio) - scale * 15 * log10(0.95)),
    ):
        out = partition(row, element, development=True, model=model)
        assert out["flags"] == ""
        assert out["nbo_t"] == pytest.approx(nbo)
        assert log10(out["D"]) == pytest.approx(expected, abs=1e-13)
        assert out["p"] == pytest.approx(114 / (114 + 100 * 10**expected))


@pytest.mark.parametrize("element", ["Mo", "W", "Ru"])
def test_development_and_phase_guards(row, element):
    with pytest.raises(PermissionError):
        partition(row, element)
    for bad in (
        {"phase": "silicate_only"},
        {"local_Ni": 90},
        {"local_S": 0.01},
        {"local_FeO": 0},
        {"local_O": -1},
        {"T_K": float("nan")},
    ):
        with pytest.raises(ValueError):
            partition({**row, **bad}, element, development=True)
    baseline = partition(row, element, development=True)
    for factor in [1e-22, 1e22]:
        r = {k: v * factor if k.startswith("local_") else v for k, v in row.items()}
        out = partition(r, element, development=True)
        assert out["p"] == pytest.approx(baseline["p"], rel=1e-13, abs=0)
        assert out["D"] == pytest.approx(baseline["D"], rel=1e-13)


def test_ru_sulfur_free(row):
    out = partition(row, "Ru", development=True)
    kd = 10 ** (0.74 + (12760 - 63 * 11) / 2473)
    assert out["D"] == pytest.approx(kd * 0.82 * 114 / 12)
    assert out["p"] == pytest.approx(1 / (1 + kd * 82 / 12), rel=1e-13)
    assert out["flags"] == "extrapolated_Ru"
    assert out["nbo_t"] is None


def test_structure_and_extrapolation(row):
    high = dict(row, P_GPa=25)
    local = partition(high, "W", development=True)
    fixed = partition(high, "W", model="pyrolite", development=True)
    assert local["flags"] == "extrapolated_structure_P25"
    assert fixed["flags"] == ""
    assert fixed["nbo_t"] == 2.7
    assert log10(local["D"] / fixed["D"]) == pytest.approx(
        -0.69 * (local["nbo_t"] - 2.7)
    )
    low = partition(dict(row, P_GPa=0.9, local_FeO=0.01), "Mo", development=True)
    assert "extrapolated_P" in low["flags"]
    assert "extrapolated_D_Fe" in low["flags"]
