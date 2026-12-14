"""Regression checks for mass conversion, melt pressure and propagation."""
from unittest.mock import Mock

import numpy as np
import pandas as pd
import pytest
from scipy.integrate import solve_ivp

from accrediff.accretion import ImpactEventProcessor, update_partial_melting_process
from accrediff.constant import EARTH_TO_MARS_MASS, M_EARTH_KG, M_MARS_KG
from accrediff.differentiation import P_to_T
from accrediff.melt_model import MeltScalingModel


def test_benchmark_units():
    assert EARTH_TO_MARS_MASS == round(M_EARTH_KG / M_MARS_KG, 2) == 9.31
    assert MeltScalingModel().Mmar == M_MARS_KG == 6.4171e23


def test_surface_and_fixed_step_count(monkeypatch):
    model = MeltScalingModel()
    density = Mock(wraps=model._MeltScalingModel__compute_density)
    monkeypatch.setattr(model, "_MeltScalingModel__compute_density", density)
    pressure = model._MeltScalingModel__compute_pressure
    assert pressure(M_MARS_KG, 1.0) == 0.0
    for invalid in [-0.1, 1.1, np.nan]:
        with pytest.raises(ValueError):
            pressure(M_MARS_KG, invalid)
    assert density.call_count == 0
    for fraction in [0.999999, 0.8, 0.55]:
        density.reset_mock()
        assert pressure(M_MARS_KG, fraction) > 0
        assert density.call_count == 2 * 100


@pytest.mark.parametrize("angle", [0, 30, 45, 60, 90])
def test_all_pressure_branches_against_adaptive_solution(monkeypatch, angle):
    model = MeltScalingModel(Mtotal=2.0, gamma=0.2, vel=1.0,
                             entropy0=1100, impact_angle=angle)
    pressure = model._MeltScalingModel__compute_pressure
    calls = []

    def checked(mass, fraction):
        actual = pressure(mass, fraction)
        calls.append(fraction)
        radius = model._MeltScalingModel__radius(mass)
        depth = radius * (1.0 - fraction)
        if depth == 0:
            assert actual == 0
            return actual

        def rhs(x, state):
            p, m = state
            r = radius - x
            rho = model._MeltScalingModel__compute_density(p)
            return rho * model.GG * m / r**2, -4 * np.pi * rho * r**2

        ref = solve_ivp(rhs, (0, depth), [0, mass], method="DOP853",
                        rtol=1e-10, atol=[1e-4, 1e5], max_step=depth / 100)
        assert ref.success
        assert actual == pytest.approx(ref.y[0, -1] * 1e-9, rel=5e-5, abs=1e-9)
        return actual

    monkeypatch.setattr(model, "_MeltScalingModel__compute_pressure", checked)
    result = model.run_model()
    # Three model geometries and their two bounds, plus the CMB.
    assert len(calls) == 10
    assert result["core radius"] in calls


# Four benchmark impacts. MP and MO equilibrium pressures in GPa are
# independent DOP853 reference values at factors 0.6 and 0.5.
@pytest.mark.parametrize("pid,total,imp,mp,mo,k", [
    (93, .7928969258952804, .3315422110053751, 51.35320531, 39.18194767, 1.0),
    (2012, .1925120598305008, .03118537248990417, 5.54503015, 3.59210537, .40136005460),
    (6421, .2424361651329739, .02553758031076622, 5.11452151, 3.46698923, .33208177214),
    (61, .3518135400765374, .0989414766701035, 28.51864662, 16.66317588, .90089765151),
])
def test_benchmark_event_and_followup(pid, total, imp, mp, mo, k):
    target = 4189 if pid == 93 else 2768
    history = pd.DataFrame(dict(Time=[10., 11.], product_id=target,
                                indexi=target, indexj=[pid, 999],
                                m_ei=[total - imp, total], m_ej=[imp, .001],
                                Mass=[total, total + .001]))
    intermediate = ImpactEventProcessor(history).update_global_melting_process()
    events = update_partial_melting_process(intermediate.copy())
    assert list(events.events) == ["partial", "global"]
    np.testing.assert_allclose(events.P_equil, [mp, mo], rtol=2e-5)
    np.testing.assert_allclose(events.k_mantle, k, rtol=1e-9)
    np.testing.assert_allclose(events.T_equil, events.P_equil.map(P_to_T))
    alternative = update_partial_melting_process(intermediate.copy(), P_ratio=0.7)
    assert alternative.P_equil[0] == pytest.approx(events.P_equil[0] * 7 / 6)
    assert alternative.P_equil[1] == events.P_equil[1]
    assert alternative.k_mantle.equals(events.k_mantle)
