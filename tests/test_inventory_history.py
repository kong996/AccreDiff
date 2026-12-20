from copy import deepcopy
import pandas as pd
import pytest
import accrediff as ad
from accrediff.equilibration import process_history
from accrediff.inventory import PHASES, phase_mass, check_budget, split


@pytest.fixture
def bodies():
    ec = dict(MgO=1., Al2O3=.033365, CaO=.047377, FeO=0., NiO=.000511,
              SiO2=1.190021, Fe=.898466, Ni=.050613, Si=.053473, O=0., S=.132997)
    weight = sum(ad.MolarMassCalculator().molar_mass(k)*v for k, v in ec.items())
    ec = {k: v*98/weight for k, v in ec.items()}
    df = pd.DataFrame([dict(i=1, P=20., T=2500., EC_ratio=1.)])
    ad.EarlyComUpdater_S(df, {"EC": ec}, list(ec)).batch_update()
    return {i: dict(df.iloc[0], m_e=.01, untracked_mass_fraction=.02) for i in range(1, 5)}


def events():
    return [dict(Time=i, target_id=1, impactor_id=i+1, m_target=i*.01, m_impactor=.01,
                 Mass=(i+1)*.01, events=kind, P_equil=5., T_equil=2500.)
            for i, kind in enumerate(("small", "global", "partial"), 1)]


def fractions(e):
    return {"small": (0., .7), "global": (.025, .7), "partial": (.5, .3)}[e["events"]]


def test_three_real_equilibria(bodies):
    original = deepcopy(bodies)
    rows, alive = process_history(bodies, events(), participation=fractions)
    assert bodies == original and list(alive) == [1]
    assert alive[1]["m_e"] == pytest.approx(.04)
    assert alive[1]["S"] == pytest.approx(original[1]["S"])
    for row in rows:
        assert not row["accepted_approximate"]
        assert row["sulfur_present"]
        assert phase_mass(row["product"], PHASES) == pytest.approx(98.)
        eq = row["equilibrium_output"]
        assert eq["S_met"]/eq["S_sil"]*row["mantle_mass_eq"]/row["core_mass_eq"] == pytest.approx(row["D_S_weight"])
        assert row["errors"].keys() == {"S","Ni","Fe","Si","Mg","Al","Ca","O","untracked"}


@pytest.mark.parametrize("change", [
    {"target_id": 3}, {"impactor_id": 2}, {"Time": .1}, {"Mass": 1.},
    {"P_equil": float("nan")}, {"m_target": 0.},
])
def test_reject_bad_history_without_side_effects(bodies, change):
    original = deepcopy(bodies)
    history = events()
    history[1].update(change)
    with pytest.raises(ValueError):
        process_history(bodies, history, participation=fractions)
    assert original == bodies


def test_split_lock_and_invalid_fraction(bodies):
    eq, locked, before = split(bodies[1], bodies[2], target_mantle=0., impactor_core=0.)
    assert eq["S_met"] == 0
    assert locked["S_met"] == before["S_met"]
    with pytest.raises(ValueError):
        split(bodies[1], bodies[2], target_mantle=1.1, impactor_core=0.)


@pytest.mark.parametrize("x", [0., 1e-6, 1e-9, 1e-20])
def test_small_inventory_not_masked(x):
    with pytest.raises(ValueError, match="Ru"):
        check_budget(dict(Fe=1., Ru=x), dict(Fe=1., Ru=x*1.01 if x else 1e-25))
    assert check_budget({"Ru": x}, {"Ru": x})["Ru"][0] == 0


def test_no_sulfur_and_strict_failure(bodies, monkeypatch):
    from accrediff.equilibration import ForwardKDOSolverSulfur
    for b in bodies.values():
        b.update(S=0., S_met=0., S_sil=0.)
        b["untracked_mass_fraction"] = 1 - phase_mass(b, PHASES)/100
    rows, _ = process_history(bodies, events()[:1], participation=fractions)
    assert not rows[0]["sulfur_present"]
    def reject(self, *args, **kwargs):
        assert not self.allow_nearest
        raise ad.OxygenKDNotReachableError("no strict solution")
    monkeypatch.setattr(ForwardKDOSolverSulfur, "solve_x_for_KD_O", reject)
    with pytest.raises(ad.OxygenKDNotReachableError):
        process_history(bodies, events()[:1], participation=fractions)


@pytest.mark.parametrize("name", ["Earth", "Mars"])
def test_mgo_reference_is_not_a_whole_body_inventory(name):
    c = ad.constants
    mantle, core, bulk = [getattr(c, name + suffix) for suffix in ("_mantle", "_core", "_bulk_mg")]
    mgo = mantle["MgO"]*mantle["mantle"]/(c.Elements["Mg"]+c.Elements["O"])
    assert bulk["S_met"] == pytest.approx(core["S"]*core["core"]/c.Elements["S"]/mgo, rel=1e-12)
    assert c.EARTH_TO_MARS_MASS == 9.31
