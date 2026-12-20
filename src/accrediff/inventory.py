"""Whole-body inventories in mol per 100 g, scaled by mass in Earth units."""
from math import isclose, isfinite
from .chemistry import MolarMassCalculator

MANTLE = ("MgO", "Al2O3", "CaO", "FeO", "NiO", "SiO2", "S_sil")
CORE = ("Fe", "Ni", "Si", "O", "S_met")
PHASES = MANTLE + CORE
_MASS = {k: MolarMassCalculator().molar_mass(k.split("_")[0]) for k in PHASES}


def phase_mass(q, names):
    """Grams on the same inventory scale as q. Excludes untracked mass."""
    return sum(q[k] * _MASS[k] for k in names)


def elemental(q):
    return dict(Fe=q["FeO"] + q["Fe"], Ni=q["NiO"] + q["Ni"],
                Si=q["SiO2"] + q["Si"], S=q["S_met"] + q["S_sil"],
                Mg=q["MgO"], Al=2*q["Al2O3"], Ca=q["CaO"],
                O=q["O"] + q["FeO"] + q["NiO"] + 2*q["SiO2"]
                + q["MgO"] + 3*q["Al2O3"] + q["CaO"])


def check_budget(before, after, *, rtol=1e-8, atol=None):
    """Per-element (signed error, absolute relative error or None at zero)."""
    if before.keys() != after.keys():
        raise ValueError("Inventory keys differ")
    errors = {}
    for k, x in before.items():
        y = after[k]
        if not all(isfinite(v) and v >= 0 for v in (x, y)):
            raise ValueError(f"Invalid {k} inventory")
        limit = (atol or {}).get(k, 0.)
        if not isfinite(limit) or not isfinite(rtol) or min(limit, rtol) < 0:
            raise ValueError("Invalid tolerance")
        if abs(y-x) > max(limit, rtol*x):
            raise ValueError(f"{k} conservation failed: {x} -> {y}")
        errors[k] = (y-x, abs(y-x)/x if x else None)
    return errors


def amounts(body):
    mass = float(body["m_e"])
    q = {k: float(body[k]) for k in PHASES}
    missing = float(body["untracked_mass_fraction"])
    if not isfinite(mass) or mass <= 0 or not 0 <= missing <= 1:
        raise ValueError("Invalid body mass or coverage")
    if not all(isfinite(v) and v >= 0 for v in q.values()):
        raise ValueError("Invalid phase inventory")
    if "S" in body:
        check_budget({"S": float(body["S"])}, {"S": elemental(q)["S"]}, rtol=1e-10)
    coverage = phase_mass(q, PHASES)/100
    if not isclose(coverage+missing, 1., abs_tol=1e-7) or not isclose(
            coverage, float(body.get("tracked_mass_fraction", coverage)), abs_tol=1e-7):
        raise ValueError("Invalid whole-body coverage")
    return {k: mass*v for k, v in q.items()}


def split(target, impactor, *, target_mantle, impactor_core):
    """Target core stays locked. All impactor mantle participates."""
    if not (0 <= target_mantle <= 1 and 0 <= impactor_core <= 1):
        raise ValueError("Invalid participation fraction")
    t, i = amounts(target), amounts(impactor)
    eq = {k: t[k]*target_mantle + i[k] for k in MANTLE}
    eq.update({k: i[k]*impactor_core for k in CORE})
    locked = {k: t[k]*(1-target_mantle) for k in MANTLE}
    locked.update({k: t[k]+i[k]*(1-impactor_core) for k in CORE})
    before = {k: t[k]+i[k] for k in PHASES}
    check_budget(before, {k: eq[k]+locked[k] for k in PHASES}, rtol=1e-12)
    return eq, locked, before
