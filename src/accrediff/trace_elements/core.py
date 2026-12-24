"""Absolute inventories (mol, kg). Native chemistry only supplies local ratios."""

from dataclasses import dataclass, fields
from math import fsum, isfinite, log10
from sys import float_info

from ..constant import Elements

NI, CO, O = (Elements[k] / 1000 for k in ("Ni", "Co", "O"))


def positive(*values):
    if any(not isfinite(x) or x < 0 for x in values):
        raise ValueError("negative or nonfinite inventory")


def check(expected, actual, tol=1e-12):
    positive(expected, actual)
    if abs(expected - actual) > tol * expected:
        raise ValueError(f"inventory mismatch {expected} vs {actual}")


@dataclass(frozen=True)
class Pair:
    core: float
    mantle: float

    def __post_init__(self):
        positive(self.core, self.mantle, self.total)

    @property
    def total(self):
        return self.core + self.mantle


@dataclass(frozen=True)
class Budget:
    """kg except ni, co and oxygen (mol). Locked mass includes inactive tracers."""

    kg: float
    major: float
    ni: float
    co: float
    oxygen: float
    locked: float
    sulfur: float
    free: float

    def __post_init__(self):
        positive(*vars(self).values())
        if not self.kg or self.ni * NI > self.major:
            raise ValueError("invalid major basis")
        check(
            self.kg,
            fsum(
                [
                    self.major,
                    self.co * CO,
                    self.oxygen * O,
                    self.locked,
                    self.sulfur,
                    self.free,
                ]
            ),
        )

    @classmethod
    def combine(cls, items):
        items = list(items)
        return cls(*(fsum(getattr(x, k.name) for x in items) for k in fields(cls)))


@dataclass(frozen=True)
class State:
    budget: Budget
    ni: Pair
    co: Pair | None
    blocked: tuple = ()

    def __post_init__(self):
        check(self.budget.ni, self.ni.total, 1e-10)
        if self.co is not None:
            check(self.budget.co, self.co.total, 1e-10)
            positive(self.free_o)
        elif not self.blocked:
            raise ValueError("unknown Co requires a cause")

    @property
    def free_o(self):
        return self.budget.oxygen - self.co.mantle if self.co is not None else None


def fractions(kind, k=None):
    if kind == "small":
        return 0.0, 0.7
    if k is None or not 0 <= k <= 1:
        raise ValueError("invalid melt fraction")
    if kind == "partial":
        return k, 0.3
    if kind == "global":
        return 0.05 * k, 0.7
    raise ValueError("unsupported collision")


def domain(element, p):
    return 0 <= p <= {"Ni": 4, "Co": 3.5}[element] or 5 <= p <= 100


def pressure_allowed(element, p, extend_low):
    return domain(element, p) or (
        extend_low is True and element == "Co" and 3.5 < p < 5
    )


def co_split(
    q, p, t, fe, feo, *, development=False, coefficients=None, extend_low=False
):
    """Fischer 2017 M01/M02 v1.0.0, binary Fe exchange in a two-phase pool."""
    if development is not True:
        raise PermissionError("Co model not approved")
    positive(q, p, t, fe, feo)
    if not pressure_allowed("Co", p, extend_low):
        raise ValueError("Co pressure")
    if not t or not fe or not feo:
        raise ValueError("undefined Fe exchange")
    if coefficients is None:
        coefficients = ((0.36, 1800, -92), (0.36, 1500, -33))
    a, b, c = coefficients[int(p >= 5)]
    L = a + (b + c * p) / t
    z = L + log10(fe) - log10(feo)
    if not isfinite(z):
        raise ValueError("invalid log ratio")
    r = 10 ** (-abs(z))
    small = (
        q * (r / (1 + r)) if abs(z) < 300 else (10 ** (log10(q) - abs(z)) if q else 0.0)
    )
    if q and small < float_info.min:
        raise ArithmeticError(
            f"Co minor phase requires extended precision, log mol={log10(q) - abs(z)}"
        )
    return (Pair(q - small, small) if z >= 0 else Pair(small, q - small)), L


def pool(parents, name, total, u, v):
    if not parents:
        return total, Pair(0, 0), 0.0
    a, b = (getattr(x, name) for x in parents)
    mantle = a.mantle * v + b.mantle
    return (
        mantle + u * b.core,
        Pair(a.core + (1 - u) * b.core, (1 - v) * a.mantle),
        mantle,
    )


def _check_single(local, p, t):
    """Bind the zero-budget certificate to the local oxides and exchange law."""
    from ..chemistry import KDCalculator
    from ..differentiation import ForwardKDOSolver, KD_Params

    proof = local["_equilibrium"]
    if not isinstance(proof, dict) or proof.get("conserved_zero") is not True:
        raise ValueError("invalid single-phase proof")
    params = proof.get("params")
    if not isinstance(params, KD_Params) or (proof.get("P"), proof.get("T")) != (p, t):
        raise ValueError("invalid single-phase conditions")
    kd = KDCalculator()
    target = kd.get_KD("O", p, t)
    if (
        params.KD_Si != kd.get_KD("Si", p, t)
        or params.O_L != 0
        or any(local[k] for k in ("Fe", "Ni", "Si", "O"))
        or (params.Fe_t, params.Ni_t, params.Si_t, params.u, params.m, params.n)
        != (
            local["FeO"],
            local["NiO"],
            local["SiO2"],
            local["MgO"],
            2 * local["Al2O3"],
            local["CaO"],
        )
    ):
        raise ValueError("invalid single-phase inventory")
    verified = ForwardKDOSolver(params).solve_x_for_KD_O(target, conserved_zero=True)
    if (
        verified.phase != "silicate_only"
        or proof.get("result") != verified
        or proof.get("lower_bound") != verified.lower_bound
        or proof.get("target_kd") != target
        or proof.get("phase") != verified.phase
    ):
        raise ValueError("invalid single-phase proof")


def evolve(
    key,
    budget,
    local,
    p,
    t,
    cmf,
    non_ni_core_fraction,
    *,
    parents=(),
    u=1.0,
    v=1.0,
    phase="both",
    co_coefficients=None,
    extend_low=False,
    development=False,
):
    """Return immutable state and diagnostics. Ni remains a native replay on domain gaps."""
    if development is not True:
        raise PermissionError("development only")
    positive(
        p,
        t,
        cmf,
        1 - cmf,
        u,
        v,
        1 - u,
        1 - v,
        non_ni_core_fraction,
        1 - non_ni_core_fraction,
    )
    if not t or cmf == 1:
        raise ValueError("invalid temperature or mantle")
    if phase not in ("both", "metal", "silicate"):
        raise ValueError("invalid phase")
    if parents:
        if len(parents) != 2 or parents[0] is parents[1]:
            raise ValueError("invalid parents")
        expected = Budget.combine(x.budget for x in parents)
        for f in fields(budget):
            check(getattr(expected, f.name), getattr(budget, f.name))
    info = {"P_GPa": p, "T_K": t, "CMF": cmf, "mass_kg": budget.kg, "u": u, "v": v}
    errors = list(dict.fromkeys(e for x in parents for e in x.blocked))

    def block(el, why):
        errors.append((el, key, why))

    single = "_equilibrium" in local
    if single:
        _check_single(local, p, t)

    def assign(el):
        total = getattr(budget, el.lower())
        if el == "Co" and any(x.co is None for x in parents):
            return None
        q, locked, bound = pool(parents, el.lower(), total, u, v)
        info.update(
            {
                el + "_Q": q,
                el + "_locked_core": locked.core,
                el + "_locked_mantle": locked.mantle,
            }
        )
        if not q:
            result = locked
        else:
            if phase == "both" and not pressure_allowed(el, p, extend_low):
                block(el, "pressure")
                if el == "Co":
                    return None
            if phase == "both" and single:
                part = Pair(0, q)
                if el == "Co":
                    info.update(net_O_mol=q - bound, branch="silicate_only", logKD=None)
            elif phase != "both":
                if parents and (bound if phase == "metal" else q - bound):
                    raise ValueError("inventory in absent phase")
                part = Pair(q, 0) if phase == "metal" else Pair(0, q)
                if el == "Co":
                    info["net_O_mol"] = part.mantle - bound
            elif el == "Ni":
                a, b = local["Ni"], local["NiO"]
                positive(a, b)
                positive(a + b)
                if not a + b:
                    raise ValueError("missing native Ni")
                part = Pair(q * (a / (a + b)), q * (b / (a + b)))
                if (a and not part.core) or (b and not part.mantle):
                    raise ArithmeticError("Ni underflow")
            else:
                if not {"Fe", "FeO"} <= local.keys():
                    block(el, "missing Fe exchange")
                    return None
                try:
                    part, L = co_split(
                        q,
                        p,
                        t,
                        local["Fe"],
                        local["FeO"],
                        development=development,
                        coefficients=co_coefficients,
                        extend_low=extend_low,
                    )
                except (ValueError, ArithmeticError) as exc:
                    block(el, str(exc))
                    return None
                info.update(
                    logKD=L,
                    branch="M01" if p < 5 else "M02",
                    net_O_mol=part.mantle - bound,
                )
            check(q, part.total)
            info[el + "_p"] = part.core / q
            mantle_p = part.mantle / q
            if (part.mantle and not mantle_p) or (part.core and not info[el + "_p"]):
                raise ArithmeticError("transfer fraction underflow")
            info[el + "_p_mantle"] = mantle_p
            result = Pair(part.core + locked.core, part.mantle + locked.mantle)
        check(total, result.total)
        info[el + "_balance_rel"] = abs(result.total - total) / total if total else 0.0
        return result

    ni = assign("Ni")
    co = assign("Co")
    if co is not None:
        old = fsum(x.free_o for x in parents) if parents else budget.oxygen
        new = budget.oxygen - co.mantle
        positive(new)
        check(
            budget.oxygen,
            new + info.get("net_O_mol", 0) + fsum(x.co.mantle for x in parents),
        )
        info.update(O_before=old, O_after=new, oxygen_total=budget.oxygen)
        # Aggregate mapping: preserve the native non-Ni core fraction, map Ni separately.
        core = (budget.major - budget.ni * NI) * non_ni_core_fraction + ni.core * NI
        U = budget.kg * cmf - core - co.core * CO
        V = (
            budget.kg * (1 - cmf)
            - (budget.major - core)
            - co.mantle * CO
            - budget.locked
            - budget.oxygen * O
        )
        positive(U, V)
        lo, hi = max(0.0, budget.sulfur - V), min(budget.sulfur, U)
        if hi < lo:
            raise ValueError("sulfur capacity")
        check(budget.kg, fsum([core, co.core * CO, U, budget.kg * (1 - cmf)]))
        check(budget.kg, fsum([budget.kg - U - V, budget.sulfur, budget.free]))
        info.update(U_kg=U, V_kg=V, S_core_min=lo, S_core_max=hi)
    for el, pair, mu in [("Ni", ni, NI), ("Co", co, CO)]:
        if pair is not None:
            info.update(
                {
                    el + "_core_mol": pair.core,
                    el + "_mantle_mol": pair.mantle,
                    el + "_ppm": pair.mantle * mu * 1e6 / (budget.kg * (1 - cmf)),
                }
            )
    info["blocked"] = tuple(errors)
    info["Ni_status"] = (
        "native_only" if any(e[0] == "Ni" for e in errors) else "development"
    )
    info["Co_status"] = "blocked" if co is None else "development"
    info["Ni_bulk_mol"] = budget.ni
    info["Co_bulk_mol"] = budget.co
    return State(budget, ni, co, tuple(errors)), info
