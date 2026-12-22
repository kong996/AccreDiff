"""Isolated Mo(IV) development calculations. No approved planetary phase model."""

from dataclasses import dataclass
from itertools import combinations
from math import fsum, isfinite, log, log1p, log10
from sys import float_info

from .core import Pair, check, positive

# Jennings et al. (2021), Table 3, upper triangle at 1873 K.
_SPECIES = ("C", "Mo", "Ni", "O", "S", "Si")
_EPS = (
    (12.83, -7.03, 2.31, -20.41, 6.09, 9.77),
    (3.94, 0.0, 1.26, 2.27, 22.0),
    (0.119, 1.37, 2.17, 7.5),
    (-10.51, -17.17, -7.15),
    (-5.66, 8.96),
    (8.6,),
)


def log_k(model, p, t, *, nbo_t=None):
    """Regression target only, never log KD. P in GPa, T in K."""
    positive(p, t)
    if not t:
        raise ValueError("temperature")
    if model == "Jennings":
        return 1.47 - (1448 + 67.1 * p) / t
    if model == "Huang":
        if nbo_t is None:
            raise ValueError("missing Huang NBO/T")
        positive(nbo_t)
        return 4.1 - (5564 + 215 * p) / t - 0.60 * (nbo_t - 2.7)
    raise ValueError("unknown Mo model")


def jennings_log_kd(k, log_fe, log_mo):
    if not all(map(isfinite, (k, log_fe, log_mo))):
        raise ValueError("nonfinite activity")
    return k + 2 * log_fe - log_mo


def activities(t, x):
    return _ma_pair_sum(t, x, _SPECIES, _EPS, 1.0)


def _ma_pair_sum(t, x, species, eps_table, gamma0):
    """Return log10 gamma Fe and the solute at index 1. Ma pair sums with Fe as solvent.

    Require explicit mole fractions, including zeros. C and S are available
    for isolated interaction checks, not for the sulfur-free history.
    """
    if set(x) != {"Fe", *species}:
        raise ValueError("incomplete Jennings metal")
    positive(t, *x.values())
    check(1, fsum(x.values()))
    if not t or not x["Fe"] or max(x[k] for k in species) >= 1:
        raise ValueError("invalid metal")
    values = [x[k] for k in species]
    fe = fsum(eps_table[i][0] * (a + log1p(-a)) for i, a in enumerate(values))
    for i, j in combinations(range(len(values)), 2):
        a, b = values[i], values[j]
        u, v = 1 / (1 - a), 1 / (1 - b)
        fe += (
            eps_table[i][j - i]
            * a
            * b
            * (1 - u - v - 0.5 * a * b * (3 * u + 3 * v + a * u * u + b * v * v - 3))
        )
    # Scale ln(gamma0) with the interaction terms. Use log1p without dividing by a dilute solute fraction.
    m = x[species[1]]
    u = 1 / (1 - m)
    solute = fe + log(gamma0) - eps_table[1][0] * log1p(-m)
    for i, b in enumerate(values):
        if i == 1:
            continue
        eps = eps_table[min(1, i)][abs(i - 1)]
        solute += eps * (
            b * (u - 1)
            - log1p(-b)
            + b * b * m * (u + 1 / (1 - b) + 0.5 * m * u * u - 1)
        )
    scale = 1873 / t / log(10)
    if not all(map(isfinite, (scale, fe * scale, solute * scale))):
        raise ArithmeticError("activity overflow")
    return fe * scale, solute * scale


def filters(x, feo_wt, na2o_wt):
    """Jennings necessary compositional filters, not a joint-domain certificate."""
    positive(feo_wt)
    if na2o_wt is not None:
        positive(na2o_wt)
    flags = []
    if x["C"] or x["S"]:
        flags.append("active_C_or_S")
    if x["Fe"] <= 0.75:
        flags.append("XFe")
    if x["Mo"] >= 0.1:
        flags.append("XMo")
    if feo_wt <= 0.5:
        flags.append("FeO")
    if na2o_wt is None:
        flags.append("missing_Na2O")
    elif na2o_wt >= 2:
        flags.append("Na2O")
    return tuple(flags)


@dataclass(frozen=True)
class Equilibrium:
    phases: Pair
    log_kd: float | None
    log_d: float | None
    evaluations: int
    residual_dex: float
    residual_fraction: float


def _split(q, z):
    if not isfinite(z):
        raise ArithmeticError("invalid log ratio")
    r = 10 ** (-abs(z))
    small = q * (r / (1 + r)) if abs(z) < 300 else 10 ** (log10(q) - abs(z))
    if small < float_info.min:
        raise ArithmeticError("Trace minor phase requires extended precision")
    return Pair(q - small, small) if z >= 0 else Pair(small, q - small)


def jennings_case(
    q, p, t, metal, *, silicate_mol, feo_mol, feo_wt, na2o_wt, development=False
):
    """Self-consistent S4 algebra benchmark only. All pools in the SAME mol basis.

    metal and silicate_mol exclude Mo. Oxide filters are supplied independently
    for a test composition. Never substitutes for a joint-domain decision.
    """
    if development is not True:
        raise PermissionError("unapproved Mo model")
    if set(metal) != {"Fe", "Ni", "Si", "O", "C", "S"}:
        raise ValueError("metal basis")
    positive(q, p, t, feo_mol, silicate_mol, *metal.values())
    if not q:
        return Equilibrium(Pair(0, 0), None, None, 0, 0.0, 0.0)
    if not metal["Fe"] or not 0 < feo_mol <= silicate_mol:
        raise ValueError("undefined Fe exchange")
    K = log_k("Jennings", p, t)
    mass = fsum(metal.values())

    def evaluate(parts):
        M = mass + parts.core
        S = silicate_mol + parts.mantle
        x = {k: v / M for k, v in metal.items()}
        x["Mo"] = parts.core / M
        flags = filters(x, feo_wt, na2o_wt)
        if flags:
            raise ValueError(",".join(flags))
        L = jennings_log_kd(K, *activities(t, x))
        d = L + 2 * (log10(x["Fe"]) - log10(feo_mol) + log10(S))
        return d + log10(M) - log10(S), L, d

    z, _, _ = evaluate(Pair(0, 0))

    return _iterate(q, z, evaluate)


def _iterate(q, z, evaluate):
    def residual(z):
        pair = _split(q, z)
        F, L, d = evaluate(pair)
        trial = _split(q, F)
        return (
            pair,
            L,
            d,
            F - z,
            max(abs(pair.core - trial.core), abs(pair.mantle - trial.mantle)) / q,
        )

    current = residual(z)
    count = 1
    while True:
        pair, L, d, r, delta = current
        if abs(r) <= 1e-10 and delta <= 1e-12:
            check(q, pair.total)
            return Equilibrium(pair, L, d, count, abs(r), delta)
        for alpha in (1, 0.5, 0.25, 0.125, 0.0625):
            if count >= 64:
                raise ArithmeticError("Trace evaluation budget")
            candidate = z + alpha * r
            count += 1
            try:
                trial = residual(candidate)
            except ValueError:
                continue
            if abs(trial[3]) < abs(r):
                z, current = candidate, trial
                break
        else:
            raise ArithmeticError("Trace stalled or outside filters")


def collision_case(target, impactor, *, u, v, available_o, development=False, **local):
    """Four-reservoir Mo benchmark. Input pairs and available passive oxygen in mol.

    The caller supplies participating, equilibrated major phase amounts in mol.
    This fixture does not convert native normalized states into physical mol.
    """
    if development is not True:
        raise PermissionError("development only")
    positive(u, v, 1 - u, 1 - v, available_o)
    in_sil = v * target.mantle + impactor.mantle
    q = u * impactor.core + in_sil
    eq = jennings_case(q, development=True, **local)
    out = Pair(
        target.core + (1 - u) * impactor.core + eq.phases.core,
        (1 - v) * target.mantle + eq.phases.mantle,
    )
    check(target.total + impactor.total, out.total)
    exchange = 2 * (eq.phases.mantle - in_sil)
    remaining = available_o - exchange
    if remaining < 0:
        raise ValueError("insufficient passive oxygen")
    check(
        available_o + 2 * (target.mantle + impactor.mantle), remaining + 2 * out.mantle
    )
    return out, remaining, eq
