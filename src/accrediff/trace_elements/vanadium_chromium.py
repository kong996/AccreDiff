"""Fischer (2017) V(III) and Cr(II), pressure-screened development cases."""

from dataclasses import dataclass
from math import fsum, isfinite, log1p, log10

from ..chemistry import KDCalculator
from .core import Pair, check, positive
from .molybdenum import _split

VALENCE = {"V": 3, "Cr": 2}
# Target masses in S3 epsilon conversion, not the project's inventory weights.
_S3 = {"V": (50.9415, -0.077, 0.039), "Cr": (51.9961, -0.037, 0.0)}
_LIMIT = {"V": 100, "Cr": 74}
_KD = KDCalculator()


def pressure(element, p):
    upper = _LIMIT[element]
    positive(p)
    if p < 0.5:
        return "below"
    if p <= 3:
        return "M01"
    if p < 5:
        return "gap"
    if p <= upper:
        return "M02"
    return "above"


def log_d(element, log_kd, iw_x):
    """Ideal mole-fraction proxy only. Effective valence is branch-independent."""
    if not all(map(isfinite, (log_kd, iw_x))):
        raise ValueError("undefined exchange")
    return log_kd - VALENCE[element] * iw_x / 4


def interaction(element, t, xi, xo, xsi):
    """Return separate log10 contributions of metal O and Si (Supplement S3)."""
    positive(t, xi, xo, xsi)
    if not t or xi + xo + xsi >= 1:
        raise ValueError("invalid metal basis")
    mass, eo, esi = _S3[element]

    def term(z, e):
        eps = e * mass / 0.242 * 1873 / t - mass / 55.85 + 1
        u = 1 / (1 - xi)
        return (
            eps
            / 2.303
            * (
                z
                + log1p(-z)
                - z * u
                - z * z * xi * (u + 1 / (1 - z) + xi * u * u / 2 - 1)
            )
        )

    # Cr eSi=0 retains 1-M/55.85. Do not discard the whole term.
    return term(xo, eo), term(xsi, esi)


def calculation_branch(element, p, extend_low):
    support = pressure(element, p)
    return "M01" if extend_low is True and 0 < p < 5 else support


def base_log_kd(element, p, t, *, extend_low=False):
    if calculation_branch(element, p, extend_low) not in ("M01", "M02"):
        raise ValueError(f"{element} outside pressure domain")
    if not isfinite(t) or t <= 0:
        raise ValueError("temperature")
    a, b, c = _KD.params[element][int(p >= 5)]
    value = a + (b + c * p) / t
    if not isfinite(value):
        raise ArithmeticError("invalid base coefficient")
    return value


@dataclass(frozen=True)
class Local:
    """All quantities except pressure (GPa) and temperature (K) share one mol scale."""

    p: float
    t: float
    metal: float
    silicate: float
    fe: float
    feo: float
    oxygen: float
    silicon: float

    def __post_init__(self):
        positive(*vars(self).values())
        if not self.fe or not self.feo or not self.t:
            raise ValueError("missing Fe exchange")
        if (
            self.fe + self.oxygen + self.silicon > self.metal
            or self.feo > self.silicate
        ):
            raise ValueError("inconsistent phase amounts")

    def iw(self, m, s):
        return 2 * (log10(self.feo) - log10(s) - log10(self.fe) + log10(m))


@dataclass(frozen=True)
class Result:
    phases: dict[str, Pair]
    log_kd: dict[str, float]
    iw_x: float
    evaluations: int
    residual_dex: float
    residual_fraction: float


def solve(
    local, amounts, *, development=False, corrected=True, fixed=False, extend_low=False
):
    """S4 simultaneous log-odds update. Low-pressure extension requires explicit selection."""
    if development is not True:
        raise PermissionError("V/Cr parameters not approved")
    if set(amounts) != set(VALENCE):
        raise ValueError("missing V or Cr inventory")
    positive(*amounts.values())
    active = [k for k in VALENCE if amounts[k] > 0]
    zero = {k: Pair(0, 0) for k in VALENCE}
    if not active:
        return Result(zero, {}, local.iw(local.metal, local.silicate), 0, 0, 0)
    base = {k: base_log_kd(k, local.p, local.t, extend_low=extend_low) for k in active}

    def evaluate(parts):
        m, s = local.metal, local.silicate
        if not fixed:
            m += fsum(x.core for x in parts.values())
            s += fsum(x.mantle for x in parts.values())
        iw = local.iw(m, s)
        kd = base.copy()
        if corrected and local.p >= 5:
            for k in active:
                kd[k] += sum(
                    interaction(
                        k,
                        local.t,
                        parts[k].core / m,
                        local.oxygen / m,
                        local.silicon / m,
                    )
                )
        odds = {k: log_d(k, kd[k], iw) + log10(m) - log10(s) for k in active}
        return odds, kd, iw

    def residual(z):
        parts = zero | {k: _split(amounts[k], z[k]) for k in active}
        F, kd, iw = evaluate(parts)
        r = {k: F[k] - z[k] for k in active}
        delta = 0.0
        for k in active:
            part = parts[k]
            check(amounts[k], part.total)
            update = _split(amounts[k], F[k])
            delta = max(
                delta,
                abs(part.core - update.core) / amounts[k],
                abs(part.mantle - update.mantle) / amounts[k],
            )
        return parts, kd, iw, r, max(map(abs, r.values())), delta

    z = evaluate(zero)[0]
    current = residual(z)
    count = 1
    while True:
        parts, kd, iw, r, norm, delta = current
        if norm <= 1e-10 and delta <= 1e-12:
            return Result(parts, kd, iw, count, norm, delta)
        for alpha in (1, 0.5, 0.25, 0.125, 0.0625):
            if count >= 64:
                raise ArithmeticError("V/Cr evaluation budget")
            candidate = {k: z[k] + alpha * r[k] for k in active}
            count += 1
            trial = residual(candidate)
            if trial[4] < norm or (trial[4] <= 1e-10 and trial[5] <= 1e-12):
                z, current = candidate, trial
                break
        else:
            raise ArithmeticError("V/Cr stalled")


def merge(
    local,
    target,
    impactor,
    *,
    u,
    v,
    free_o,
    development=False,
    corrected=True,
    extend_low=False,
):
    """Recombine four reservoirs, with n/2 passive oxygen per mantle cation."""
    positive(u, v, 1 - u, 1 - v, free_o)
    mantle = {k: v * target[k].mantle + impactor[k].mantle for k in VALENCE}
    q = {k: mantle[k] + u * impactor[k].core for k in VALENCE}
    eq = solve(
        local, q, development=development, corrected=corrected, extend_low=extend_low
    )
    out = {}
    for k, part in eq.phases.items():
        a, b = target[k], impactor[k]
        out[k] = Pair(
            a.core + (1 - u) * b.core + part.core, (1 - v) * a.mantle + part.mantle
        )
        check(a.total + b.total, out[k].total)

    def bound(parts):
        return fsum(n / 2 * parts[k].mantle for k, n in VALENCE.items())

    net = bound(eq.phases) - fsum(VALENCE[k] / 2 * mantle[k] for k in VALENCE)
    remaining = free_o - net
    if remaining < 0:
        raise ValueError("insufficient passive oxygen")
    check(free_o + bound(target) + bound(impactor), remaining + bound(out))
    return out, remaining, eq


def merge_silicate(target, impactor, *, phase, u, v, free_o, development=False):
    """Oxidize only participating core V(III) and Cr(II) in a certified pool."""
    if development is not True:
        raise PermissionError("V/Cr parameters not approved")
    if phase != "silicate_only" or any(
        set(x) != set(VALENCE) for x in (target, impactor)
    ):
        raise ValueError("missing single-phase certificate or inventory")
    positive(u, v, 1 - u, 1 - v, free_o)
    # Mantle cations arrive already bound. Never obtain the oxygen debit
    # by subtracting two large, almost identical bound inventories.
    net = fsum(n / 2 * (u * impactor[k].core) for k, n in VALENCE.items())
    if net > free_o:
        raise ValueError("insufficient passive oxygen")
    out = {}
    for k in VALENCE:
        a, b = target[k], impactor[k]
        out[k] = Pair(a.core + (1 - u) * b.core, fsum((a.mantle, b.mantle, u * b.core)))
        check(a.total + b.total, out[k].total)
    remaining = free_o - net
    bound_before = fsum(
        n / 2 * (target[k].mantle + impactor[k].mantle) for k, n in VALENCE.items()
    )
    bound_after = fsum(n / 2 * out[k].mantle for k, n in VALENCE.items())
    check(free_o + bound_before, remaining + bound_after)
    return out, remaining, net
