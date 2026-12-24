"""Numerical implementation of ForwardKDOSolver for sulfur-free Fe–Ni–Si–O."""

from decimal import Decimal, localcontext
from fractions import Fraction
from math import fsum, isfinite, isqrt, log10, nextafter, sqrt, ulp

from scipy.optimize import brentq

from .differentiation import KD_Params, KD_Result


class EquilibriumError(ValueError):
    """No verified solution under the specified phase and balance rules."""


def _bound(p):
    """Certified lower bound on Rubie KD_O for O_L=0, 0 < x=FeO/F < 1.

    R=b/a, T=c/a. Si exchange gives x*T <= W and oxygen balance
    implies X_O >= 1/2. Bound each term on 16 closed intervals.
    Use exact binary inputs as rationals. Only W is rounded, upwards.
    """
    F, N, S, k, h, u, m, n = (
        Fraction(float(v))
        for v in (p.Fe_t, p.Ni_t, p.Si_t, p.KD_Ni, p.KD_Si, p.u, p.m, p.n)
    )
    N, S, U = N / F, S / F, (u + m + n) / F
    square = h * S * (1 + N + S + U) / 3
    scale = 1 << 128
    W = Fraction(isqrt(int(square * scale**2)) + 1, scale)

    def ratio(x):
        return N * k / (x + k * (1 - x))

    bounds = []
    for j in range(16):
        left, right = Fraction(j, 16), Fraction(j + 1, 16)
        rmax = max(ratio(left), ratio(right))
        zmin = max(0, S - (1 - left) * W / left) if left else 0
        lmin = U + left + left * ratio(left) / k + zmin
        if not lmin:
            return Fraction(0)
        activity = Fraction("1.148") + Fraction("1.319") * right / lmin
        bounds.append(lmin / (2 * (2 * right * (1 + rmax) + 3 * W) * activity))
    return min(bounds)


def _trial(f, p, *, x_fraction=None):
    """Scheme C. All amounts in units of total Fe; f is metal Fe/F."""
    x, a = (1 - f if x_fraction is None else x_fraction), f
    N, S, loss, k = p.Ni_t, p.Si_t, p.O_L, p.KD_Ni
    den = x + a * k
    b, y = N * (a * k / den), N * (x / den)
    total = sum if isinstance(f, Decimal) else fsum
    sigma = total((x, y, p.u, p.m, p.n))
    delta = total((2 * a, 2 * b, -loss))
    gamma = 3 * S + delta
    if gamma <= 0:
        return None
    X, Q = x * x, p.KD_Si * a * a
    H = delta * X + Q * (sigma + 2 * S)
    disc = (
        (X * delta) ** 2
        + 2 * X * Q * (sigma * (gamma + 3 * S) + 2 * S * gamma)
        + (Q * sigma) ** 2
    )
    w = disc.sqrt() if isinstance(f, Decimal) else sqrt(disc)
    # Solve for the small species directly, including the linear limit.
    if H >= 0:
        c = 2 * Q * S * (sigma + S) / (H + w)
    else:
        c = (w - H) / (2 * (3 * X - Q))
    z = 2 * S * gamma * X / ((gamma + 3 * S) * X + Q * sigma + w)
    d = total((a, b, 2 * c, -loss))
    return x, a, y, b, z, c, d


def _activity(x, activity):
    if activity == "Fischer":
        return x
    if activity != "Rubie":
        raise EquilibriumError("Unknown oxygen activity law")
    return x * (1.148 + 1.319 * x)


def _normalized(p):
    F = p.Fe_t
    return KD_Params(
        F / F,
        p.Ni_t / F,
        p.Si_t / F,
        p.O_L / F,
        p.KD_Ni,
        p.KD_Si,
        p.u / F,
        p.m / F,
        p.n / F,
    )


def _audit(p, values, target, tol, activity):
    """Independent checks on returned, dimensional inventories."""
    x, a, y, b, z, c, d = values
    if not all(isfinite(v) and v > 0 for v in values):
        raise EquilibriumError("Non-positive or non-finite two-phase inventory")
    oxygen = fsum((p.Fe_t, p.Ni_t, 2 * p.Si_t, -p.O_L))
    balances = (
        fsum((x, a, -p.Fe_t)) / p.Fe_t,
        fsum((y, b, -p.Ni_t)) / p.Ni_t,
        fsum((z, c, -p.Si_t)) / p.Si_t,
        fsum((x, y, 2 * z, d, -p.Fe_t, -p.Ni_t, -2 * p.Si_t, p.O_L)) / oxygen,
    )
    if max(map(abs, balances)) > 1e-12:
        raise EquilibriumError("Element conservation failed")
    M = fsum((a, b, c, d))
    L = fsum((x, y, z, p.u, p.m, p.n))
    fe, feo = a / M, x / L
    ni = (b / M) / (y / L) * (feo / fe)
    si = (c / M) / (z / L) * (feo / fe) ** 2
    kd = fe * (d / M) / _activity(feo, activity)
    errors = (abs(ni / p.KD_Ni - 1), abs(si / p.KD_Si - 1), abs(kd / target - 1))
    if not all(isfinite(e) and e <= tol for e in errors):
        raise EquilibriumError(f"Ni/Si/O relative residuals {errors} exceed {tol}")
    return KD_Result(
        *values,
        KD_O_=kd,
        residual=kd - target,
        phase="two_phase",
        iw=2 * log10(feo / fe),
        residuals=errors,
    )


def _refine(p, target, root, remaining, tol, activity):
    """Refine the bracketed root where a binary64 Fe step can exceed tol.

    Small dissolved O is a difference of inventories. Keep the extra digits
    through phase reconstruction; round only the returned amounts.
    """
    with localcontext() as ctx:
        ctx.prec = 60
        q = _normalized(KD_Params(*(Decimal(v) for v in vars(p).values())))
        goal = Decimal(target)
        f = Decimal(root)

        def evaluate(f):
            if not 0 < f < 1:
                raise EquilibriumError("Fe fraction outside physical interval")
            state = _trial(f, q)
            if not state or min(state) <= 0:
                raise EquilibriumError("Invalid phase during refinement")
            x, a, y, b, z, c, d = state
            metal = a + b + c + d
            feo = x / (x + y + z + q.u + q.m + q.n)
            factor = (
                Decimal("1.148") + Decimal("1.319") * feo if activity == "Rubie" else 1
            )
            value = (a / metal) * (d / metal) / (feo * factor)
            return value / goal - 1, state

        # A local secant step, with both residual and phase-fraction checks.
        if remaining < 3:
            raise EquilibriumError("Iteration budget exhausted before verification")
        prev = f - min(f, 1 - f) * Decimal("1e-18")
        r0, last = evaluate(prev)
        scales = (1, 1, q.Ni_t, q.Ni_t, q.Si_t, q.Si_t, 1 + q.Ni_t + 2 * q.Si_t - q.O_L)
        for _ in range(remaining - 1):
            r, state = evaluate(f)
            shift = max(abs(v - v0) / s for v, v0, s in zip(state, last, scales))
            if abs(r) <= Decimal(tol) / 10 and shift <= Decimal("1e-12"):
                return tuple(float(v * Decimal(p.Fe_t)) for v in state)
            if r == r0:
                break
            f, prev, r0, last = f - r * (f - prev) / (r - r0), f, r, state
        raise EquilibriumError("Refinement did not converge")


def solve_strict(
    p: KD_Params,
    target: float,
    *,
    conserved_zero=False,
    tol=1e-12,
    max_iter=64,
    activity="Rubie",
) -> KD_Result:
    """Solve using the selected FeO activity and verify all three exchange laws.

    conserved_zero attests an exactly zero budget from upstream accounting.
    A small, measured or reconstructed residual never grants this authority.
    """
    p = KD_Params(
        *(
            float(v)
            for v in (p.Fe_t, p.Ni_t, p.Si_t, p.O_L, p.KD_Ni, p.KD_Si, p.u, p.m, p.n)
        )
    )
    target = float(target)
    if (
        not all(isfinite(v) for v in (*vars(p).values(), target, tol))
        or min(p.Fe_t, p.Ni_t, p.Si_t, p.KD_Ni, p.KD_Si, target, tol) <= 0
        or min(p.u, p.m, p.n) < 0
        or type(max_iter) is not int
        or max_iter < 1
        or p.O_L >= fsum((p.Fe_t, p.Ni_t, 2 * p.Si_t))
    ):
        raise EquilibriumError("Invalid inventory, equilibrium target or tolerance")
    if type(conserved_zero) is not bool or (conserved_zero and p.O_L != 0):
        raise EquilibriumError("Conflicting zero-budget provenance")
    # A rounding-sized signal cannot establish a new metal inventory
    # if the corresponding exact-zero problem excludes two phases.
    # Reject ambiguous inputs, never round a small budget to zero.
    if activity not in ("Rubie", "Fischer"):
        raise EquilibriumError("Unknown oxygen activity law")
    if activity == "Rubie" and abs(p.O_L) <= 8 * ulp(
        fsum((p.Fe_t, p.Ni_t, 2 * p.Si_t))
    ):
        bound = nextafter(float(_bound(p)), 0.0)
        if bound > target:
            if not conserved_zero:
                raise EquilibriumError(
                    "Unresolved oxygen budget: require conserved zero provenance"
                )
            return KD_Result(
                p.Fe_t,
                0.0,
                p.Ni_t,
                0.0,
                p.Si_t,
                0.0,
                0.0,
                KD_O_=None,
                residual=None,
                phase="silicate_only",
                lower_bound=bound,
            )
    q = _normalized(p)

    def residual(f):
        state = _trial(f, q)
        if state is None or state[-1] <= 0:
            # Search sign only on the oxygen-deficient side. Never accept
            # or calculate a partition coefficient for such a state.
            return -1.0
        x, a, y, b, z, c, d = state
        M = fsum((a, b, c, d))
        L = fsum((x, y, z, q.u, q.m, q.n))
        return (a / M) * (d / M) / _activity(x / L, activity) / target - 1

    try:
        root, result = brentq(
            residual,
            ulp(1.0),
            nextafter(1.0, 0.0),
            xtol=5e-324,
            rtol=4 * ulp(1.0),
            maxiter=max_iter,
            full_output=True,
            disp=False,
        )
        if not result.converged:
            raise EquilibriumError("Oxygen iteration limit")
        tol = min(tol, 1e-12)
        values = _refine(
            p, target, root, max_iter - result.function_calls, tol, activity
        )
        return _audit(p, values, target, tol, activity)
    except EquilibriumError:
        raise
    except (ValueError, ArithmeticError) as exc:
        raise EquilibriumError(f"No verified oxygen root: {exc}") from exc
