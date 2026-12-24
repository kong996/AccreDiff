"""W(VI) isolated exchange benchmarks and native-composition diagnostics."""

from math import fsum, isfinite, log10

from .core import Pair, check, positive
from .molybdenum import Equilibrium, _iterate, _ma_pair_sum
from .quickstart import CORE, MANTLE, MASS

# Jennings (2021) Table 3 at 1873 K. W replaces Mo for this isolated fit.
# No Mo-W cross coefficient is assumed.
_SPECIES = ("C", "W", "Ni", "O", "S", "Si")
_EPS = (
    (12.83, -7.38, 2.31, -20.41, 6.09, 9.77),
    (0.0, 0.0, 4.16, 6.47, 18.3),
    (0.119, 1.37, 2.17, 7.5),
    (-10.51, -17.17, -7.15),
    (-5.66, 8.96),
    (8.6,),
)


def activities(t, x):
    return _ma_pair_sum(t, x, _SPECIES, _EPS, 3.0)


def log_k(model, p, t, *, nbo_t=None):
    positive(p, t)
    if not t:
        raise ValueError("temperature")
    if model == "Jennings":
        return 0.61 - 4091 / t
    if model == "Huang":
        if nbo_t is None:
            raise ValueError("missing Huang NBO/T")
        positive(nbo_t)
        return 1.8 - (6942 + 84 * p) / t - 0.69 * (nbo_t - 2.7)
    raise ValueError("unknown W model")


def log_d(log_kd, iw_x):
    if not all(map(isfinite, (log_kd, iw_x))):
        raise ValueError("invalid W exchange")
    return log_kd - 1.5 * iw_x


def filters(x, wt):
    issues = []
    if x["Fe"] <= 0.75:
        issues.append("XFe")
    if x["W"] >= 0.1:
        issues.append("XW")
    if x["S"] or x["C"]:
        issues.append("active_C_or_S")
    for k, limit in {
        "FeO": 0.5,
        "MgO": 12,
        "Al2O3": 20,
        "CaO": 10,
        "SiO2": 55,
        "Na2O": 2,
    }.items():
        v = wt.get(k)
        if v is None:
            issues.append("missing_" + k)
        else:
            positive(v, 100 - v)
            violation = v <= limit if k in ("FeO", "MgO") else v >= limit
            if violation:
                issues.append(k)
    return tuple(issues)


def jennings_case(
    q, p, t, metal, *, silicate_mol, feo_mol, oxide_wt, development=False
):
    """Synthetic common-mol S4 case. Oxide screens are independent inputs."""
    if development is not True:
        raise PermissionError("unapproved W")
    if set(metal) != {"Fe", "Ni", "O", "Si", "C", "S"}:
        raise ValueError("metal basis")
    positive(q, p, t, silicate_mol, feo_mol, *metal.values())
    if not q:
        return Equilibrium(Pair(0, 0), None, None, 0, 0.0, 0.0)
    if not metal["Fe"] or not 0 < feo_mol <= silicate_mol:
        raise ValueError("undefined Fe exchange")
    base = log_k("Jennings", p, t)

    def evaluate(parts):
        M = fsum(metal.values()) + parts.core
        S = silicate_mol + parts.mantle
        x = {k: v / M for k, v in metal.items()}
        x["W"] = parts.core / M
        flags = filters(x, oxide_wt)
        if flags:
            raise ValueError(",".join(flags))
        fe, w = activities(t, x)
        L = base + 3 * fe - w
        d = log_d(L, 2 * (log10(feo_mol) - log10(S) - log10(x["Fe"])))
        return d + log10(M) - log10(S), L, d

    return _iterate(q, evaluate(Pair(0, 0))[0], evaluate)


def collision_case(target, impactor, *, u, v, available_o, **case):
    positive(u, v, 1 - u, 1 - v, available_o)
    before = v * target.mantle + impactor.mantle
    eq = jennings_case(before + u * impactor.core, **case)
    result = Pair(
        target.core + (1 - u) * impactor.core + eq.phases.core,
        (1 - v) * target.mantle + eq.phases.mantle,
    )
    remaining = available_o - 3 * (eq.phases.mantle - before)
    positive(remaining)
    check(target.total + impactor.total, result.total)
    check(
        available_o + 3 * (target.mantle + impactor.mantle),
        remaining + 3 * result.mantle,
    )
    return result, remaining, eq


def audit(row):
    """Native dilute correction only. Missing Na and domain prevent W phases."""
    M = fsum(row["local_" + k] for k in CORE)
    S = fsum(row["local_" + k] for k in MANTLE) + row["local_Al2O3"]
    positive(*(row["local_" + k] for k in CORE + MANTLE))
    single = row.get("phase") == "silicate_only"
    if S <= 0 or (M == 0) != single:
        raise ValueError("missing or inconsistent phase")
    grams = {k: row["local_" + k] * MASS[k] for k in MANTLE}
    wt = {k: 100 * v / fsum(grams.values()) for k, v in grams.items()}
    if single:
        return {
            "native_ratio": 0.0,
            **{k + "_wt_native": v for k, v in wt.items()},
            "W_status": "blocked",
            "Jennings_flags": "silicate_only|missing_Na2O|joint_domain_unknown",
            "Huang_flags": "silicate_only|missing_NBO_T|missing_Huang_activity|joint_domain_unknown",
            "X_Fe": None,
            "X_Si": None,
            "X_O": None,
            "IW_X": None,
        }
    x = {k: row["local_" + k] / M for k in CORE}
    x.update(W=0.0, C=0.0, S=0.0)
    flags = filters(x, wt)
    result = {
        "native_ratio": M / S,
        **{k + "_wt_native": v for k, v in wt.items()},
        "W_status": "blocked",
        "Jennings_flags": "|".join((*flags, "joint_domain_unknown")),
        "Huang_flags": "missing_NBO_T|missing_Huang_activity|joint_domain_unknown",
        "X_Fe": x["Fe"],
        "X_Si": x["Si"],
        "X_O": x["O"],
    }
    if x["Fe"] and row["local_FeO"]:
        result["IW_X"] = 2 * log10(row["local_FeO"] / S / x["Fe"])
    if x["Fe"] > 0.75:
        fe, w = activities(row["T_K"], x)
        result.update(log_gamma_Fe=fe, log_gamma_W=w, W_delta_logKD=3 * fe - w)
    return result
