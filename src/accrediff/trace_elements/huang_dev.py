"""Development-only dilute partitioning of Mo, W and Ru in local two-phase pools."""

from math import fsum, isfinite, log10

from .core import positive
from .molybdenum import _ma_pair_sum
from .quickstart import CORE, MANTLE

# Huang et al. (2021), Tables S3/S4, X_C = X_S = 0 (57 Mo, 83 W).
# Marginal screens only. No claim of joint calibration or external validation.
_LIMITS = {
    "Mo": {
        "P": (1, 92.609),
        "T": (1773, 4670),
        "X_Fe": (0.543748184425867, 0.998978834637887),
        "X_O": (0, 0.13983512171666668),
        "X_Si": (0, 0.09474279182916666),
        "X_Ni": (0, 0.244964537085644),
        "D_Fe": (2.67077214590242, 56.1914893617021),
        "NBO_T": (0.3690105895009514, 6.115771439722925),
    },
    "W": {
        "P": (1, 71),
        "T": (1773, 4250),
        "X_Fe": (0.543748184425867, 0.9992157656866),
        "X_O": (0, 0.22361316454008287),
        "X_Si": (0, 0.19871457161520992),
        "X_Ni": (0, 0.244964537085644),
        "D_Fe": (2.60148423005566, 67.2920203735144),
        "NBO_T": (0.3302217117988422, 4.500592122593113),
    },
}

# Huang Table 2, 1873 K. Upper triangle in order O, tracer, Si, Ni.
# Ni contributes to the metal denominator. Its interactions are omitted.
_EPS = {
    "Mo": ((-1, -17, -7, 0), (3.955, 29, 0), (12.4, 0), (0,)),
    "W": ((-1, -15, -7, 0), (0, 0, 0), (12.4, 0), (0,)),
}


def partition(row, element, *, development=False, model="full"):
    """Return molar D and participating mantle fraction p. P in GPa, T in K.

    Local major species must share a molar basis. Use only for sulfur-free,
    carbon-inactive Quickstart states. The caller handles bypass inventories,
    single phases, Ni-dominated pools and the oxygen ledger.
    """
    if development is not True:
        raise PermissionError("development validation only")
    if element not in ("Mo", "W", "Ru") or model not in ("full", "S3", "pyrolite"):
        raise ValueError("unknown element or model")
    if row["phase"] != "two_phase":
        raise ValueError("requires two phases")
    pressure, t = row["P_GPa"], row["T_K"]
    n = {k: row["local_" + k] for k in CORE + MANTLE}
    positive(pressure, t, *n.values())
    if not t or not n["Fe"] or not n["FeO"] or n["Ni"] > n["Fe"]:
        raise ValueError("requires Fe solvent and FeO")
    if any(row.get("local_" + k, 0) != 0 for k in ("C", "S")):
        raise ValueError("active C or S")
    metal = fsum(n[k] for k in CORE)
    # Cation basis, including two AlO1.5 per Al2O3.
    sil = fsum(n[k] for k in MANTLE) + n["Al2O3"]
    x = {k: n[k] / metal for k in CORE}
    d_fe = x["Fe"] / (n["FeO"] / sil)
    positive(d_fe, sil, metal)
    if not d_fe:
        raise ValueError("undefined Fe ratio")
    flags = []
    nbo = None
    if element == "Ru":
        # Laurenz et al. (2016), sulfur-free section. Candidate Ru(II).
        log_kd = 0.74 + (12760 - 63 * pressure) / t
        exponent = 1
        flags.append("extrapolated_Ru")
    else:
        if model == "pyrolite":
            nbo = 2.7
        else:
            tetra = n["SiO2"] + 2 * n["Al2O3"]
            if not tetra:
                raise ValueError("missing tetrahedral cations")
            modifiers = fsum(n[k] for k in ("MgO", "CaO", "FeO", "NiO"))
            nbo = 2 * (modifiers - n["Al2O3"]) / tetra
            positive(nbo)
            if pressure >= 25:
                flags.append("extrapolated_structure_P25")
        values = {"P": pressure, "T": t, "D_Fe": d_fe, "NBO_T": nbo}
        values.update({"X_" + k: v for k, v in x.items()})
        for key, (lo, hi) in _LIMITS[element].items():
            if not lo <= values[key] <= hi:
                flags.append("extrapolated_" + key)
        # Ma (2001) Eqs. 23-24, at zero tracer fraction and gamma0 = 1.
        fe, tracer = _ma_pair_sum(
            t, {**x, element: 0.0}, ("O", element, "Si", "Ni"), _EPS[element], 1.0
        )
        if element == "Mo":
            exponent = 2
            log_k = 4.1 - (5563 + 215 * pressure) / t - 0.60 * (nbo - 2.7)
            if model == "S3":
                # Sensitivity only. The S3 tabulation implies log K - log KD = -log gamma_Fe.
                tracer = fe
        else:
            exponent = 3
            log_k = 1.8 - (6942 + 84 * pressure) / t - 0.69 * (nbo - 2.7)
        log_kd = log_k + exponent * fe - tracer

    log_d = log_kd + exponent * log10(d_fe)
    d = 10.0**log_d
    # Compute the small surviving mantle fraction directly, especially for Ru.
    p = 1.0 / (1.0 + d * (metal / sil))
    if not isfinite(d) or d <= 0 or not 0 < p < 1:
        raise ArithmeticError("unrepresentable partition")
    return {
        "D": d,
        "p": p,
        "flags": "|".join(flags),
        "nbo_t": nbo,
        "joint_domain": "unknown",
        "logKD": log_kd,
        "D_Fe": d_fe,
    }
