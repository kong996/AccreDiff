"""Strict, in-memory 03 → 06 replay, independent of the archived GMD tables.

Species are mol/kg of whole body. During impacts we factor out the common
Earth mass in kg, restoring it only when absolute mol are required.
"""

from dataclasses import dataclass
from io import StringIO
from math import fsum, isfinite
from pathlib import Path

import pandas as pd

from .chemistry import KDCalculator, MolarMassCalculator
from .differentiation import ForwardKDOSolver, KD_Params

MANTLE = ("MgO", "Al2O3", "CaO", "FeO", "NiO", "SiO2")
CORE = ("Fe", "Ni", "Si", "O")
SPECIES = MANTLE + CORE
ZONES = ("EF", "EC", "OC", "CI")


@dataclass
class StrictQuickstart:
    initial: pd.DataFrame
    events: dict[str, pd.DataFrame]
    diagnostics: pd.DataFrame


def _ratios(kind, k):
    if kind == "small":
        return 0.7, 0.0
    if not 0 <= k <= 1:
        raise ValueError("invalid mantle participation")
    if kind == "global":
        return 0.7, 0.05 * k
    if kind == "partial":
        return 0.3, k
    raise ValueError(f"unsupported impact regime {kind}")


def _totals(q):
    return (
        q["FeO"] + q["Fe"],
        q["NiO"] + q["Ni"],
        q["SiO2"] + q["Si"],
        fsum((q["FeO"], q["NiO"], 2 * q["SiO2"], q["O"])),
        q["MgO"],
        q["Al2O3"],
        q["CaO"],
    )


def _balance(before, after):
    errors = []
    for x, y in zip(_totals(before), _totals(after)):
        if not isfinite(x) or not isfinite(y) or abs(y - x) > 1e-12 * x:
            raise ArithmeticError(f"element inventory mismatch: {x} vs {y}")
        errors.append(abs(y - x) / x if x else 0.0)
    return max(errors)


def coreless_initial(row):
    """Identify an unmixed, metal-free CI seed from its source ledger and inventory.

    Only the comparison of two independent measurements of total mass allows
    roundoff. A positive contribution from any other zone excludes this branch.
    """
    if row["CI_ratio"] != 1 or any(row[z + "_ratio"] != 0 for z in ZONES[:-1]):
        return False
    if (
        not 0 < row["m_e"] < float("inf")
        or not 0 < row["CI"] < float("inf")
        or abs(row["CI"] - row["m_e"]) > 1e-12 * row["m_e"]
        or any(row[z] != 0 for z in ZONES[:-1])
    ):
        raise ValueError("inconsistent pure CI source masses")
    return all(row[k] == 0 for k in CORE)


def _equilibrate(q, ol, zero, pressure, temp, kd, log, **identity):
    if not all(isfinite(x) and x >= 0 for x in q.values()):
        raise ValueError("invalid species inventory")
    if not (0 < pressure < float("inf") and 0 < temp < float("inf")):
        raise ValueError("invalid pressure or temperature")
    if zero != (ol == 0.0):
        raise ArithmeticError("unproven zero or underflow in O_L")
    observed = fsum([q["Fe"], q["Ni"], 2 * q["Si"], -q["O"]])
    if abs(observed - ol) > 1e-12 * sum(_totals(q)[:4]):
        raise ArithmeticError("inconsistent inherited O_L")
    # No input metal is a boundary condition. It needs no solubility test.
    if identity.get("no_metal_input", False):
        if not zero or any(q[k] for k in CORE) or not any(q[k] for k in MANTLE):
            raise ValueError("invalid direct silicate transfer")
        local = q.copy()
        log.append(
            {
                **identity,
                "phase": "silicate_only",
                "P": pressure,
                "T": temp,
                "O_L": ol,
                "conserved_zero": zero,
                "observed_OL": observed,
                "balance_rel": _balance(q, local),
                "iw": None,
                "lower_bound": None,
                "Ni_error": None,
                "Si_error": None,
                "O_error": None,
                "params": None,
                "target_kd": None,
                "result": None,
            }
        )
        return local
    p = KD_Params(
        *_totals(q)[:3],
        ol,
        kd.get_KD("Ni", pressure, temp),
        kd.get_KD("Si", pressure, temp),
        q["MgO"],
        2 * q["Al2O3"],
        q["CaO"],
    )
    target = kd.get_KD("O", pressure, temp)
    r = ForwardKDOSolver(p).solve_x_for_KD_O(target, conserved_zero=zero)
    local = dict(q, FeO=r.x_, NiO=r.y_, SiO2=r.z_, Fe=r.a_, Ni=r.b_, Si=r.c_, O=r.d_)
    ni, si, oxygen = r.residuals or (None, None, None)
    log.append(
        dict(
            **identity,
            phase=r.phase,
            iw=r.iw,
            lower_bound=r.lower_bound,
            P=pressure,
            T=temp,
            O_L=ol,
            conserved_zero=zero,
            observed_OL=observed,
            balance_rel=_balance(q, local),
            Ni_error=ni,
            Si_error=si,
            O_error=oxygen,
            params=p,
            target_kd=target,
            result=r,
        )
    )
    return local


def initialize_quickstart(metadata, endmembers):
    """Apply 03 to an in-memory particle table and the Mg-normalized 02 table."""
    kd, log = KDCalculator(), []
    data = metadata.drop(columns=[*SPECIES, "O_L", "conserved_zero"], errors="ignore")
    if not data.i.is_unique or not data.index.is_unique:
        raise ValueError("duplicate 03 identity")
    src = endmembers.loc[list(SPECIES), list(ZONES)]
    if not all(isfinite(x) and x >= 0 for x in src.to_numpy().flat):
        raise ValueError("invalid endmember")
    # These inputs have no free metal oxygen. Nonnegative terms make the
    # zero proof exact: each contributing zone must have zero reducing budget.
    if (src.loc["O"] != 0).any() or (src.sum() <= 0).any():
        raise ValueError("expected Quickstart oxide and oxygen-free metal endmembers")
    # M1.4.14 Quickstart profile, mol Mg per kg of whole body.
    # Development validation only. Never apply beta to differentiated phases.
    if not src.loc["MgO"].eq(1).all():
        raise ValueError("expected Mg=1 endmembers")
    beta = {
        "EF": 6.500942586343786,
        "EC": 5.081259000205719,
        "OC": 5.900741613735609,
        "CI": 3.9251182884180214,
    }
    norm = src.mul(pd.Series(beta), axis=1).to_dict()
    molar_mass = MolarMassCalculator().molar_mass
    ci_major = fsum(norm["CI"][k] * molar_mass(k) for k in SPECIES)
    rows = []
    for i, row in enumerate(data.to_dict("records")):
        weights = {z: row[z + "_ratio"] for z in ZONES}
        if not (
            all(0 <= w <= 1 for w in weights.values())
            and abs(fsum(weights.values()) - 1) <= 1e-12
            and 0 < row["m_e"] < float("inf")
        ):
            raise ValueError("invalid initial mass or composition")
        q = {k: fsum(weights[z] * norm[z][k] for z in ZONES) for k in SPECIES}
        zero = all(not weights[z] or not any(src.at[k, z] for k in CORE) for z in ZONES)
        ol = fsum((q["Fe"], q["Ni"], 2 * q["Si"]))
        direct = coreless_initial({**row, **q})
        if direct and not 0 < ci_major <= 1000:
            raise ValueError("CI major mass exceeds whole-body budget")
        local = _equilibrate(
            q,
            ol,
            zero,
            row["P"],
            row["T"],
            kd,
            log,
            stage="03",
            no_metal_input=direct,
            sheet=None,
            row=i,
            target_id=row["i"],
            impactor_id=None,
            kind="initial",
        )
        rows.append(dict(**local, O_L=ol, conserved_zero=zero))
    data = data.join(pd.DataFrame(rows, index=data.index))
    return data, pd.DataFrame(log)


def _sheet(initial, events, name, kd, log):
    active = initial.set_index("i").to_dict("index")
    output = []
    for i, e in enumerate(events.itertuples()):
        if (
            e.target_id == e.impactor_id
            or not {e.target_id, e.impactor_id} <= active.keys()
        ):
            raise ValueError("invalid or inactive collision parent")
        left, right = active[e.target_id], active.pop(e.impactor_id)
        ma, mb = left["m_e"], right["m_e"]
        u, v = _ratios(e.events, e.k_mantle)
        a = {k: left[k] * ma for k in SPECIES}
        b = {k: right[k] * mb for k in SPECIES}
        pool = {k: a[k] * v + b[k] for k in MANTLE}
        locked = {k: a[k] * (1 - v) for k in MANTLE}
        pool.update({k: b[k] * u for k in CORE})
        locked.update({k: a[k] + b[k] * (1 - u) for k in CORE})
        # Only the participating fraction of impactor metal carries O_L.
        qa, qb = left["O_L"] * ma, right["O_L"] * mb
        local = _equilibrate(
            pool,
            qb * u,
            right["conserved_zero"],
            e.P_equil,
            e.T_equil,
            kd,
            log,
            stage="06",
            no_metal_input=all(right[k] == 0 for k in CORE),
            sheet=name,
            row=i,
            target_id=e.target_id,
            impactor_id=e.impactor_id,
            kind=e.events,
            u=u,
            v=v,
            locked_OL=qa + qb * (1 - u),
            total_OL=qa + qb,
        )
        mass = ma + mb
        product = {k: (locked[k] + local[k]) / mass for k in SPECIES}
        log[-1]["merger_balance_rel"] = _balance(
            {k: a[k] + b[k] for k in SPECIES}, {k: product[k] * mass for k in SPECIES}
        )
        active[e.target_id] = dict(
            **product,
            m_e=mass,
            O_L=(qa + qb) / mass,
            conserved_zero=left["conserved_zero"] and right["conserved_zero"],
        )
        output.append(dict(Time=e.Time, target_id=e.target_id, **product, m_e=mass))
    return pd.DataFrame(output)


def replay_impacts(initial, events):
    """Replay 05 from a 03 table carrying the independent reducing budget."""
    if not {"conserved_zero", "O_L"} <= set(initial):
        raise ValueError("Run Quickstart 03 first to generate O_L and conserved_zero")
    if not (
        initial.i.is_unique
        and pd.api.types.is_bool_dtype(initial.conserved_zero)
        and initial.conserved_zero.notna().all()
        and initial.conserved_zero.eq(initial.O_L.eq(0)).all()
        and all(0 <= v < float("inf") for v in initial.O_L)
        and all(0 < v < float("inf") for v in initial.m_e)
    ):
        raise ValueError("Invalid Quickstart 03 identities, masses or reducing budgets")
    for row in initial.to_dict("records"):
        if (
            row["conserved_zero"]
            and row["CI_ratio"] == 1
            and not any(row[z] for z in ZONES[:-1])
            and any(row[k] for k in CORE)
        ):
            raise ValueError("stale pure CI inventory: regenerate Quickstart 03")
        if not any(row[k] for k in CORE) and not (
            coreless_initial(row) and row["conserved_zero"]
        ):
            raise ValueError("unverified coreless seed")
    kd, log = KDCalculator(), []
    results = {
        key: _sheet(initial, group, key, kd, log) for key, group in events.items()
    }
    return results, pd.DataFrame(log)


def run_strict_quickstart(tables):
    """Rebuild 03 and replay 05 as 06. Read only the input tables, never write."""
    tables = Path(tables)
    metadata = pd.read_csv(
        tables / "03_embryo_bulk_composition.csv",
        index_col=0,
        float_precision="round_trip",
    )
    endmembers = pd.read_csv(
        tables / "Meteorites_composition.csv", index_col=0, float_precision="round_trip"
    )
    initial, log03 = initialize_quickstart(metadata, endmembers)
    restored = pd.read_csv(
        StringIO(initial.to_csv()), index_col=0, float_precision="round_trip"
    )
    if not initial.equals(restored):
        raise ArithmeticError("03 CSV round trip lost information")
    events = pd.read_excel(tables / "05_impact_events.xlsx", sheet_name=None)
    results, log06 = replay_impacts(restored, events)
    # Construct one record table so missing 03 impact fields are explicit.
    diagnostics = pd.DataFrame(log03.to_dict("records") + log06.to_dict("records"))
    return StrictQuickstart(restored, results, diagnostics)
