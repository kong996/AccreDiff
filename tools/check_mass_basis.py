"""Read-only audit of the M1.4.14 Quickstart whole-body mol/kg basis.

Run python tools/check_mass_basis.py [--tables PATH]. No solver imports.
Only major-species oxygen is explicitly observed. Passive categories are
predicted from endmembers and checked against the observed mass complement.
O_stress is a reservation, not a further oxygen source or exchange permission.
"""

import argparse
import json
from math import fsum, isfinite
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
BUDGET = ROOT / "docs/trace_elements/M1.4_mass_budget"
TABLES = ROOT / "examples/quickstart/Tables"
ZONES = ("EF", "EC", "OC", "CI")
BETA = {
    "EF": 262.01399 / 40.304,
    "EC": 123.5 / 24.305,
    "OC": 237.82349 / 40.304,
    "CI": 95.4 / 24.305,
}
MAJOR = {
    "Mg": 24.305,
    "Al": 26.982,
    "Ca": 40.078,
    "Fe": 55.845,
    "Ni": 58.693,
    "Si": 28.085,
    "O": 15.999,
}
TRACE = {
    "Co": 58.933,
    "Mo": 95.95,
    "Ru": 101.07,
    "Ti": 47.867,
    "Hf": 178.49,
    "W": 183.84,
    "V": 50.942,
    "Cr": 51.996,
}
O_STRESS = {"Co": 1, "Mo": 2, "Ti": 2, "Hf": 2, "W": 3, "V": 1.5, "Cr": 1}
PASSIVE = (
    "eight",
    "O_stress",
    "S",
    "other_locked",
    "O_unassigned",
    "residual_unspecified",
)
SPECIES = ("MgO", "Al2O3", "CaO", "FeO", "NiO", "SiO2", "Fe", "Ni", "Si", "O")
EARTH_KG = 5.9722e24


def require(ok, where):
    if not ok:
        raise ValueError(where)


def inventory(row, kg, where):
    require(isfinite(kg) and kg > 0, where)
    q = {k: row[k] * kg for k in SPECIES}
    require(all(isfinite(x) and x >= 0 for x in q.values()), where)
    return {
        "Mg": q["MgO"],
        "Al": 2 * q["Al2O3"],
        "Ca": q["CaO"],
        "Fe": q["FeO"] + q["Fe"],
        "Ni": q["NiO"] + q["Ni"],
        "Si": q["SiO2"] + q["Si"],
        "O": fsum(
            (
                q["MgO"],
                3 * q["Al2O3"],
                q["CaO"],
                q["FeO"],
                q["NiO"],
                2 * q["SiO2"],
                q["O"],
            )
        ),
        "O_L": fsum((q["Fe"], q["Ni"], 2 * q["Si"], -q["O"])),
    }


def mix(rows, weights):
    return {
        k: fsum(rows[z][k] * w for z, w in weights.items())
        for k in next(iter(rows.values()))
    }


def ledger(name):
    frame = pd.read_csv(BUDGET / f"M1.4.14_{name}.csv", float_precision="round_trip")
    rows = frame[frame.profile == "quickstart"].set_index("zone", verify_integrity=True)
    require(set(rows.index) == set(ZONES), name)
    return rows.to_dict("index")


def audit(tables=TABLES):
    tables = Path(tables)
    maxima = {}

    def check(key, actual, expected, where, scale=None):
        base = abs(expected) if scale is None else scale
        diff = abs(actual - expected)
        require(
            isfinite(diff) and isfinite(base) and diff <= 1e-12 * base,
            f"{where}: {key} {actual!r} != {expected!r}, scale {base}",
        )
        maxima[key] = max(maxima.get(key, 0.0), diff / base if base else 0.0)

    budget = ledger("budget")
    elements = ledger("elements")
    src = pd.read_csv(
        tables / "Meteorites_composition.csv", index_col=0, float_precision="round_trip"
    )
    require(src.index.is_unique and set(src.index) == set(SPECIES), "02 species")
    basis = {}
    for z in ZONES:
        b, el = budget[z], elements[z]
        check("beta", b["beta"], BETA[z], z)
        require(
            all(
                isfinite(v) and v >= 0
                for v in [*(b[k] for k in PASSIVE), *(el[k] for k in TRACE)]
            ),
            z,
        )
        q = inventory(src[z], BETA[z], z)
        check("major", fsum(q[k] * w for k, w in MAJOR.items()), b["major"], z)
        check("Ni_g", q["Ni"] * MAJOR["Ni"], el["Ni"], z)
        check("eight", fsum(el[k] for k in TRACE), b["eight"], z)
        check(
            "O_stress",
            fsum(el[k] * n / TRACE[k] for k, n in O_STRESS.items()) * MAJOR["O"],
            b["O_stress"],
            z,
        )
        check("closure", fsum(b[k] for k in ("major", *PASSIVE)), 1000, z)
        basis[z] = q

    def verify(row, kg, source_kg, where, parents=None):
        check("source_kg", fsum(source_kg.values()), kg, where)
        measured = inventory(row, kg, where)
        expected = mix(basis, source_kg)
        # Near zero, OL is a signed difference. Scale by major redox inventories.
        scale = expected["Fe"] + expected["Ni"] + 2 * expected["Si"]
        for k, x in measured.items():
            norm = scale if k == "O_L" else None
            check(k, x, expected[k], where, norm)
            if parents:
                check("parents_" + k, x, fsum(p[k] for p in parents), where, norm)
        if "O_L" in row:
            check("declared_OL", row["O_L"] * kg, expected["O_L"], where, scale)
        if "conserved_zero" in row:
            require(
                row["conserved_zero"] == (expected["O_L"] == 0), where + " zero proof"
            )
        b = mix(
            {z: {k: budget[z][k] for k in ("major", *PASSIVE)} for z in ZONES},
            source_kg,
        )
        major = fsum(measured[k] * w for k, w in MAJOR.items())
        passive = fsum(b[k] for k in PASSIVE)
        check("major", major, b["major"], where)
        check("passive", 1000 * kg - major, passive, where)
        check("closure", major + passive, 1000 * kg, where)
        return kg, source_kg, measured

    initial = pd.read_csv(
        tables / "03_embryo_bulk_composition.csv", float_precision="round_trip"
    )
    require(len(initial) == 1244 and initial.i.is_unique, "incomplete or duplicate 03")
    seeds = {}
    for r in initial.to_dict("records"):
        tag = f"03 id {r['i']}"
        kg = r["m_e"] * EARTH_KG
        source = {z: r[z] * EARTH_KG for z in ZONES}
        for z, m in source.items():
            require(m >= 0, tag)
            check("zone_fraction", r[z + "_ratio"] * kg, m, tag, kg)
        seeds[r["i"]] = verify(r, kg, source, tag)

    books = [
        pd.read_excel(tables / name, sheet_name=None)
        for name in (
            "04_accretion_history.xlsx",
            "05_impact_events.xlsx",
            "06_differentiation.xlsx",
        )
    ]
    counts = {"planets_1": 142, "planets_2": 96, "planets_3": 26}
    require(all(set(book) == set(counts) for book in books), "04–06 sheet mismatch")
    terminals = {}
    for sheet, count in counts.items():
        active = seeds.copy()
        frames = [book[sheet] for book in books]
        require(all(len(df) == count for df in frames), sheet + " event count")
        for line, (a, b, c) in enumerate(
            zip(*(df.to_dict("records") for df in frames)), 2
        ):
            tag = f"{sheet} Excel row {line}"
            i, j = b["target_id"], b["impactor_id"]
            require(
                i == a["indexi"] == a["product_id"] == c["target_id"]
                and j == a["indexj"]
                and i != j
                and i in active
                and j in active,
                tag + " genealogy",
            )
            for t in (a["time"] / 1e6, b["Time"], c["Time"]):
                check("time", t, a["Time"], tag)
            ma, za, pa = active[i]
            mb, zb, pb = active.pop(j)
            kg = ma + mb
            for m, ref in (
                (a["m_ei"], ma),
                (a["m_ej"], mb),
                (b["m_target"], ma),
                (b["m_impactor"], mb),
                (a["Mass"], kg),
                (b["Mass"], kg),
                (c["m_e"], kg),
            ):
                check("mass", m * EARTH_KG, ref, tag)
            check("impact_ratio", b["Impact ratio"], mb / kg, tag)
            source = {z: za[z] + zb[z] for z in ZONES}
            active[i] = verify(c, c["m_e"] * EARTH_KG, source, tag, (pa, pb))
        terminals[sheet] = {
            "id": i,
            "predicted_passive_g_per_kg": {
                k: fsum(source[z] * budget[z][k] for z in ZONES) / kg for k in PASSIVE
            },
        }
    return {
        "initial": len(initial),
        "events": sum(counts.values()),
        "max_scaled_errors": maxima,
        "terminal": terminals,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path, default=TABLES)
    print(json.dumps(audit(parser.parse_args().tables), indent=2, allow_nan=False))
