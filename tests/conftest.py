"""Independent Ni/Co transport reference from the saved 03 and 06 inventories."""

from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from accrediff.chemistry import KDCalculator


@pytest.fixture(scope="session")
def inventory_reference():
    root = Path(__file__).resolve().parents[1]
    tables = root / "examples/quickstart/Tables"
    docs = root / "docs/trace_elements"

    def read(name):
        return pd.read_csv(docs / "M1.7_coupling" / name, float_precision="round_trip")

    initial = pd.read_csv(
        tables / "03_embryo_bulk_composition.csv", float_precision="round_trip"
    ).set_index("i")
    elements = (
        pd.read_csv(
            docs / "M1.4_mass_budget/M1.4.14_elements.csv", float_precision="round_trip"
        )
        .query("profile=='quickstart'")
        .set_index("zone")
    )
    kd = KDCalculator()

    @lru_cache(None)
    def reference(goal, el):
        sheet = {4189: "planets_1", 2768: "planets_2", 4755: "planets_3"}[goal]
        src = (
            pd.read_csv(
                docs / "Quickstart_KE/sources.csv", float_precision="round_trip"
            )
            .query("goal == @goal")
            .copy()
        )
        src["bulk"] = src.mass_Mearth * src.zone.map(elements[el]) / 1000
        events = read("M1.7.3_events.csv").query("sheet == @sheet")
        results = pd.read_excel(tables / "06_differentiation.xlsx", sheet_name=sheet)
        snapshots = (
            read("M1.7.5_snapshots.csv").query("goal==@goal").set_index("snapshot")
        )
        saved = {}
        bodies = {}

        def split(q, fe, feo, p, t):
            if fe == 0:
                return np.zeros_like(q), q.copy()
            metal = fe * kd.get_KD(el, p, t)
            return q * (metal / (metal + feo)), q * (feo / (metal + feo))

        for key in src.carrier_at_cut.unique():
            r = initial.loc[key]
            q = np.where(src.carrier_at_cut == key, src.bulk, 0.0)
            bodies[key] = (r, *split(q, r.Fe, r.FeO, r.P, r["T"]))
        for e, r in zip(events.itertuples(), results.itertuples(), strict=True):
            a, c, m = bodies[e.target]
            b, d, n = bodies.pop(e.impactor)
            u, v = e.impactor_core, e.target_mantle
            fe = r.Fe * r.m_e - a.Fe * a.m_e - (1 - u) * b.Fe * b.m_e
            feo = r.FeO * r.m_e - (1 - v) * a.FeO * a.m_e
            if b.Fe == b.Ni == b.Si == b.O == 0:
                assert not d.any()
                assert abs(fe) < 1e-15
                fe = 0.0
            assert fe >= 0 and feo > 0
            x, y = split(v * m + n + u * d, fe, feo, e.P_GPa, e.T_K)
            bodies[e.target] = (r, c + (1 - u) * d + x, (1 - v) * m + y)
            if (
                "pre" in snapshots.index
                and abs(e.time_Myr - snapshots.at["pre", "time_Myr"]) < 1e-10
            ):
                saved["pre"] = (c, m)
                saved["post"] = bodies[e.target][1:]
        saved["end"] = bodies[goal][1:]
        for label, (c, m) in saved.items():
            j = snapshots.at[label, "main_event"]
            snapshots.at[label, "mass_Mearth"] = src.loc[
                src.join_index < j + (label != "pre"), "mass_Mearth"
            ].sum()
            snapshots.loc[label, ["Ni_core_Mearth", "Ni_mantle_Mearth"]] = (
                c.sum(),
                m.sum(),
            )
        src["mantle"] = saved["end"][1]
        src["share"] = src.mantle / src.mantle.sum()
        return snapshots.reset_index(), src

    return reference


@pytest.fixture(scope="session")
def coreless_events():
    """Directly mixed inputs from the 03 source ledger and the raw impact IDs."""
    init = {
        4189: (5186, 5371, 6107, 6291, 6654),
        2768: (5224, 5284, 5448, 5795, 5969, 6451, 6645),
        4755: (5948, 6260),
    }
    impacts = {
        4189: (5267, 5409, 5538, 5602),
        2768: (5271, 5290, 5430, 5479, 5551, 5770, 5780),
        4755: (5277, 5529),
    }
    return {
        g: {f"init-{i}" for i in ids} | {f"line-{i}" for i in impacts[g]}
        for g, ids in init.items()
    }


@pytest.fixture(scope="session")
def new_vcr_states(coreless_events):
    """Qualified in B in addition to the historical strict coverage."""
    lines = {4189: (5267, 5272, 5280, 5286), 2768: (5271, 5303, 5479, 5481), 4755: ()}
    return {
        g: {k for k in keys if k.startswith("init-")} | {f"line-{i}" for i in lines[g]}
        for g, keys in coreless_events.items()
    }
