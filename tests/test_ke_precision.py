"""Verify Quickstart masses directly against the initial file and merger log."""

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "examples/dataset/N_body_dataset/note_02"


def test_ke_mass_precision():
    masses = {
        i: float(line.split()[3])
        for i, line in enumerate((DATA / "note_002.dat").read_text().splitlines())
    }
    events = iter(
        line.split()
        for line in (DATA / "Collisionsnote_02.dat").read_text().splitlines()
    )
    event = next(events)
    files = sorted(DATA.glob("aeinote_02_*.dat"))
    assert len(files) == 1001
    for path in files:
        lines = path.read_text().splitlines()
        time = float(lines[0].split()[0])
        while event and float(event[0]) <= time:
            i, j = int(event[1]), int(event[13])
            a, b = masses.pop(i), masses.pop(j)
            assert (a, b) == (float(event[2]), float(event[14]))
            survivor = i if a > b or (a == b and i < j) else j
            masses[survivor] = a + b
            event = next(events, None)
        for line in lines:
            fields = line.split()
            assert len(fields) == 12
            assert float(fields[10]) == masses[int(fields[1])], (path, fields[1])
            assert all(format(float(x), ".20g") == x for x in fields[-2:])
    assert event is None


def test_quickstart_source_masses():
    initial = pd.read_csv(
        ROOT / "examples/quickstart/Tables/03_embryo_bulk_composition.csv",
        float_precision="round_trip",
    ).set_index("i")
    assert len(initial) == 1244
    assert (
        initial[["EF", "EC", "OC", "CI"]].sum(axis=1) / initial.m_e - 1
    ).abs().max() < 1e-14
    assert initial.at[1936, "m_e"] == float("1.183785199673887418e-08") / 3.003e-6
    sources = pd.read_csv(
        ROOT / "docs/trace_elements/Quickstart_KE/sources.csv",
        float_precision="round_trip",
    )
    origin = [
        float(line.split()[3]) / 3.003e-6
        for line in (DATA / "note_002.dat").read_text().splitlines()
    ]
    for row in sources.itertuples():
        assert row.mass_Mearth == origin[row.origin]
