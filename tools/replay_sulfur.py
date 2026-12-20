"""Run with path to external Kong 2027 work_flow_S/Tables. No writes."""
import sys
from pathlib import Path
import pandas as pd
import numpy as np
import accrediff as ad
from accrediff.equilibration import process_history
from accrediff.inventory import PHASES


def fractions(event):
    kind = event["events"]
    if kind == "small":
        return 0., .7
    if kind == "global":
        return .05*event["k_mantle"], .7
    if kind == "partial":
        return event["k_mantle"], .3
    raise ValueError(kind)


def replay(path):
    print(ad.__file__, ad.__version__)
    t = pd.read_csv(path / "Meteorites_inventory_per_100g.csv", index_col=0)
    b = pd.read_csv(path / "03_embryo_bulk_composition.csv")
    cols = [*PHASES, "S"]
    saved = b[cols].copy()
    ad.EarlyComUpdater_S(b, t.to_dict(), t.index).batch_update()
    np.testing.assert_allclose(b[cols], saved, rtol=1e-8, atol=1e-12)
    print("S8", len(b), (b[cols]-saved).abs().max().max())
    initial = b.set_index("i", verify_integrity=True).to_dict("index")
    events = pd.read_excel(path / "05_impact_events_S.xlsx", sheet_name=None)
    expected = pd.read_excel(path / "06_differentiation_S.xlsx", sheet_name=None)
    assert events.keys() == expected.keys()
    total = 0
    for key, df in events.items():
        rows, live = process_history(initial, df.to_dict("records"), participation=fractions)
        assert len(live) == len(initial)-len(df)
        for col in ("target_id", "impactor_id", "Time"):
            np.testing.assert_allclose(df[col], expected[key][col], rtol=0, atol=1e-12)
        check = cols + ["m_e", "untracked_mass_fraction", "tracked_mass_fraction"]
        result = pd.DataFrame([r["product"] for r in rows])
        np.testing.assert_allclose(result[check], expected[key][check], rtol=1e-8, atol=1e-12)
        print(key, len(rows), (result[check]-expected[key][check]).abs().max().max(),
              max(abs(r["O_KD_log_residual"]) for r in rows))
        total += len(rows)
    print("S7", total)


if __name__ == "__main__":
    replay(Path(sys.argv[1]))
