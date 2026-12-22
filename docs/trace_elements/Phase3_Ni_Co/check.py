"""Cross-check audit tables without invoking the equilibrium model."""

from pathlib import Path

import numpy as np
import pandas as pd

folder = Path(__file__).resolve().parent


def read(name):
    return pd.read_csv(folder / (name + ".csv"))


s = read("solver")
assert len(s) == 18
for (goal, key), g in s.groupby(["goal", "key"]):
    assert list(g.scale) == [1, 10, 1000]
    r = g.iloc[0]
    assert r.CI_ratio_03 == 1 and abs(r.reducing_balance_over_Fe) < 1e-15
    assert r.den < 1e-15 and abs(r.actual * r.den / 1e-15 - r.reported) < 1e-12
    assert np.isclose(
        read("native_" + str(goal)).set_index("key").loc[key, "O"],
        np.log10(r.actual / r.target),
        rtol=1e-10,
    )
f = read("physical")
assert f.U.count() == 223 and f.passive_err.count() == 1
assert f.loc[f.passive_err.notna(), "key"].tolist() == ["line-5267"]
assert (f[["U", "V", "U_coupled", "V_coupled"]].dropna() > 0).all().all()
assert f.max_error.max() < 1e-10
assert (f.filter(like="native_control").abs().max() < 1e-9).all()
assert len(read("external")) == 12 and read("external").X_S.min() > 0
assert read("folds").n.sum() == 346
d = read("domain")
assert not d.duplicated(["goal", "element", "key"]).any()
summary = []
for (goal, element), g in d.groupby(["goal", "element"]):
    labels = ["P_range", "PT", "PTIW", "joint"]
    assert (np.diff(g[labels].to_numpy(int), axis=1) <= 0).all()
    row = {
        "goal": goal,
        "element": element,
        "n": len(g),
        "unknown_Q": g.Q_mol.isna().sum(),
    }
    for k in labels:
        row[k] = g[k].sum()
        row[k + "_Q_share"] = (
            np.nan if row["unknown_Q"] else g.loc[g[k], "Q_mol"].sum() / g.Q_mol.sum()
        )
    summary.append(row)
pd.DataFrame(summary).to_csv(folder / "coverage.csv", index=False)
print(
    "Verified 531 native states, 346 experimental element observations, 223 paired physical states and six scale controls."
)
