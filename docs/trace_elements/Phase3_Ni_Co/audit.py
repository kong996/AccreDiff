"""Offline Phase 3 audit. Run at repository root with both publisher workbooks."""

from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import ConvexHull

from accrediff.trace_elements.quickstart import CORE, MANTLE, KDCalculator, replay

out = Path(__file__).resolve().parent
doc = out.parent
cache = Path(".cache/p3")
for key, digest in [
    ("a", "1cc3a7d4e58257e1a2790d0a32fde7f821b7f99a275138f8e296bfa16a1ef35e"),
    ("ext", "e0dc0f511d15977d6e2711d70cf59fea307ddc5b487c4b272b375ec988ce9c7c"),
]:
    assert sha256((cache / (key + ".xlsx")).read_bytes()).hexdigest() == digest
kd = KDCalculator()
ext = pd.read_excel(cache / "ext.xlsx", header=None, skiprows=3)
results = []
for i, r in ext.iterrows():
    if r[0] == "This study" and pd.notna(r[7]) and pd.notna(r[8]):
        assert r[5] > 0
        results.append(
            {
                "row": i + 4,
                "run": r[1],
                "X_S": r[5],
                "residual_dex": np.log10(
                    kd.get_KD("Ni", r[2], r[3])
                    / kd.get_KD("Co", r[2], r[3])
                    * r[8]
                    / r[7]
                ),
            }
        )
e = pd.DataFrame(results)
e.to_csv(out / "external.csv", index=False)
print("external", len(e), e.residual_dex.mean(), np.mean(e.residual_dex**2) ** 0.5)
a = pd.read_excel(cache / "a.xlsx", sheet_name="Table A3", header=None)
data = pd.read_csv(doc / "M1.3_literature_review/assessments/NiCo_A3.csv")
x = a.iloc[data.A3_row - 1, [0, 1, 5, 10, 2, 3]].to_numpy(float)
assert np.allclose(x[:, :2], data[["P_GPa", "T_K"]])


def features(x):
    p, t, f, fo, o, si = x.T
    return np.column_stack([p, t, 2 * np.log10(fo / f), o, si, fo])


lab = features(x)


def inside(train, test):
    center = train.mean(0)
    scale = np.ptp(train, axis=0)
    scale[scale == 0] = 1
    norm = (train - center) / scale
    _u, s, v = np.linalg.svd(norm, full_matrices=False)
    basis = v[s > 1e-10].T
    q = (test - center) / scale
    eq = ConvexHull(norm @ basis).equations
    return (np.abs(q - q @ basis @ basis.T).max(1) < 1e-9) & (
        (q @ basis @ eq[:, :-1].T + eq[:, -1]).max(1) <= 1e-9
    )


def design(m):
    p, t = lab[m, :2].T
    return np.column_stack((np.ones(len(p)), 1 / t, p / t))


folds = []
for el in ("Ni", "Co"):
    for high in (False, True):
        mask = (data.element == el) & ((data.P_GPa >= 5) == high)
        for name in data.study[mask].unique():
            test = mask & (data.study == name)
            train = mask & ~test
            coef, _, rank, _ = np.linalg.lstsq(
                design(train), data.published_logKD[train], rcond=None
            )
            assert rank == 3
            err = design(test) @ coef - data.published_logKD[test]
            folds.append(
                {
                    "element": el,
                    "high": high,
                    "study": name,
                    "n": len(err),
                    "mean": err.mean(),
                    "rmse": np.mean(err**2) ** 0.5,
                }
            )
folds = pd.DataFrame(folds)
folds.to_csv(out / "folds.csv", index=False)
for k, g in folds.groupby(["element", "high"]):
    print(k, len(g), np.average(g.rmse**2, weights=g.n) ** 0.5)
states = []
for goal in (4189, 2768, 4755):
    _, h = replay(Path("."), goal, include_local=True, development=True)
    m = sum(h["local_" + k] for k in CORE)
    s = sum(h["local_" + k] for k in MANTLE) + h.local_Al2O3
    sim = features(
        np.column_stack(
            [
                h.P_GPa,
                h.T_K,
                h.local_Fe / m,
                h.local_FeO / s,
                h.local_O / m,
                h.local_Si / m,
            ]
        )
    )
    native = pd.DataFrame({"key": h.key})
    F = h.local_Fe / m
    X = h.local_FeO / s
    for el, actual in {
        "Ni": h.local_Ni / h.local_NiO * h.local_FeO / h.local_Fe,
        "Si": h.local_Si / m * X**2 / (h.local_SiO2 / s * F**2),
        "O": F * h.local_O / m / (1.148 * X + 1.319 * X**2),
    }.items():
        native[el] = np.log10(
            actual / [kd.get_KD(el, p, t) for p, t in zip(h.P_GPa, h.T_K)]
        )
    native.to_csv(out / f"native_{goal}.csv", index=False)
    print(
        "native",
        goal,
        native.iloc[:, 1:].abs().max().to_list(),
        native.loc[native.O.abs().idxmax(), "key"],
    )
    for el in ("Ni", "Co"):
        z = pd.DataFrame(sim, columns=["P", "T", "IW_X", "X_O", "X_Si", "X_FeO"])
        z["goal"] = goal
        z["element"] = el
        z["key"] = h.key
        z["Q_mol"] = h[el + "_Q"]
        for high in (False, True):
            train = lab[(data.element == el) & ((data.P_GPa >= 5) == high)]
            ix = (sim[:, 0] >= 5) == high
            for j, label in [(1, "P_range"), (2, "PT"), (3, "PTIW"), (6, "joint")]:
                z.loc[ix, label] = (
                    (sim[ix, 0] >= train[:, 0].min())
                    & (sim[ix, 0] <= train[:, 0].max())
                    if j == 1
                    else inside(train[:, :j], sim[ix, :j])
                )
        states.append(z)
        print(
            goal,
            el,
            z[["P_range", "PT", "PTIW", "joint"]].sum().tolist(),
            z.Q_mol.isna().sum(),
            [
                np.nan
                if z.Q_mol.isna().any()
                else z.loc[z[c].astype(bool), "Q_mol"].sum() / z.Q_mol.sum()
                for c in ["PT", "PTIW", "joint"]
            ],
        )
pd.concat(states).to_csv(out / "domain.csv", index=False)
