"""Independent absolute-mole history stress test. Fixed native collision geometry."""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.special import expit

from accrediff.trace_elements.core import CO, O
from accrediff.trace_elements.quickstart import M_EARTH_KG, MASS, KDCalculator, replay

out = Path(__file__).resolve().parent
doc = out.parent
kd = KDCalculator()


def table(name):
    return (
        pd.read_csv(doc / f"M1.4_mass_budget/M1.4.14_{name}.csv")
        .query("profile=='quickstart'")
        .set_index("zone")
    )


budget = table("budget")
elements = table("elements")
ratios = pd.read_csv(
    "examples/quickstart/Tables/Meteorites_composition.csv", index_col=0
)
src = (
    pd.read_csv(doc / "M1.7_coupling/M1.7.2_sources.csv")
    .query("goal==4189")
    .reset_index(drop=True)
)
# Fe Ni Si O Co | FeO NiO SiO2 MgO Al2O3 CaO CoO
keys = ["Fe", "Ni", "Si", "O", "Co", "FeO", "NiO", "SiO2", "MgO", "Al2O3", "CaO", "CoO"]
mu = np.array(
    [CO if k == "Co" else CO + O if k == "CoO" else MASS[k] / 1000 for k in keys]
)
base = np.array(
    [
        [
            ratios[z][k] * budget.beta[z]
            if k in ratios.index
            else (elements.Co[z] / 1000 / CO if k == "CoO" else 0)
            for k in keys
        ]
        for z in src.zone
    ]
)
mass = src.mass_Mearth.to_numpy() * M_EARTH_KG
base *= mass[:, None]
assert np.allclose(
    base @ mu,
    mass * (budget.major[src.zone].to_numpy() / 1000 + base[:, 11] * (CO + O) / mass),
    rtol=1e-11,
)
_, history = replay(Path("."), 4189, development=True, include_local=True)


def solve(q, r, on):
    fe, ni, si = q[:3] + q[5:8]
    co = q[4] + q[11]

    kn, kc, ks, ko = [kd.get_KD(k, r.P_GPa, r.T_K) for k in ["Ni", "Co", "Si", "O"]]

    def fun(z, output=False):
        a = fe * expit(-z[0])
        x = fe * expit(z[0])
        y = ni * x / (x + kn * a)
        nm = ni * kn * a / (x + kn * a)
        cm = co * kc * a / (x + kc * a)
        w = co * x / (x + kc * a)
        c = si * expit(z[1])
        h = si * expit(-z[1])
        d = fe * np.exp(z[2])
        met = a + nm + c + d + on * (cm)
        sil = x + y + h + q[8] + 2 * q[9] + q[10] + on * w
        if output:
            return np.array([a, nm, c, d, cm, x, y, h, *q[8:11], w])
        X = x / sil
        return [
            (
                d
                - a
                - (nm)
                - 2 * c
                - on * (cm)
                + q[0]
                + q[1]
                + 2 * q[2]
                + on * q[4]
                - q[3]
            )
            / (d + a + nm + 2 * c + on * (cm)),
            np.log(c * x * x * met / (h * a * a * sil * ks)),
            np.log(a * d / ((1.148 * X + 1.319 * X**2) * met**2 * ko)),
        ]

    z = least_squares(
        fun,
        [
            np.log(r.local_FeO / r.local_Fe),
            np.log(r.local_Si / r.local_SiO2),
            np.log(r.local_O / (r.local_Fe + r.local_FeO)),
        ],
        gtol=1e-15,
        ftol=1e-14,
        xtol=1e-14,
        max_nfev=300,
    )
    err = max(abs(z.fun))
    if err >= 1e-10:
        for seed in [[0, -2, -3], [5, -9, -4], [-4, 0, -6], [10, -12, -10]]:
            other = least_squares(
                fun, seed, gtol=1e-14, xtol=1e-14, ftol=1e-14, max_nfev=300
            )
            if max(abs(other.fun)) < err:
                z = other
                err = max(abs(z.fun))
    return fun(z.x, True), err


def run(on):
    active = {}
    for r in history.itertuples():
        if r.kind == "initial":
            idx = src.carrier_at_cut.to_numpy() == r.target
            q = base[idx].sum(0)
            locked = np.zeros(12)
            part = np.zeros((2, len(src)))
            part[:, idx] = np.array([base[idx, 1] + base[idx, 6], base[idx, 11]])
            rem = np.zeros((2, 2, len(src)))
        else:
            left = active.pop(r.target)
            right = active.pop(r.impactor)
            if left is None or right is None:
                active[r.target] = None
                yield None, None, np.nan
                continue
            a, x = left
            b, y = right
            q = np.r_[r.u * b[:5], r.v * a[5:] + b[5:]]
            locked = np.r_[a[:5] + (1 - r.u) * b[:5], (1 - r.v) * a[5:]]
            part = r.u * y[0] + r.v * x[1] + y[1]
            rem = np.array([x[0] + (1 - r.u) * y[0], (1 - r.v) * x[1]])
        local, err = solve(q, r, on)
        if err >= 1e-10:
            active[r.target] = None
            yield None, None, err
            continue
        p = local[[6, 11]] / (local[[1, 4]] + local[[6, 11]])
        state = locked + local
        inv = rem + np.array([(1 - p[:, None]) * part, p[:, None] * part])
        assert np.allclose(inv.sum(2), state[[[1, 4], [6, 11]]], rtol=1e-10)
        assert np.allclose(inv.sum(0), rem.sum(0) + part, rtol=1e-12)
        bound = state[4] * O if not on else 0
        assert (
            abs(state @ mu + bound - (r.major_kg + r.Co_bulk_mol * (CO + O)))
            < 1e-10 * r.mass_kg
        )
        active[r.target] = state, inv
        yield state, inv, err


records = []
for r, (a, x, e), (b, y, f) in zip(history.itertuples(), run(0), run(1), strict=True):
    if a is None or b is None:
        records.append({"key": r.key, "passive_err": e, "coupled_err": f})
        continue
    cm = a[:5] @ mu[:5]
    dm = b[:5] @ mu[:5] - cm
    U = r.mass_kg * r.CMF - cm
    V = r.mass_kg * (1 - r.CMF) - a[5:] @ mu[5:] - a[4] * O - r.locked_kg
    assert abs(U + V - r.sulfur_kg - r.free_kg) < 1e-10 * r.mass_kg
    row = {
        "key": r.key,
        "U": U / r.mass_kg,
        "V": V / r.mass_kg,
        "U_coupled": (U - dm) / r.mass_kg,
        "V_coupled": (V + dm) / r.mass_kg,
        "delta_CMF_pp": 100 * dm / r.mass_kg,
        "max_error": max(e, f),
    }
    for j, k in enumerate(keys):
        if k not in ("Co", "CoO"):
            row[k + "_rel"] = b[j] / a[j] - 1
            phase = r.mass_kg * (r.CMF if j < 5 else 1 - r.CMF)
            row[k + "_abundance_rel"] = (
                b[j] / a[j] * phase / (phase + (dm if j < 5 else -dm)) - 1
            )
    if r.kind == "initial":
        idx = src.carrier_at_cut.to_numpy() == r.target
        # Restore native column normalization for a ratio control. Never propagate it as a physical inventory.
        control = (
            base[idx] / (budget.beta * ratios.sum())[src.zone].to_numpy()[idx, None]
        ).sum(0)
        native, err = solve(control, r, 0)
        assert err < 1e-10
        for el, j, l in [("Ni", 1, 6), ("Co", 4, 11)]:
            row[el + "_native_control"] = (
                native[l]
                / (native[j] + native[l])
                * getattr(r, el + "_bulk_mol")
                / getattr(r, el + "_mantle_mol")
                - 1
            )
    for j, k in enumerate(("Ni", "Co")):
        u = x[1, j]
        v = y[1, j]
        total = x[:, j].sum(0)
        ix = total > 0
        assert np.allclose(total, y[:, j].sum(0), rtol=1e-10)
        row[k + "_mapping"] = u.sum() / getattr(r, k + "_mantle_mol") - 1
        row[k + "_feedback"] = v.sum() / u.sum() - 1
        row[k + "_retention"] = np.max(abs((v - u)[ix] / total[ix]))
        delta = v / v.sum() - u / u.sum()
        row[k + "_share"] = max(abs(delta))
        row[k + "_radial"] = max(
            abs(pd.Series(delta).groupby(src.a0_AU).sum().cumsum())
        )
        row[k + "_batch"] = max(abs(pd.Series(delta).groupby(src.join_index).sum()))
        row[k + "_zone"] = max(abs(pd.Series(delta).groupby(src.zone).sum()))
    records.append(row)
results = pd.DataFrame(records).set_index("key")
results.to_csv(out / "physical.csv")
print(
    results.count().head(),
    results[results.max_error.isna()][["passive_err", "coupled_err"]]
    .dropna(how="all")
    .head(),
)
print(
    pd.concat(
        [results.min(), results.abs().max(), results.iloc[-1], results.abs().idxmax()],
        axis=1,
    )
)
