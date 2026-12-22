"""Inspect native local solver calls without changing returned values."""

from math import log10
from pathlib import Path
from unittest.mock import patch

import pandas as pd

from accrediff.trace_elements.quickstart import ForwardKDOSolver, replay

out = Path(__file__).resolve().parent
original = ForwardKDOSolver.solve_x_for_KD_O
observed = []


def inspect(self, target, **kw):
    r = original(self, target, **kw)
    p = self.p

    def actual(r, p):
        x = r.x_ / (r.x_ + r.y_ + r.z_ + p.u + p.m + p.n)
        den = (1.148 * x + 1.319 * x * x) * (r.a_ + r.b_ + r.c_ + r.d_) ** 2
        return den, r.a_ * r.d_ / den

    if actual(r, p)[0] < 1e-15:
        from dataclasses import replace

        for scale in (1, 10, 1000):
            q = replace(
                p,
                **{
                    k: getattr(p, k) * scale
                    for k in ("Fe_t", "Ni_t", "Si_t", "O_L", "u", "m", "n")
                },
            )
            sol = original(
                ForwardKDOSolver(
                    q, nonneg="clip", enforce_z_box=True, enforce_d_nonneg=True
                ),
                target,
                **kw,
            )
            den, v = actual(sol, q)
            observed.append(
                {
                    "goal": goal,
                    "event": len(calls),
                    "scale": scale,
                    "target": target,
                    "reported": sol.KD_O_,
                    "actual": v,
                    "error_dex": log10(v / target),
                    "den": den,
                    "Fe_total": q.Fe_t,
                    "reducing_balance_over_Fe": q.O_L / q.Fe_t,
                    "metal_O": sol.d_ / scale,
                    "metal_Fe": sol.a_ / scale,
                    "Ni_metal_fraction": sol.b_ / q.Ni_t,
                }
            )
    calls.append(r)
    return r


initial = pd.read_csv(
    "examples/quickstart/Tables/03_embryo_bulk_composition.csv"
).set_index("i")
with patch.object(ForwardKDOSolver, "solve_x_for_KD_O", inspect):
    for goal in [4189, 2768, 4755]:
        calls = []
        _, h = replay(Path("."), goal, development=True)
        ids = h.loc[h.kind != "initial", "key"].tolist()
        assert len(ids) == len(calls)
        for row in observed:
            if row["goal"] == goal:
                row["key"] = ids[row["event"]]
                impact = h[h.key == row["key"]].iloc[0]
                row["impactor"] = int(impact.impactor)
                assert not (
                    (h.target == impact.impactor)
                    & (h.kind != "initial")
                    & (h.time_Myr <= impact.time_Myr)
                ).any()
                row["CI_ratio_03"] = initial.at[impact.impactor, "CI_ratio"]
                row["v"] = impact.v
                if row["scale"] == 1:
                    assert impact.oxygen_floor
                    assert abs(impact.oxygen_kd_direct - row["actual"]) < 1e-12
a = pd.DataFrame(observed)
a.to_csv(out / "solver.csv", index=False)
print(a[["key", "scale", "error_dex", "den", "Ni_metal_fraction"]])
