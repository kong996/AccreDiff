"""Opt-in Quickstart scenarios only. No changes to production parameter sets."""

from math import fsum, isfinite
from numbers import Real
from pathlib import Path

import numpy as np
import pandas as pd

from ..constant import Elements
from .core import check
from .huang_dev import partition
from .lithophile import replay_tihfw
from .moru import sources
from .nico_sources import _batches, stages
from .quickstart import replay
from .terminal import distribution
from .vcr_history import replay_vcr

ELEMENTS = ("Ni", "Co", "V", "Cr", "Ti", "Hf", "Mo", "W", "Ru")
# Ni and its oxygen are already included in the native major inventory.
OXYGEN = np.array([0.0, 1.0, 1.5, 1.0, 2.0, 2.0, 2.0, 3.0, 1.0])
MU = np.array([Elements[k] for k in ELEMENTS])


def _inputs(root, goal, *, reserve_ru=True):
    docs = root / "docs/trace_elements"

    def read(name):
        return pd.read_csv(docs / name, float_precision="round_trip")

    def profile(name):
        table = read(f"M1.4_mass_budget/M1.4.14_{name}.csv")
        return table.loc[table.profile == "quickstart"].set_index(
            "zone", verify_integrity=True
        )

    comp = profile("elements")
    budget = profile("budget").loc[comp.index]
    mol = comp.loc[:, list(ELEMENTS)].to_numpy() / MU
    extra = mol[:, -1] * Elements["O"] if reserve_ru else 0.0
    if (
        not np.isfinite(mol).all()
        or (mol < 0).any()
        or not (budget.residual_unspecified >= extra).all()
    ):
        raise ValueError("invalid endmember or insufficient passive mass for RuO")
    if not np.allclose(
        (mol[:, :-1] @ OXYGEN[:-1]) * Elements["O"], budget.O_stress, rtol=1e-10, atol=0
    ):
        raise ValueError("seven-element oxygen budget mismatch")
    main = read("M1.7_coupling/M1.7.1_main.csv")
    leaves, lgi = _batches(
        sources(root, goal).reset_index(drop=True), main[main.target == goal]
    )
    supply = (
        comp.loc[leaves.zone, list(ELEMENTS)].to_numpy()
        / MU
        * leaves.mass_kg.to_numpy()[:, None]
    )
    return leaves, lgi, supply


def _pool(row, zero):
    if row["phase"] == "silicate_only":
        if not zero or any(row["local_" + k] != 0 for k in ("Fe", "Si", "O", "Ni")):
            raise ValueError("uncertified single phase")
        if row.get("no_metal_input", False):
            return (
                "coreless_initial" if row["kind"] == "initial" else "direct_mantle_mix"
            )
        return "certified_silicate_only"
    if row["phase"] != "two_phase" or not row["local_Fe"] > 0:
        raise ValueError("unknown phase")
    if row["local_Ni"] > row["local_Fe"]:
        if not zero:
            raise ValueError("Ni-rich pool without conserved zero")
        return "zero_OL_Ni_rich_upper_bound"
    return ""


def _fractions(r, vc, rule, model, veneer):
    core = (
        [r[e + "_p"] for e in ELEMENTS[:2]]
        + [vc["base_" + e + "_p"] for e in ELEMENTS[2:4]]
        + [0.0, 0.0]
    )
    mantle = (
        [r[e + "_p_mantle"] for e in ELEMENTS[:2]]
        + [vc["base_" + e + "_sil_fraction"] for e in ELEMENTS[2:4]]
        + [1.0, 1.0]
    )
    details = [{"flags": "" if r["Ni_pressure_ok"] else "native_Ni_outside"}]
    for name, source in (("Co", r), ("V", vc), ("Cr", vc)):
        details.append(
            {"flags": "pressure_extension" if source[name + "_extrapolated"] else ""}
        )
    details.extend([{"flags": "D0_sensitivity_required"} for _ in range(2)])
    for e in (ELEMENTS[6:-1] if veneer else ELEMENTS[6:]):
        meta = (
            {"p": 1.0, "D": np.nan, "flags": rule}
            if rule
            else partition(r, e, development=True, model=model)
        )
        mantle.append(meta["p"])
        core.append(1 - meta["p"])
        details.append(meta)
    f = np.array([core, mantle])
    if (f < 0).any() or not np.allclose(f.sum(axis=0), 1, rtol=1e-12, atol=0):
        raise ArithmeticError("invalid transfer fractions")
    return f, details


def _veneer(leaves, f_lv):
    """Dauphas (2017) endmember. Uniform material within each delivery batch."""
    pre, post = leaves.x_pre.to_numpy(), leaves.x_post.to_numpy()
    if not ((pre >= 0) & (post <= 1) & (post > pre)).all():
        raise ValueError("invalid delivery intervals")
    width = post - pre
    # Measure backwards from completion to resolve small terminal windows.
    fraction = np.clip((f_lv - (1 - post)) / width, 0.0, 1.0)
    fraction[pre >= 1 - f_lv] = 1
    fraction[post <= 1 - f_lv] = 0
    fraction[post == 1] = np.minimum(f_lv / width[post == 1], 1)
    if f_lv == 1:
        fraction.fill(1)
    check(f_lv, fsum(fraction * leaves.mass_kg) / fsum(leaves.mass_kg), 1e-11)
    return fraction


def _walk(root, goal, model, leaves, supply, reject_rich, lv):
    # Ru is independent of the exchange ledger under Dauphas. A side
    # branch carries unsplit Ru until the target receives it.
    veneer = lv is not None
    oxygen = OXYGEN.copy()
    if veneer:
        oxygen[-1] = 0

    _, history = replay(
        root,
        goal,
        development=True,
        include_local=True,
        versioned=True,
        extend_low=True,
    )
    vc = replay_vcr(root, goal, development=True, extend_low=True)[0].set_index(
        "key", verify_integrity=True
    )
    seed = pd.read_csv(
        root / "examples/quickstart/Tables/03_embryo_bulk_composition.csv",
        float_precision="round_trip",
    ).set_index("i")
    groups = leaves.groupby("carrier_at_cut").indices
    active = {}
    events = []
    strict = []
    for r in history.to_dict("records"):
        i, key = r["target"], r["key"]
        initial = r["kind"] == "initial"
        if initial:
            idx = groups.pop(i)
            q = supply[idx]
            locked = np.zeros((2, *q.shape))
            zero = whole = bool(seed.at[i, "conserved_zero"])
            inherited = False
            prior = q
            old_free = np.zeros_like(q)
        else:
            ia, a, za, ba = active.pop(i)
            ib, b, zb, bb = active.pop(r["impactor"])
            zero, whole, inherited = zb, za and zb, ba or bb
            idx = np.r_[ia, ib]
            u, v = r["u"], r["v"]
            q = np.vstack((v * a[1], u * b[0] + b[1]))
            locked = np.array(
                [
                    np.vstack((a[0], (1 - u) * b[0])),
                    np.vstack(((1 - v) * a[1], np.zeros_like(b[1]))),
                ]
            )
            prior = np.vstack((a[1], b[1]))
            old_free = np.vstack((a[0], b[0])) * oxygen
        if r["no_metal_input"] and not initial and np.any(b[0]):
            raise ValueError("nonzero incoming core inventory")
        rule = _pool(r, zero)
        direct = rule == "zero_OL_Ni_rich_upper_bound"
        if direct and reject_rich:
            raise ValueError("strict Ni-rich rejection at " + key)
        blocked = inherited or direct
        strict.append(
            {
                "goal": goal,
                "key": key,
                "blocked": blocked,
                "direct": direct,
                "flags": rule or ("upstream" if inherited else ""),
            }
        )
        vrow = vc.loc[key]
        f, details = _fractions(r, vrow, rule, model, veneer)
        pending = veneer and i != goal
        delivered = np.nan
        if veneer:
            # Exclude Ru from the participating and bypass exchange arrays.
            f = np.column_stack((f, [0.0, 0.0]))
            locked[:, :, -1] = 0
            q[:, -1] = 0
            details.append(
                {"flags": "awaiting_main_delivery" if pending else "late_veneer"}
            )
        phases = locked + q[None, :, :] * f[:, None, :]
        bulk = supply[idx]
        unassigned = np.zeros_like(bulk)
        if pending:
            unassigned[:, -1] = bulk[:, -1]
        elif veneer:
            # Each origin has a single, immutable delivery interval.
            phases[1, :, -1] = bulk[:, -1] * lv[idx]
            phases[0, :, -1] = bulk[:, -1] * (1 - lv[idx])
            incoming = idx if initial else ib
            delivered = np.average(
                lv[incoming], weights=leaves.mass_kg.to_numpy()[incoming]
            )
            if not initial:
                if not np.array_equal(phases[:, : len(ia), -1], a[:, :, -1]):
                    raise ArithmeticError("Ru changed after delivery")
                if not np.all(leaves.raw_line.to_numpy()[ib] == int(key[5:])):
                    raise ValueError("incorrect main-chain delivery")
        if (phases < 0).any() or not np.allclose(
            phases.sum(axis=0) + unassigned, bulk, rtol=1e-10, atol=0
        ):
            raise ArithmeticError("origin closure " + key)
        # Initially reserve the full oxide demand. Free oxygen stays with its source.
        net = (phases[1] - prior) * oxygen
        free = old_free - net
        if (
            not np.allclose(
                free, phases[0] * oxygen, rtol=1e-10, atol=1e-12 * bulk * oxygen
            )
            or (free < -1e-10 * bulk * oxygen).any()
        ):
            raise ArithmeticError("oxygen closure " + key)
        active[i] = (idx, phases, whole, blocked)
        c, m = phases.sum(axis=1)
        total = bulk.sum(axis=0)
        for j, e in enumerate(ELEMENTS[:4]):
            native, prefix = (r, e) if j < 2 else (vrow, "base_" + e)
            check(c[j], native[prefix + "_core_mol"], 1e-10)
            check(m[j], native[prefix + "_mantle_mol"], 1e-10)
        extra = total[-1] * Elements["O"] / 1000 if not veneer else 0.0
        moved = c[2:] @ MU[2:] / 1000
        U = r["U_kg"] - moved
        V = r["V_kg"] + moved - extra
        if min(U, V, r["free_kg"] - extra) < 0 or max(0, r["sulfur_kg"] - V) > min(
            U, r["sulfur_kg"]
        ):
            raise ValueError("phase capacity " + key)
        check(U + V, r["free_kg"] - extra + r["sulfur_kg"], 1e-10)
        mantle_kg = r["mass_kg"] * (1 - r["CMF"])
        for j, e in enumerate(ELEMENTS):
            meta = details[j]
            standalone = veneer and e == "Ru"
            unknown = standalone and pending
            events.append(
                {
                    "goal": goal,
                    "key": key,
                    "element": e,
                    "model": model,
                    "formal_eligible": False,
                    "phase": r["phase"],
                    "no_metal_input": r["no_metal_input"],
                    "time_Myr": r["time_Myr"],
                    "target": i,
                    "impactor": r.get("impactor"),
                    "P_GPa": r["P_GPa"],
                    "T_K": r["T_K"],
                    "mass_kg": r["mass_kg"],
                    "mantle_kg": mantle_kg,
                    "bulk_mol": total[j],
                    "unassigned_mol": unassigned[:, j].sum(),
                    "lv_fraction": delivered if standalone else np.nan,
                    "core_mol": np.nan if unknown else c[j],
                    "mantle_mol": np.nan if unknown else m[j],
                    "mantle_ppm": (
                        np.nan if unknown else m[j] * MU[j] * 1000 / mantle_kg
                    ),
                    "retention": np.nan if unknown else m[j] / total[j],
                    "flags": meta["flags"],
                    "logKD": meta.get("logKD", np.nan),
                    "D_local": meta.get("D", np.nan),
                    "nbo_t": meta.get("nbo_t", np.nan),
                    "p_mantle": np.nan if standalone else f[1, j],
                    "participated_mol": np.nan if standalone else q[:, j].sum(),
                    "locked_mantle_mol": (
                        np.nan if standalone else locked[1, :, j].sum()
                    ),
                    "locked_core_mol": np.nan if standalone else locked[0, :, j].sum(),
                    "oxygen_reserved_mol": oxygen[j] * total[j],
                    "oxygen_free_mol": oxygen[j] * c[j],
                    "oxygen_bound_mol": oxygen[j] * m[j],
                    "oxygen_net_mol": net[:, j].sum(),
                    "oxygen_error_mol": (c[j] + m[j] - total[j]) * oxygen[j],
                    "ru_oxygen_kg": extra,
                    "residual_kg": r["free_kg"] - extra,
                }
            )
    if groups or set(active) != {goal} or sorted(idx) != list(range(len(leaves))):
        raise ValueError("incomplete tree")
    return pd.DataFrame(events), pd.DataFrame(strict), phases[:, np.argsort(idx)]


def nine_report(
    root,
    goal,
    *,
    development=False,
    model="full",
    strict=False,
    ru_model="Dauphas",
    f_lv=0.005,
):
    """Replay one development scenario. f_lv is a fraction of final body mass.

    Dauphas assigns Ru on delivery to the main branch. Laurenz uses the
    sulfur-free equilibrium law and its own RuO reserve. The D17 reporting
    intervals stay fixed when the delivery window changes.
    """
    if (
        type(strict) is not bool
        or development is not True
        or model not in ("full", "S3", "pyrolite")
    ):
        raise PermissionError("explicit Quickstart scenario required")
    root = Path(root)
    if ru_model not in ("Dauphas", "Laurenz"):
        raise ValueError("unknown Ru model")
    if (
        isinstance(f_lv, bool)
        or not isinstance(f_lv, Real)
        or not isfinite(f_lv)
        or not 0 < f_lv <= 1
    ):
        raise ValueError("f_lv must be a fraction in (0, 1]")
    veneer = ru_model == "Dauphas"
    leaves, lgi, supply = _inputs(root, goal, reserve_ru=not veneer)
    lv = _veneer(leaves, float(f_lv)) if veneer else None
    events, strict, phases = _walk(root, goal, model, leaves, supply, strict, lv)
    events["ru_model"] = ru_model
    events["f_lv"] = float(f_lv) if veneer else np.nan
    summary = events.tail(len(ELEMENTS)).copy()
    summary["status"] = "development_only"
    summary["D_mass_final"] = (
        summary.core_mol
        * summary.mantle_kg
        / (summary.mantle_mol * (summary.mass_kg - summary.mantle_kg))
    )
    outputs = []
    zones = []
    radial = []
    groups = []
    for j, e in enumerate(ELEMENTS):
        tag = {
            "goal": goal,
            "element": e,
            "model": model,
            "formal_eligible": False,
            "status": "development_only",
            "ru_model": ru_model,
            "f_lv": float(f_lv) if veneer else np.nan,
        }
        end = leaves.assign(
            **tag,
            simulation="quickstart",
            composition="M1.4.14",
            snapshot="end",
            bulk_mol=supply[:, j],
            core_mol=phases[0, :, j],
            mantle_mol=phases[1, :, j],
        )
        end = end.drop(columns=["Mo_mol", "Ru_mol", "Mo_bulk_share", "Ru_bulk_share"])
        end["mantle_share"] = end.mantle_mol / end.mantle_mol.sum()
        end["retention"] = end.mantle_mol / end.bulk_mol
        end["lv_fraction"] = lv if veneer and e == "Ru" else np.nan
        outputs.append(end)
        if veneer and e == "Ru":
            # Use only the retained part of a straddling batch for stage
            # attribution. Keep the original delivery intervals in sources.
            start = np.maximum(end.x_pre, 1 - float(f_lv))
            start = np.minimum(start, np.nextafter(end.x_post, -np.inf))
            end = end.assign(x_pre=np.where(lv > 0, start, end.x_pre))
        z, r, s = distribution(end, stages(end, lgi))
        for rows, field, values, name in (
            (zones, "zone", z, "mantle_share"),
            (radial, "a0_AU", r, "mantle_cdf"),
            (groups, "stage", s, "mantle_share"),
        ):
            rows.extend({**tag, field: k, name: v} for k, v in values.items())
    _, sensitivity = replay_tihfw(root, goal, development=True, extend_low=True)
    return {
        "events": events,
        "strict": strict,
        "summary": summary.reset_index(drop=True),
        "sources": pd.concat(outputs, ignore_index=True),
        "zones": pd.DataFrame(zones),
        "radial": pd.DataFrame(radial),
        "stages": pd.DataFrame(groups),
        "sensitivity": sensitivity,
    }
