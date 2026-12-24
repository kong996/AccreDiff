"""Final mantle sources. Fractions refer to the final mantle inventory only."""

from math import fsum

import numpy as np
import pandas as pd

from .core import check, positive
from .moru_sources import trace_moru
from .nico_sources import trace_nico
from .tihfw_sources import trace_tihfw
from .vcr_sources import trace_vcr


def distribution(data, stages):
    """One terminal population. Combine ties before taking the radial CDF."""
    if data.empty or data.origin.duplicated().any() or data.zone.isna().any():
        raise ValueError("invalid terminal sources")
    for key in (
        "goal",
        "element",
        "status",
        "state_key",
        "ru_model",
        "f_lv",
        "model",
        "run",
        "experiment_id",
    ):
        if key in data and data[key].nunique(dropna=False) != 1:
            raise ValueError("mixed terminal populations")
    if not data.snapshot.eq("end").all():
        raise ValueError("terminal snapshot required")
    positive(*data.a0_AU, *data.bulk_mol)
    if data.mantle_mol.isna().all() and data.core_mol.isna().all():
        return None
    positive(*data.mantle_mol, *data.core_mol)
    for r in data.itertuples():
        check(r.bulk_mol, r.core_mol + r.mantle_mol, 1e-10)
    total = fsum(data.mantle_mol)
    if not total:
        return None
    share = data.mantle_mol / total
    by_zone = share.groupby(data.zone).sum()
    radial = share.groupby(data.a0_AU, sort=True).sum().cumsum()
    check(1, fsum(by_zone))
    check(1, radial.iloc[-1])
    d = stages[stages.scheme == "D17_overlap"].set_index("group")
    if not d.index.is_unique or not (data.x_post > data.x_pre).all():
        raise ValueError("invalid accretion intervals")
    for label, a, b in (
        ("I", 0, 0.6),
        ("II", 0.6, 0.995),
        ("III", 0.995, 1),
        ("IIa", 0.6, 0.9),
        ("IIb", 0.9, 0.995),
    ):
        width = np.maximum(0, np.minimum(b, data.x_post) - np.maximum(a, data.x_pre))
        expected = fsum(share * width / (data.x_post - data.x_pre))
        check(expected, d.at[label, "mantle_share"], 1e-10)
    check(1, fsum(d.loc[["I", "II", "III"], "mantle_share"]), 1e-10)
    return by_zone, radial, d.mantle_share


def terminal_report(root, goal, *, development=False, ru_mode=None):
    """Use explicit Mode 4. Missing phase histories never generate a mantle CDF."""
    if development is not True or ru_mode != 4:
        raise PermissionError("development and explicit Ru mode 4 required")
    summary, zones, radii, stages = [], [], [], []
    for trace in (trace_nico, trace_tihfw, trace_moru, trace_vcr):
        opts = {"ru_mode": ru_mode} if trace is trace_moru else {}
        _, sources, groups, *_ = trace(root, goal, development=True, **opts)
        end = sources[sources.snapshot == "end"]
        if trace is trace_tihfw:
            end = end[end.model.isin(["D0", "bulk"])]
            groups = groups[groups.model.isin(["D0", "bulk"])]
        for el, data in end.groupby("element"):
            tags = {
                "goal": goal,
                "element": el,
                "status": data.status.iloc[0],
                "model": data.model.iloc[0] if "model" in data else "native",
                "formal_eligible": False,
            }
            result = distribution(data, groups[groups.element == el])
            known = data.mantle_mol.notna().all()
            bulk = fsum(data.bulk_mol)
            mantle = fsum(data.mantle_mol) if known else np.nan
            summary.append(
                dict(
                    **tags,
                    reason=data.reason.iloc[0],
                    bulk_mol=bulk,
                    core_mol=fsum(data.core_mol) if known else np.nan,
                    mantle_mol=mantle,
                    retention=mantle / bulk if bulk else np.nan,
                    has_mantle_sources=result is not None,
                )
            )
            if result is not None:
                for seq, name, values, field in zip(
                    (zones, radii, stages),
                    ("zone", "a0_AU", "stage"),
                    result,
                    ("mantle_share", "mantle_cdf", "mantle_share"),
                    strict=True,
                ):
                    seq.extend({**tags, name: k, field: v} for k, v in values.items())
    return tuple(pd.DataFrame(rows) for rows in (summary, zones, radii, stages))


def extended_mantle_sources(root, goal, *, development=False, extend_low=False):
    """Terminal Co and V/Cr sources for the explicit low-pressure experiment.

    Return per-origin inventories, totals, endmembers, stages and radial CDFs.
    base and S3 are separate populations. The LGI partition is optional.
    """
    if development is not True or extend_low is not True:
        raise PermissionError("explicit low-pressure development scenario required")
    co, cs, cg = trace_nico(root, goal, development=True, extend_low=True)
    vc, vs, vg, _, _redox = trace_vcr(root, goal, development=True, extend_low=True)
    columns = [
        "key",
        "target",
        "impactor",
        "parents",
        "phase",
        "time_Myr",
        "u",
        "v",
        "P_GPa",
        "T_K",
        "mass_kg",
        "Co_extrapolated",
    ]
    if not co[columns].equals(vc[columns]):
        raise ValueError("inconsistent event history or pressure scenario")
    parts, totals, zones, stages, radii = [], [], [], [], []
    reference = None
    for element, model in (
        ("Co", "Co"),
        ("V", "base"),
        ("Cr", "base"),
        ("V", "S3"),
        ("Cr", "S3"),
    ):
        if element == "Co":
            events = co
            data = cs[(cs.snapshot == "end") & (cs.element == "Co")]
            groups = cg[cg.element == "Co"]
        else:
            events = vc
            data = vs[
                (vs.snapshot == "end") & (vs.element == element) & (vs.model == model)
            ]
            groups = vg[(vg.element == element) & (vg.model == model)]
        identity = data.set_index("origin")[
            ["zone", "a0_AU", "carrier_at_cut", "join_index", "mass_kg"]
        ].sort_index()
        if reference is None:
            reference = identity
        else:
            pd.testing.assert_frame_equal(
                reference, identity, check_dtype=False, rtol=1e-12, atol=0
            )
        result = distribution(data, groups)
        if result is None:
            raise ValueError("missing or zero mantle inventory")
        by_zone, cdf, _ = result
        mantle = fsum(data.mantle_mol)
        bulk = fsum(data.bulk_mol)
        core = fsum(data.core_mol)
        check(bulk, core + mantle, 1e-10)
        prefix = element if element == "Co" else model + "_" + element
        check(events.iloc[-1][prefix + "_mantle_mol"], mantle, 1e-10)
        check(events.iloc[-1][prefix + "_core_mol"], core, 1e-10)
        flags = events[element + "_extrapolated"]
        tags = {
            "goal": goal,
            "element": element,
            "model": model,
            "pressure_policy": "extend_low",
            "formal_eligible": False,
            "local_extrapolations": int(flags.sum()),
        }
        totals.append(
            {
                **tags,
                "origins": len(data),
                "bulk_mol": bulk,
                "core_mol": core,
                "mantle_mol": mantle,
                "retention": mantle / bulk,
            }
        )
        parts.append(
            data[
                [
                    "origin",
                    "zone",
                    "a0_AU",
                    "carrier_at_cut",
                    "join_index",
                    "join_Myr",
                    "x_pre",
                    "x_post",
                    "mass_kg",
                    "bulk_mol",
                    "core_mol",
                    "mantle_mol",
                    "reverse_core_mol",
                    "reverse_mantle_mol",
                    "mantle_share",
                    "retention",
                ]
            ].assign(**tags)
        )
        zones.extend({**tags, "zone": z, "mantle_share": v} for z, v in by_zone.items())
        radii.extend({**tags, "a0_AU": a, "mantle_cdf": v} for a, v in cdf.items())
        lgi = groups[groups.scheme == "LGI"]
        if not lgi.empty:
            check(1, fsum(lgi.mantle_share), 1e-10)
        stages.append(groups[["scheme", "group", "mantle_share"]].assign(**tags))
    return (
        pd.concat(parts, ignore_index=True),
        pd.DataFrame(totals),
        pd.DataFrame(zones),
        pd.concat(stages, ignore_index=True),
        pd.DataFrame(radii),
    )
