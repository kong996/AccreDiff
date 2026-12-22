"""Quickstart Ni-Co end-state diagnostics; no implicit Earth/Mars analogue assignment."""

from math import fsum
from pathlib import Path

import pandas as pd

from ..constant import M_EARTH_KG
from .core import CO, NI, check
from .evaluation import (
    Eligibility,
    compare,
    normalize_population,
    references,
    structural,
    verified_table,
)
from .nico_sources import trace_nico
from .provenance import metrics
from .quickstart import endmembers

REQUIRED = ("Ni", "Co")


def history_flags(events, element):
    """Every event is an ancestor of the single final product in a full merger."""
    flags = events.get(element + "_extrapolated")
    if flags is None:
        return ()
    if flags.isna().any() or not pd.api.types.is_bool_dtype(flags):
        raise ValueError("unknown extrapolation status")
    return tuple(events.loc[flags, "key"])


def evaluate_nico(root, goal=4189, *, development=False):
    if development is not True:
        raise PermissionError("comparison only")
    events, sources, _ = trace_nico(root, goal, development=True)
    sources = normalize_population(sources)
    end = events.iloc[-1]
    if end.target != goal or events.approved.any():
        raise ValueError("unexpected development history")
    raw = verified_table(root, "M1.7_coupling/M1.7.2_sources.csv")
    expected = raw[raw.goal == goal].copy()
    expected["mass_kg"] = expected.mass_Mearth * M_EARTH_KG
    docs = Path(root) / "docs/trace_elements"
    members = endmembers(Path(root) / "examples/quickstart/Tables", docs)
    levels = verified_table(root, "M1.8_applicability/eligibility.csv").set_index(
        "element"
    )
    tag = {
        "goal": goal,
        "simulation": end.simulation,
        "composition": end.composition,
        "state_key": end.key,
        "snapshot": "end",
        "model_version": end.model_version,
        "purpose": "comparison_only",
    }
    tag.update(
        run="quickstart-" + str(goal),
        domain_version="M1.5.2",
        model="Ni-native/Co-Fischer2017",
        mass_unit="kg",
        inventory_unit="mol",
    )
    cmf = structural(root, end.CMF).assign(**tag)
    silicate = end.mass_kg * (1 - end.CMF)
    predictions = {}
    policies = {}
    audit = []
    for el, mu in (("Ni", NI), ("Co", CO)):
        frame = sources[(sources.element == el) & (sources.snapshot == "end")]
        status = end[el + "_status"]
        if (
            any(
                not frame[k].eq(v).all()
                for k, v in tag.items()
                if k in frame and k != "model"
            )
            or not frame.status.eq(status).all()
        ):
            raise ValueError("inconsistent population")
        expected["bulk_mol"] = expected.mass_kg * expected.zone.map(
            {z: getattr(b, el.lower()) for z, b in members.items()}
        )
        metrics(frame, expected=expected)
        check(end.mass_kg, fsum(frame.mass_kg), 1e-10)
        check(end[el + "_bulk_mol"], fsum(frame.bulk_mol), 1e-10)
        ppm = None
        if status != "blocked":
            for col in ("core_mol", "mantle_mol"):
                check(end[el + "_" + col], fsum(frame[col]), 1e-10)
            ppm = 1e6 * mu * fsum(frame.mantle_mol) / silicate
            check(end[el + "_ppm"], ppm, 1e-10)
        extra = history_flags(events, el)
        policies[el] = Eligibility(
            levels.at[el, "level"], status, closed=True, extrapolated=extra
        )
        predictions[el] = ppm
        audit.append(
            dict(
                **tag,
                element=el,
                status=status,
                origins=frame.origin.nunique(),
                mass_kg=end.mass_kg,
                silicate_kg=silicate,
                bulk_mol=end[el + "_bulk_mol"],
                replay_ppm=ppm,
                history_reason=frame.reason.iloc[0],
                extrapolated="|".join(extra),
            )
        )
    detail, summary = compare(predictions, policies, references(root), REQUIRED)
    detail = detail.assign(**tag)
    audit = pd.DataFrame(audit)
    models = sources.groupby("element").model.first()
    for table in (detail, audit):
        table["model"] = table.element.map(models)
        table["mode"] = table.element.map(levels["mode"])
        table["parameter_approved"] = False
        table["joint_domain_verified"] = False
    return detail, summary.assign(**tag), cmf, audit
