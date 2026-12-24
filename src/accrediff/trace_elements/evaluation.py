"""C1: independently versioned silicate abundance and structural comparisons."""

from dataclasses import dataclass
from hashlib import sha256
from math import fsum, isfinite, log10, sqrt
from pathlib import Path

import pandas as pd

from .core import positive


@dataclass(frozen=True)
class Eligibility:
    level: str
    status: str
    approved: bool = False
    frozen: bool = False
    joint_domain: bool = False
    comparable: bool = False
    closed: bool = False
    extrapolated: tuple = ()

    def exclusions(self, reference_approved):
        tests = [
            (self.level == "A", "not_level_A"),
            (self.status == "valid", "status_" + self.status),
            (self.approved is True, "model_unapproved"),
            (self.frozen is True, "parameters_unfrozen"),
            (self.joint_domain is True, "domain_unverified"),
            (self.comparable is True, "comparison_only"),
            (self.closed is True, "closure_unverified"),
            (not self.extrapolated, "extrapolated"),
            (reference_approved is True, "reference_unapproved"),
        ]
        return tuple(reason for ok, reason in tests if not ok)


def residual(predicted, reference, kind="estimate"):
    """Return ratio, signed base-ten residual (dex), and comparison status."""
    if predicted is not None:
        positive(predicted)
    if kind == "missing" or reference is None:
        return None, None, "missing_reference"
    positive(reference)
    if not reference:
        raise ValueError("zero reference")
    if kind == "upper_limit":
        return None, None, "upper_limit"
    if kind != "estimate":
        raise ValueError("unrecognized observation")
    if predicted is None:
        return None, None, "missing_prediction"
    if not predicted:
        return 0.0, None, "zero_prediction"
    return predicted / reference, log10(predicted) - log10(reference), "ok"


def log_rmse(values):
    values = tuple(values)
    if not all(map(isfinite, values)):
        raise ValueError("invalid residual")
    return sqrt(fsum(v * v for v in values) / len(values)) if values else None


def cmf_distance(c, lo, hi):
    """Signed distance to a point or closed interval, and both offsets in pp."""
    positive(c, 1 - c, lo, hi - lo, 1 - hi)
    if c == 1:
        raise ValueError("no silicate mass")
    return 100 * (c - min(max(c, lo), hi)), 100 * (c - hi), 100 * (c - lo)


def verified_table(root, relative):
    docs = Path(root) / "docs/trace_elements"
    manifest = pd.read_csv(docs / "M1.10_freeze/baseline.csv").set_index(
        "path_from_trace_elements", verify_integrity=True
    )
    path = docs / relative
    # Keep the historical M1.10 freeze immutable.
    expected = (
        "e81ae58acd4807b700ebbc0298ec75cf5c6e942db922ae7e7bab4ebcc532a3c1"
        if relative == "Quickstart_KE/sources.csv"
        else manifest.at[relative, "sha256"]
    )
    if sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError("baseline mismatch " + relative)
    return pd.read_csv(path, float_precision="round_trip")


COMPOSITIONS = "M1.3_literature_review/compositions/"


def references(root):
    index = verified_table(root, COMPOSITIONS + "reference_sets.csv")
    sets = {}
    for r in index.itertuples():
        rel = COMPOSITIONS + r.set_id[:3] + "/" + r.set_id + ".csv"
        table = verified_table(root, rel).set_index("element", verify_integrity=True)
        if (
            not table.set_id.eq(r.set_id).all()
            or not table.reference_id.eq(r.reference_id).all()
        ):
            raise ValueError("reference identity")
        sets[r.set_id] = (r, table)
    return sets


def structural(root, c):
    tab = verified_table(root, COMPOSITIONS + "CMF.csv").set_index(
        "id", verify_integrity=True
    )
    out = []
    for key in ("Earth_W18", "Mars_layer", "Mars_no_layer"):
        r = tab.loc[key]
        lo, hi = (r.center, r.center) if key == "Earth_W18" else (r.lower, r.upper)
        delta, low, high = cmf_distance(c, lo, hi)
        out.append(
            {
                "scenario": key,
                "planet": r.planet,
                "source": r.source,
                "role": r.role,
                "cmf": c,
                "lower": lo,
                "upper": hi,
                "unc_abs": r.unc_abs,
                "delta_pp": delta,
                "min_pp": low,
                "max_pp": high,
            }
        )
    return pd.DataFrame(out)


def compare(predictions, policies, sets, required):
    """Diagnostics use the available subset. Formal values require all declared elements."""
    if not sets or not required or len(set(required)) != len(required):
        raise ValueError("invalid required set")
    rows = []
    summaries = []
    for key, (r, table) in sets.items():
        tags = {
            "set_id": key,
            "reference_id": r.reference_id,
            "version": r.version,
            "role": r.role,
            "reference_approved": r.approved,
            "required": "|".join(required),
        }
        available = {}
        formal = {}
        for el in required:
            obs = table.loc[el]
            policy = policies[el]
            pred = predictions.get(el)
            if (
                policy.status not in ("development", "valid", "sensitivity")
                or not policy.closed
                or policy.extrapolated
            ):
                pred = None
            ref = None if pd.isna(obs.ppm) else obs.ppm
            ratio, d, status = residual(pred, ref, obs.status)
            reasons = policy.exclusions(r.approved)
            if status != "ok":
                reasons += (status,)
            else:
                available[el] = d
                if not reasons:
                    formal[el] = d
            rows.append(
                dict(
                    **tags,
                    element=el,
                    level=policy.level,
                    status=policy.status,
                    prediction_ppm=pred,
                    reference_ppm=ref,
                    observation=obs.status,
                    ratio=ratio,
                    residual_dex=d,
                    comparison=status,
                    formal_eligible=not reasons,
                    excluded="|".join(reasons),
                    extrapolated="|".join(policy.extrapolated),
                )
            )
        complete = len(formal) == len(required)
        summaries.append(
            dict(
                **tags,
                available="|".join(available),
                diagnostic_n=len(available),
                coverage=len(available) / len(required),
                diagnostic_log_rmse=log_rmse(available.values()),
                formal_n=len(formal),
                formal_log_rmse=log_rmse(formal.values()) if complete else None,
                rankable=complete,
            )
        )
    common = [
        el
        for el in required
        if all(el in row["available"].split("|") for row in summaries)
    ]
    for row in summaries:
        row["common_elements"] = "|".join(common)
        row["common_coverage"] = len(common) / len(required)
        row["common_log_rmse"] = log_rmse(
            item["residual_dex"]
            for item in rows
            if item["set_id"] == row["set_id"] and item["element"] in common
        )
    return pd.DataFrame(rows), pd.DataFrame(summaries)


def normalize_population(frame):
    """Canonical keys for Quickstart source or summary tables, without granting approval."""
    out = frame.copy()
    defaults = {
        "Ni": "Ni-native",
        "Co": "Co-Fischer2017",
        "Mo": "bulk",
        "Ru": "bulk",
        "V": "bulk",
        "Cr": "bulk",
        "W": "bulk",
    }
    if "model" not in out:
        out["model"] = out.element.map(defaults)
    if "snapshot" not in out:
        if "origin" in out:
            raise ValueError("missing source snapshot")
        out["snapshot"] = "end"
    if "run" not in out:
        if out.element.isin(["Ti", "Hf"]).any():
            raise ValueError("missing sensitivity run")
        out["run"] = "quickstart-" + out.goal.astype(str)
    keys = [
        "goal",
        "simulation",
        "composition",
        "snapshot",
        "element",
        "model",
        "run",
        "status",
    ]
    if out[keys].isna().any().any():
        raise ValueError("incomplete comparison keys")
    out["run"] = out.run.astype(str)
    bulk = out.model.eq("bulk")
    if (bulk & ~out.status.isin(["blocked", "bulk_only"])).any():
        raise ValueError("incompatible bulk status")
    if (out.element.isin(["V", "Cr"]) & out.status.eq("blocked") & ~bulk).any():
        raise ValueError("invalid blocked model")
    return out
