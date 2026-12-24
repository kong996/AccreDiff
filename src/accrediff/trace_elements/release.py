"""Installed trace entry point. Inventory accounting never loads candidate models."""

import argparse
import json
from contextlib import contextmanager
from hashlib import sha256
from io import BytesIO
from math import fsum
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import pandas as pd

from . import (
    evaluate_mo_case,
    evaluate_moru,
    evaluate_nico,
    evaluate_tihfw,
    evaluate_vcr,
    evaluate_w_case,
    lab_coverage,
)
from .core import check, positive
from .evaluation import Eligibility, compare, references, structural
from .release_checks import benchmarks, parameters, require, rows

PIN = "de399b44039f96afdcf1638cb20315e4b20bec87803f49236f146db514271bd7"
BATCHES = {
    "Ni_Co": (evaluate_nico, ("residuals", "scores", "cmf", "audit")),
    "Mo_Ru": (evaluate_moru, ("bulk", "silicate", "coverage", "supply")),
    "Ti_Hf_W": (evaluate_tihfw, ("silicate", "scores", "constraints", "bulk")),
    "V_Cr": (
        evaluate_vcr,
        ("bulk", "silicate", "scores", "constraints", "coverage", "subtrees"),
    ),
}


@contextmanager
def snapshot():
    data = Path(__file__).with_name("quickstart.zip").read_bytes()
    require(sha256(data).hexdigest() == PIN, "snapshot digest")
    with TemporaryDirectory() as tmp, ZipFile(BytesIO(data)) as archive:
        archive.extractall(tmp)
        yield Path(tmp)


def inventory(path):
    """One terminal body, disjoint sources with externally supplied phase masses."""
    records = rows(path)
    require(bool(records), "empty inventory")
    seen = set()
    sums = {}
    for r in records:
        el = r["element"]
        source = (r["source"] or "").strip()
        key = el, source
        require(
            source
            and key not in seen
            and el in ["Ni", "Co", "Mo", "Ru", "Ti", "Hf", "W", "V", "Cr"],
            "source or element",
        )
        seen.add(key)
        bulk, core, mantle = (float(r[k]) for k in ("bulk_kg", "core_kg", "mantle_kg"))
        positive(core, mantle)
        check(bulk, core + mantle)
        sums.setdefault(el, []).append((source, bulk, core, mantle))
    result = {}
    for el, parts in sums.items():
        b, c, m = (fsum(x[i] for x in parts) for i in (1, 2, 3))
        check(b, c + m)
        result[el] = {
            "bulk_kg": b,
            "core_kg": c,
            "mantle_kg": m,
            "mantle_share": {s: v / m if m else None for s, _, _, v in parts},
        }
    return result


def export(root, batch, goals, output, *, development=False, ru_mode=None):
    if development is not True:
        raise PermissionError(
            "No approved partition models. Scientific prediction disabled."
        )
    require(goals and len(goals) == len(set(goals)), "goals")
    fn, names = BATCHES[batch]
    options = {}
    if batch == "Mo_Ru":
        require(ru_mode == 4, "explicit Ru mode 4")
        options["ru_mode"] = 4
    tables = [fn(root, g, development=True, **options) for g in goals]
    output.mkdir(parents=True, exist_ok=True)
    if batch in ("Mo_Ru", "Ti_Hf_W"):
        case = json.loads(
            (
                root / "docs/trace_elements" / ("Stage_C_" + batch) / "fixture.json"
            ).read_text()
        )
        for key in ("history", "leaves"):
            case[key] = pd.DataFrame(case[key])
        test, name = (
            (evaluate_mo_case, "synthetic_mo")
            if batch == "Mo_Ru"
            else (evaluate_w_case, "synthetic_W")
        )
        pd.DataFrame([test(**case, development=True)]).to_csv(
            output / (name + ".csv"), index=False
        )
    if batch == "V_Cr":
        lab_coverage(root).to_csv(output / "laboratory.csv", index=False)
    for key, parts in zip(names, zip(*tables, strict=True), strict=True):
        pd.DataFrame.from_records(
            row for part in parts for row in part.to_dict("records")
        ).to_csv(output / (key + ".csv"), index=False)


def evaluate_inventory(root, path, mass, cmf):
    """Compare supplied terminal Ni/Co without invoking a partition model."""
    positive(mass, cmf)
    require(mass > 0 and cmf < 1, "mass or CMF")
    data = inventory(path)
    require(
        set(data) == {"Ni", "Co"}
        and data["Ni"]["mantle_share"].keys() == data["Co"]["mantle_share"].keys(),
        "paired Ni Co sources",
    )
    sil = mass * (1 - cmf)
    require(
        sil > 0
        and fsum(r["mantle_kg"] for r in data.values()) <= sil
        and fsum(r["core_kg"] for r in data.values()) <= mass * cmf,
        "phase capacity",
    )
    ppm = {el: r["mantle_kg"] / sil * 1e6 for el, r in data.items()}
    policy = {el: Eligibility("pending", "valid", closed=True) for el in data}
    residuals, scores = compare(ppm, policy, references(root), ["Ni", "Co"])
    result = {
        "purpose": "external_inventory_comparison_only",
        "mass_kg": mass,
        "cmf": cmf,
        "snapshot": PIN,
        "rankable": False,
        "elements": data,
    }
    for name, table in (
        ("residuals", residuals),
        ("scores", scores),
        ("structure", structural(root, cmf)),
    ):
        result[name] = json.loads(table.to_json(orient="records", double_precision=15))
    return result


def export_cli(batch, root, argv=None):
    """Shared arguments for the four repository evaluation scripts."""
    parser = argparse.ArgumentParser(description=f"{batch} development diagnostics")
    parser.add_argument("--development", action="store_true", required=True)
    parser.add_argument("--goals", type=int, nargs="+", default=[4189])
    parser.add_argument("--output", type=Path, required=True)
    if batch == "Mo_Ru":
        parser.add_argument("--ru-mode", type=int, choices=(4,), required=True)
    args = parser.parse_args(argv)
    if len(set(args.goals)) != len(args.goals):
        parser.error("duplicate goal")
    export(root, batch, **vars(args))


def main(argv=None):
    parser = argparse.ArgumentParser()
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("inventory").add_argument("csv", type=Path)
    evaluate = commands.add_parser("evaluate")
    evaluate.add_argument("csv", type=Path)
    evaluate.add_argument("--mass-kg", type=float, required=True)
    evaluate.add_argument("--cmf", type=float, required=True)
    commands.add_parser("audit")
    replay = commands.add_parser("replay")
    replay.add_argument("--development", action="store_true", required=True)
    replay.add_argument("--ru-mode", type=int, required=True, choices=(4,))
    replay.add_argument("--output", type=Path, required=True)
    try:
        if __debug__ is False:
            raise ValueError("optimized Python unsupported")
        if (args := parser.parse_args(argv)).command == "inventory":
            report = {"purpose": "supplied_inventory", "elements": inventory(args.csv)}
        elif args.command == "evaluate":
            with snapshot() as root:
                report = evaluate_inventory(root, args.csv, args.mass_kg, args.cmf)
        else:
            with snapshot() as root:
                docs = root / "docs/trace_elements"
                report = {
                    "snapshot": PIN,
                    "checked": parameters(docs),
                    "approved": [],
                    "rankable": False,
                    **benchmarks(docs),
                }
                if args.command == "replay":
                    require(not args.output.exists(), "output must be new")
                    for batch in BATCHES:
                        export(
                            root,
                            batch,
                            [4189, 2768, 4755],
                            args.output / batch,
                            development=args.development,
                            ru_mode=args.ru_mode,
                        )
                    manifest = rows(docs / "Stage_C_acceptance/replay.csv")
                    for row in manifest:
                        path = args.output / row["batch"] / row["file"]
                        require(
                            sha256(path.read_bytes()).hexdigest() == row["sha256"], path
                        )
                    report.update(purpose="development", verified_tables=len(manifest))
                    (args.output / "verified.json").write_text(
                        json.dumps(report, indent=2)
                    )
        print(json.dumps(report, allow_nan=False))
    except (KeyError, TypeError, ValueError, OSError, ArithmeticError) as exc:
        parser.error(str(exc))
