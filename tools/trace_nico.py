"""Reproduce Stage B outputs from Quickstart, with no fitted parameters."""

import argparse
from pathlib import Path

import pandas as pd

from accrediff.trace_elements import trace_moru, trace_nico
from accrediff.trace_elements.provenance import metrics


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--development", action="store_true", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--goals", type=int, nargs="+", default=[4189])
    parser.add_argument(
        "--mo-ru-mode4",
        action="store_true",
        help="Run Mo diagnostics and Ru whole-body attribution",
    )
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    root = Path(__file__).resolve().parents[1]
    results = {
        name: []
        for name in ("events", "sources", "stages", "zones", "batches", "checks")
    }
    for goal in args.goals:
        if args.mo_ru_mode4:
            events, sources, stages = trace_moru(
                root, goal, development=args.development, ru_mode=4
            )
        else:
            events, sources, stages = trace_nico(
                root, goal, development=args.development
            )
        results["events"].append(events)
        results["sources"].append(sources)
        results["stages"].append(stages)
        for el, frame in sources[sources.snapshot == "end"].groupby("element"):
            tags = {
                "goal": goal,
                "element": el,
                "status": frame.status.iloc[0],
                "composition": frame.composition.iloc[0],
                "simulation": frame.simulation.iloc[0],
            }
            for field in ("experiment_id", "oxygen_floor_history"):
                if field in frame:
                    tags[field] = frame[field].iloc[0]
            for key, by in (
                ("zones", ["zone"]),
                ("batches", ["join_index", "join_Myr", "x_pre", "x_post"]),
            ):
                results[key].append(metrics(frame, by).assign(**tags))
            row = dict(
                **tags,
                origins=frame.origin.nunique(),
                batches=frame.join_index.nunique(),
            )
            if args.mo_ru_mode4:
                row["max_event_source_rel"] = events[el + "_source_rel"].max()
                row["bulk_mol"] = events.iloc[-1][el + "_bulk_mol"]
                row["bulk_ppm"] = events.iloc[-1][el + "_bulk_ppm"]
                row["bulk_share_sum"] = frame.bulk_share.sum(min_count=1)
            elif tags["status"] != "blocked":
                for phase in ("core", "mantle"):
                    name = phase + "_mol"
                    total = events.iloc[-1][el + "_" + name]
                    row[phase + "_share_error"] = (
                        (frame[name] - frame["reverse_" + name]).abs().max() / total
                        if total
                        else None
                    )
                    row[phase + "_rel"] = (
                        abs(frame[name].sum() - total) / total if total else None
                    )
                row["source_rel"] = (
                    (frame.core_mol + frame.mantle_mol - frame.bulk_mol).abs()
                    / frame.bulk_mol.where(frame.bulk_mol > 0)
                ).max()
            results["checks"].append(pd.DataFrame([row]))
    for key, parts in results.items():
        df = pd.concat(parts, ignore_index=True)
        df.to_csv(args.output / (key + ".csv"), index=False)
        print(key, len(df))


if __name__ == "__main__":
    main()
