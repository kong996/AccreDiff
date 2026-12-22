"""Stage B V/Cr Quickstart coverage, source inventories and local sensitivities."""

import argparse
from pathlib import Path

import pandas as pd

from accrediff.trace_elements import trace_vcr
from accrediff.trace_elements.provenance import metrics


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--development", action="store_true", required=True)
    parser.add_argument("--goals", type=int, nargs="+", default=[4189])
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    root = Path(__file__).resolve().parents[1]
    names = ("events", "sources", "stages", "phases", "redox")
    tables = {
        k: [] for k in (*names, "zones", "batches", "coverage", "checks", "phase_zones")
    }
    for goal in args.goals:
        result = trace_vcr(root, goal, development=args.development)
        for k, df in zip(names, result, strict=True):
            tables[k].append(df)
        events, sources, _, phases, _ = result
        for el, frame in sources[sources.snapshot == "end"].groupby("element"):
            tags = frame.iloc[0][
                [
                    "goal",
                    "element",
                    "status",
                    "reason",
                    "composition",
                    "simulation",
                    "effective_n",
                ]
            ].to_dict()
            for key, by in (
                ("zones", ["zone"]),
                ("batches", ["join_index", "join_Myr", "x_pre", "x_post"]),
                ("coverage", ["coverage", el + "_initial_branch"]),
            ):
                agg = metrics(frame, by).rename(
                    columns={el + "_initial_branch": "initial_branch"}
                )
                tables[key].append(agg.assign(**tags))
            row = dict(
                **tags,
                origins=len(frame),
                batches=frame.join_index.nunique(),
                bulk_ppm=events.iloc[-1][el + "_bulk_ppm"],
                max_event_source_rel=events[el + "_source_rel"].max(),
                states=len(events),
                continuous=events.status.eq("development_only").sum(),
                initial_outside_share=frame.loc[
                    frame.coverage == "initial_pressure", "bulk_share"
                ].sum(),
            )
            part = phases[phases.element == el]
            row["max_source_rel"] = (
                ((part.core_mol + part.mantle_mol) / part.bulk_mol - 1).abs().max()
            )
            for phase in ("core", "mantle"):
                col = phase + "_mol"
                total = part.groupby(["state_key", "model"])[col].transform("sum")
                row[phase + "_share_error"] = (
                    (part[col] - part["reverse_" + col]).abs() / total
                ).max()
            tables["checks"].append(row)
        by = ["goal", "element", "state_key", "model", "branch", "zone"]
        tables["phase_zones"].append(
            phases.groupby(by, as_index=False)[
                [
                    "mass_share",
                    "bulk_share",
                    "core_share",
                    "mantle_share",
                    "mantle_share_delta_minus1",
                    "mantle_share_delta_plus1",
                ]
            ].sum(min_count=1)
        )
    for name, parts in tables.items():
        frame = (
            pd.DataFrame(parts)
            if name == "checks"
            else pd.concat(parts, ignore_index=True)
        )
        frame.to_csv(args.output / (name + ".csv"), index=False)
        print(name, len(frame))


if __name__ == "__main__":
    main()
