"""Export paired Ti/Hf attribution and W inventories, never mix experiments."""

import argparse
from pathlib import Path

import pandas as pd

from accrediff.trace_elements import trace_tihfw
from accrediff.trace_elements.provenance import metrics


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--development", action="store_true", required=True)
    parser.add_argument("--goals", nargs="+", type=int, default=[4189])
    parser.add_argument("--output", type=Path, required=True)
    a = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    a.output.mkdir(parents=True, exist_ok=True)
    tables = {
        name: []
        for name in (
            "events",
            "sources",
            "stages",
            "comparisons",
            "checks",
            "zones",
            "batches",
        )
    }
    for goal in a.goals:
        events, sources, stages, comparisons = trace_tihfw(
            root, goal, development=a.development
        )
        for name, df in zip(
            ("events", "sources", "stages", "comparisons"),
            (events, sources, stages, comparisons),
            strict=True,
        ):
            tables[name].append(df)
        for _, data in sources.groupby(
            ["element", "model", "run", "snapshot"], sort=False
        ):
            tags = data.iloc[0][
                [
                    "goal",
                    "element",
                    "model",
                    "run",
                    "snapshot",
                    "status",
                    "apparent_DX",
                    "composition",
                    "simulation",
                ]
            ].to_dict()
            row = dict(**tags, origins=len(data), bulk_mol=data.bulk_mol.sum())
            if tags["element"] != "W":
                for ph in ("core_mol", "mantle_mol"):
                    total = data[ph].sum()
                    row[ph] = total
                    row[ph + "_share_error"] = (
                        (data[ph] - data["reverse_" + ph]).abs().max() / total
                        if total
                        else None
                    )
                row["balance_rel"] = (
                    ((data.core_mol + data.mantle_mol) / data.bulk_mol - 1).abs().max()
                )
            tables["checks"].append(row)
            tables["zones"].append(metrics(data, ["zone"]).assign(**tags))
            if tags["snapshot"] == "end":
                tables["batches"].append(
                    metrics(data, ["join_index", "join_Myr", "x_pre", "x_post"]).assign(
                        **tags
                    )
                )
    for name, parts in tables.items():
        data = (
            pd.DataFrame(parts)
            if name == "checks"
            else pd.concat(parts, ignore_index=True)
        )
        if name == "sources":
            data.to_csv(
                a.output / "sources.csv.gz",
                index=False,
                compression={"method": "gzip", "mtime": 0, "compresslevel": 2},
            )
        else:
            data.to_csv(a.output / (name + ".csv"), index=False)
        print(name, len(data))


if __name__ == "__main__":
    main()
