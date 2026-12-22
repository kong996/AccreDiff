"""Run from the project root after replaying the four Stage C commands."""

import csv
import hashlib
import math
from pathlib import Path

out = Path(__file__).resolve().parent
docs = out.parent
cache = Path(".cache/ca")
lab = docs / "M1.3_literature_review"


def read(path):
    with path.open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


if not __debug__:
    raise RuntimeError("Run without -O")
baseline = read(docs / "M1.10_freeze/baseline.csv")
models = read(lab / "model_index.csv")
for row in baseline:
    path = docs / row["path_from_trace_elements"]
    assert digest(path) == row["sha256"], path
for row in models:
    assert digest(lab / row["parameter_file"]) == row["sha256"]
    assert row["approved"].lower() == "false"
print("baseline, models", len(baseline), len(models))
records = {}
scores = []
files = []
for batch in ("Ni_Co", "Mo_Ru", "Ti_Hf_W", "V_Cr"):
    folder = cache / batch
    for p in sorted(folder.glob("*.csv")):
        orig = docs / ("Stage_C_" + batch) / p.name
        assert digest(p) == digest(orig), p
        files.append((batch, p.name, digest(p)))
    rows = read(folder / ("residuals.csv" if batch == "Ni_Co" else "silicate.csv"))
    groups = {}
    for r in rows:
        assert r["formal_eligible"] == r["reference_approved"] == "False"
        key = (
            r["goal"],
            r["set_id"],
            (r["model"], r["run"], r["changed"]) if batch == "Ti_Hf_W" else "",
        )
        vals = groups.setdefault(key, [])
        if r["residual_dex"]:
            v = math.log10(float(r["prediction_ppm"]) / float(r["reference_ppm"]))
            assert abs(v - float(r["residual_dex"])) < 1e-12
            vals.append(v)
        if batch == "Ti_Hf_W" and r["model"] != "D0":
            continue
        k = key[:2] + (r["element"],)
        data = [
            r[x]
            for x in (
                "simulation",
                "composition",
                "state_key",
                "snapshot",
                "status",
                "prediction_ppm",
                "reference_ppm",
                "residual_dex",
            )
        ]
        assert records.setdefault(k, data) == data, k
    for s in read(folder / ("coverage.csv" if batch == "Mo_Ru" else "scores.csv")):
        assert (
            s["formal_n"] == "0"
            and not s["formal_log_rmse"]
            and s["rankable"] == "False"
        )
        vals = groups.pop(
            (
                s["goal"],
                s["set_id"],
                (s["model"], s["run"], s["changed"]) if batch == "Ti_Hf_W" else "",
            )
        )
        value = s["subset_log_rmse" if batch == "Mo_Ru" else "diagnostic_log_rmse"]
        assert len(vals) == int(s["diagnostic_n"]), (batch, s, vals)
        if vals:
            assert (
                abs(float(value) - math.sqrt(sum(v * v for v in vals) / len(vals)))
                < 1e-12
            )
        else:
            assert not value
        scores.append(s)
    assert not groups
assert (len(files), len(records), len(scores)) == (21, 108, 272)
for goal in ("4189", "2768", "4755"):
    states = {tuple(v[:4]) for k, v in records.items() if k[0] == goal}
    assert len(states) == 1
    print(
        goal,
        [(k[2], v[4], v[5]) for k, v in records.items() if k[:2] == (goal, "BSE_PO14")],
    )
for name, header, rows in [
    (
        "matrix",
        "goal,set_id,element,simulation,composition,state_key,snapshot,status,prediction_ppm,reference_ppm,residual_dex",
        [list(k) + v for k, v in sorted(records.items())],
    ),
    ("replay", "batch,file,sha256", files),
]:
    with (out / (name + ".csv")).open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header.split(","))
        writer.writerows(rows)
