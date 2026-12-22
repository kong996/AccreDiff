"""Offline reference checks. No scientific approvals are inferred from agreement."""

import csv
from hashlib import sha256
from math import fsum, isclose

import yaml

from ..chemistry import KDCalculator
from .core import co_split, domain


def rows(path):
    with path.open(encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def require(ok, label):
    if not ok:
        raise ValueError(f"release check failed: {label}")


def parameters(docs):
    lab = docs / "M1.3_literature_review"
    index = rows(lab / "model_index.csv")
    kd = KDCalculator()
    checked = []
    require(len({x["model_id"] for x in index}) == len(index) == 38, "index")
    for r in index:
        path = lab / r["parameter_file"]
        require(sha256(path.read_bytes()).hexdigest() == r["sha256"], path)
        require(r["approved"] == "false", path)
        if r["element"] not in ("Ni", "Co") or r["reference_id"] != "Fischer2017":
            continue
        data = yaml.safe_load(path.read_bytes())
        el = r["element"]
        i = {"M01": 0, "M02": 1}[r["model_id"][-3:]]
        require(
            data["approved"] is False
            and data["model_id"] == r["model_id"]
            and data["model_version"] == r["version"] == "1.0.0",
            path,
        )
        vals = tuple(data["raw"]["parameters"][k]["value"] for k in "abc")
        require(vals == kd.params[el][i] and data["raw"]["n"] == 2, path)
        checked.append(r["model_id"])
    require(len(checked) == 4, "Ni Co")
    for r in rows(docs / "M1.10_freeze/Co_oracle.csv"):
        p, t, fe, feo, q = (
            float(r[k]) for k in ("P_GPa", "T_K", "Fe_mol", "FeO_mol", "Co_mol")
        )
        try:
            pair, l = co_split(q, p, t, fe, feo, development=True)
        except ValueError:
            require(r["branch"] == "reject" and not domain("Co", p), p)
            continue
        require(
            r["branch"] != "reject"
            and isclose(l, float(r["log10_KD"]), abs_tol=1e-12, rel_tol=0)
            and isclose(pair.mantle, float(r["Co_sil_mol"]), rel_tol=1e-12)
            and isclose(pair.core, float(r["Co_metal_mol"]), rel_tol=1e-12),
            p,
        )
    return checked


def benchmarks(docs):
    base = docs / "M1.9_validation"
    lab = docs / "M1.3_literature_review/benchmarks"
    core, mantle = (
        [
            r
            for r in rows(lab / f"DATA_Rubie2015_02_{phase}.csv")
            if r["planet"] == "Earth"
        ]
        for phase in ("core", "mantle")
    )
    require(len(core) == len(mantle) == 396, "RB03 size")
    for c, m in zip(core, mantle, strict=True):
        require(
            c["source_id"] == "57"
            and all(
                c[k] == m[k] for k in ("source_id", "row", "time_Ma", "mass_Mearth")
            ),
            c["row"],
        )
    f = float(c["CMF_percent"]) / 100
    for r in rows(base / "RB03.csv"):
        el = r["element"]
        a = float(c["V_ppm"]) if el == "V" else float(c[el + "_wt"]) * 1e4
        b = float(m[el + "_ppm"])
        for k, v in zip(
            ("CMF", "core_ppm", "mantle_ppm", "whole_core_over_mantle", "bulk_ppm"),
            (f, a, b, a / b, f * a + (1 - f) * b),
            strict=True,
        ):
            require(isclose(v, float(r[k]), rel_tol=1e-12), el + k)
    kappas = {
        r["element"]: float(r["kappa"])
        for r in rows(docs / "M1.6_provenance/Dauphas2017_reference.csv")
    }
    errors = {}
    for r in rows(base / "D17.csv"):
        n = int(r["N"])
        el = r["element"]
        k = kappas[el]
        w = 1.0
        weights = []
        for j in range(n, 0, -1):
            w *= j / (j + k)
            weights.append(w)
        total = fsum(weights)
        acc = err = 0.0
        for j, w in enumerate(reversed(weights), 1):
            acc += w
            err = max(err, abs(acc / total - (j / n) ** (1 + k)))
        require(
            abs(err - float(r["CDF_max_abs"])) <= 1e-10
            and abs(acc / total - 1) <= 1e-10,
            el,
        )
        errors[f"{el}_{n}"] = err
    return {"RB03_pairs": len(core), "D17_max_CDF_error": errors}
