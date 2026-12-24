"""Export the three Stage A development histories and their reproducibility manifest."""

import argparse
import csv
from hashlib import sha256
from math import fsum
from pathlib import Path

import pandas as pd

import accrediff
from accrediff.trace_elements import replay, replay_moru, replay_tihfw
from accrediff.trace_elements.quickstart import GOALS
from accrediff.trace_elements.vcr_history import laboratory, replay_vcr

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "docs/trace_elements"


def manifest(moru=False, tihfw=False, vcr=False):
    if Path(accrediff.__file__).resolve().parent != ROOT / "src/accrediff":
        raise RuntimeError("Use the checkout's editable installation")
    tables = ROOT / "examples/quickstart/Tables"
    paths = [
        tables / x
        for x in (
            "03_embryo_bulk_composition.csv",
            "05_impact_events.xlsx",
            "06_differentiation.xlsx",
            "Meteorites_composition.csv",
        )
    ]
    paths += list((ROOT / "src/accrediff/trace_elements").glob("*.py"))
    paths += [
        ROOT / "src/accrediff" / x
        for x in (
            "chemistry.py",
            "constant.py",
            "differentiation.py",
            "strict_equilibrium.py",
            "strict_quickstart.py",
        )
    ]
    paths += [
        Path(__file__).resolve(),
        ROOT / "tests/test_trace_nico.py",
        DOC / "M1.10_freeze/Co_oracle.csv",
    ]
    with (DOC / "M1.10_freeze/baseline.csv").open() as f:
        frozen = {
            DOC / r["path_from_trace_elements"]: r["sha256"] for r in csv.DictReader(f)
        }
    paths += [
        DOC / k
        for k in (
            "M1.4_mass_budget/M1.4.14_elements.csv",
            "M1.4_mass_budget/M1.4.14_budget.csv",
            "M1.7_coupling/M1.7.2_sources.csv",
            "M1.7_coupling/M1.7.1_events.csv",
            "M1.7_coupling/M1.7.5_snapshots.csv",
            "M1.7_coupling/M1.7.2_initial.csv",
            "M1.7_coupling/M1.7.3_events.csv",
            "M1.3_literature_review/parameters/Co_Fischer2017_M01.yaml",
            "M1.3_literature_review/parameters/Co_Fischer2017_M02.yaml",
        )
    ]
    if moru:
        paths.extend(
            [
                ROOT / "tests/test_trace_moru.py",
                ROOT / "src/accrediff/differentiation_sulfur.py",
            ]
        )
        paths.extend(
            DOC / "M1.3_literature_review" / k
            for k in (
                "parameters/Mo_Huang2021_M01.yaml",
                "parameters/Mo_Jennings2021_M01.yaml",
                "assessments/Mo_Huang2021_S3.csv",
                "assessments/Mo_Jennings2021_T4.csv",
            )
        )
    if tihfw:
        paths.extend(
            [
                ROOT / "tests/test_trace_tihfw.py",
                ROOT / "src/accrediff/differentiation_sulfur.py",
            ]
        )
        paths.extend(
            DOC / k
            for k in (
                "M1.7_coupling/M1.7.5_batches.csv",
                "M1.7_coupling/M1.7.6_reverse.csv",
            )
        )
        paths.extend(
            DOC / "M1.3_literature_review" / k
            for k in (
                "assessments/TiHf_S4.csv",
                "assessments/W_Huang2021_S4.csv",
                "assessments/W_Jennings2021_T4.csv",
                "parameters/W_Huang2021_M01.yaml",
                "parameters/W_Jennings2021_M01.yaml",
            )
        )
    if vcr:
        paths.extend(
            DOC / "M1.7_coupling" / x
            for x in ("M1.7.5_batches.csv", "M1.7.6_reverse.csv")
        )
        paths.extend(
            [
                ROOT / "tests/test_trace_vcr.py",
                DOC / "Stage_A_V_Cr/A3_components.csv",
                DOC / "M1.8_applicability/pressure.csv",
            ]
        )
        paths.extend(
            DOC / "M1.3_literature_review/assessments" / k
            for k in ("VCr_A3.csv", "Fischer2017_S2.csv", "Fischer2017_S4.csv")
        )
        paths.extend(
            DOC / "M1.3_literature_review/parameters" / f"{el}_Fischer2017_M0{i}.yaml"
            for el in ("V", "Cr")
            for i in (1, 2)
        )
    for path in sorted(paths):
        digest = sha256(path.read_bytes()).hexdigest()
        if path in frozen and frozen[path] != digest:
            raise ValueError(f"Design baseline drift: {path}")
        yield str(path.relative_to(ROOT)), digest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--development",
        action="store_true",
        required=True,
        help="Use candidate coefficients for validation only",
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--ti-hf-w",
        action="store_true",
        help="Ti/Hf paired stress cases and W metal diagnostics",
    )
    mode.add_argument(
        "--mo-ru-mode4",
        action="store_true",
        help="Export Mo diagnostics and Ru Mode 4 whole-body inventories",
    )
    mode.add_argument(
        "--v-cr",
        action="store_true",
        help="Pressure-screened V/Cr exchange and coverage",
    )
    args = parser.parse_args()
    inputs = pd.DataFrame(
        manifest(args.mo_ru_mode4, args.ti_hf_w, args.v_cr), columns=["path", "sha256"]
    )
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    summary = []
    if args.v_cr:
        laboratory(ROOT).to_csv(out / "A3_replay.csv", index=False)
    for goal in GOALS:
        if args.v_cr:
            h, leaves = replay_vcr(ROOT, goal, development=args.development)
            h.to_csv(out / f"{goal}_events.csv", index=False)
            leaves.to_csv(out / f"{goal}_sources.csv", index=False)
            last = h.iloc[-1]
            record = {
                "goal": goal,
                "scope": "development_only",
                "states": len(h),
                "sources": len(leaves),
                "paired": h.status.eq("development_only").sum(),
                "terminal_status": last.status,
            }
            for k in ("V", "Cr"):
                for branch in ("below", "M01", "gap", "M02", "above"):
                    record[f"{k}_{branch}"] = h[k + "_branch"].eq(branch).sum()
                record[k + "_bulk_ppm"] = last[k + "_bulk_ppm"]
                record[k + "_initial_outside_share"] = fsum(
                    leaves.loc[
                        ~leaves[k + "_initial_branch"].isin(["M01", "M02"]),
                        k + "_bulk_share",
                    ]
                )
                record[k + "_max_KD_delta"] = h[k + "_KD_delta"].max()
            summary.append(record)
            continue
        if args.ti_hf_w:
            history, comparison = replay_tihfw(ROOT, goal, development=args.development)
            history.to_csv(out / f"{goal}_events.csv", index=False)
            comparison.to_csv(out / f"{goal}_comparisons.csv", index=False)
            last = history.iloc[-1]
            record = {
                "goal": goal,
                "scope": "stress_only",
                "states": len(history),
                "model": last.model,
                "W_phase": "blocked",
                "W_bulk_ppm": last.W_bulk_ppm,
                "activity_rows": history.W_delta_logKD.count(),
                "delta_median": history.W_delta_logKD.median(),
                "max_balance": history.max_balance.max(),
            }
            for el in ("Ti", "Hf"):
                record[el + "_D0_ppm"] = last[el + "_D0_ppm"]
                rows = comparison[
                    (comparison.element == el)
                    & comparison.comparison.str.startswith("D0_vs")
                ]
                record[el + "_pass_cases"] = (
                    rows.groupby("run").within_budget.all().sum()
                )
                record[el + "_total_cases"] = rows.run.nunique()
            summary.append(record)
            continue
        if args.mo_ru_mode4:
            history, leaves = replay_moru(
                ROOT, goal, development=args.development, ru_mode=4
            )
            history.to_csv(out / f"{goal}_events.csv", index=False)
            leaves.to_csv(out / f"{goal}_sources.csv", index=False)
            last = history.iloc[-1]
            delta = history.delta_logKD_dilute
            record = {
                "goal": goal,
                "profile": "quickstart",
                "scope": "development_only",
                "Mo_phase": "blocked",
                "Ru_mode": 4,
                "sources": len(leaves),
                "states": len(history),
                "XFe_rejections": (history.X_Fe <= 0.75).sum(),
                "activity_rows": delta.count(),
                "delta_min": delta.min(),
                "delta_median": delta.median(),
                "delta_max": delta.max(),
            }
            for el in ("Mo", "Ru"):
                total = last[el + "_bulk_mol"]
                record[el + "_bulk_mol"] = total
                record[el + "_bulk_ppm"] = last[el + "_bulk_ppm"]
                record[el + "_max_balance"] = history[el + "_balance_rel"].max()
                record[el + "_history_rel"] = (
                    abs(total - fsum(leaves[el + "_mol"])) / total if total else 0.0
                )
            summary.append(record)
            continue
        state, history = replay(ROOT, goal, development=args.development)
        history.to_csv(out / f"{goal}.csv", index=False)
        end = history.iloc[-1]
        summary.append(
            {
                "goal": goal,
                "profile": "quickstart",
                "scope": "development_only",
                "model": "Co_Fischer2017_M01/M02 v1.0.0",
                "initial": (history.kind == "initial").sum(),
                "impacts": (history.kind != "initial").sum(),
                "last_impact_Myr": end.time_Myr,
                "end_Myr": 98.56262833675565,
                "mass_kg": end.mass_kg,
                "CMF": end.CMF,
                "Ni_status": end.Ni_status,
                "Co_status": end.Co_status,
                "Ni_native_replay_ppm": end.Ni_ppm,
                "Co_ppm": end.Co_ppm,
                "Ni_outside": (~history.Ni_pressure_ok).sum(),
                "Co_outside": (~history.Co_pressure_ok).sum(),
                "Co_blocked": (history.Co_status == "blocked").sum(),
                "Ni_max_balance": history.Ni_balance_rel.max(),
                "Co_max_balance": history.Co_balance_rel.max(),
                "max_06": history.delta06.max(),
                "Ni_history": abs(state.ni.total / state.budget.ni - 1),
                "Co_history": abs(state.co.total / state.budget.co - 1)
                if state.co
                else None,
                "max_abs_Ni_map_delta": history.Ni_map_delta.abs().max(),
                "Ni_map_delta": end.Ni_map_delta,
                "causes": state.blocked,
            }
        )
    inputs.to_csv(out / "manifest.csv", index=False)
    pd.DataFrame(summary).to_csv(out / "summary.csv", index=False)


if __name__ == "__main__":
    main()
