import json
from math import log10
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from accrediff.constant import Elements
from accrediff.trace_elements import evaluate_tihfw, evaluate_w_case, replay_tihfw
from accrediff.trace_elements.tihfw_evaluation import required_w

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "docs/trace_elements"


@pytest.mark.parametrize("goal,n", [(4189, 29), (2768, 15), (4755, 15)])
def test_real(goal, n):
    d, s, h, b = evaluate_tihfw(ROOT, goal, development=True)
    assert len(d) == 12 * n and len(s) == 4 * n and len(b) == 8
    assert s.diagnostic_n.eq(2).all() and s.available.eq("Ti|Hf").all()
    assert (
        not s.rankable.any()
        and s[["joint_log_rmse", "formal_log_rmse"]].isna().all().all()
    )
    assert not d.formal_eligible.any()
    w = d[d.element == "W"]
    assert w[["prediction_ppm", "residual_dex", "delta_vs_D0_dex"]].isna().all().all()
    assert w.phase_reason.str.contains("missing_Na2O").all()
    assert set(h.changed) == {"none", "Hf"}
    assert h[["ratio_prediction", "residual_dex"]].isna().all().all()
    assert len(h) == (52 if goal == 4189 else 28)
    assert ("scaled" in set(d.model)) == (goal == 4189)
    oracle = pd.read_csv(
        DOC / "Stage_B_Ti_Hf_W/checks.csv", float_precision="round_trip"
    )
    oracle = oracle[(oracle.goal == goal) & (oracle.snapshot == "end")].set_index(
        ["element", "model", "run"]
    )
    inputs = pd.read_csv(
        DOC / "Quickstart_KE/sources.csv", float_precision="round_trip"
    ).query("goal==@goal")
    abundances = (
        pd.read_csv(DOC / "M1.4_mass_budget/M1.4.14_elements.csv")
        .query("profile=='quickstart'")
        .set_index("zone")
    )
    from accrediff.constant import M_EARTH_KG

    d0 = {
        el: (inputs.mass_Mearth * inputs.zone.map(abundances[el])).sum()
        * M_EARTH_KG
        / Elements[el]
        for el in ("Ti", "Hf")
    }
    history, reports = replay_tihfw(ROOT, goal, development=True)
    current = reports[reports.snapshot == "end"].set_index(
        ["element", "comparison", "run"]
    )
    for el in ["Ti", "Hf"]:
        rows = d[d.element == el]
        base = rows[rows.model == "D0"].set_index("set_id")
        for r in rows.itertuples():
            assert (
                abs(log10(r.prediction_ppm / r.reference_ppm) - r.residual_dex) < 1e-12
            )
            assert (
                abs(
                    r.residual_dex
                    - base.at[r.set_id, "residual_dex"]
                    - r.delta_vs_D0_dex
                )
                < 1e-12
            )
            if r.changed != el:
                assert r.delta_vs_D0_dex == 0
            else:
                ratio = (
                    current.at[(el, "D0_vs_finite_" + r.model, r.run), "reference_mol"]
                    / d0[el]
                )
                assert abs(log10(ratio) - r.delta_vs_D0_dex) < 1e-12
    for r in h.itertuples():
        assert r.Hf_silicate_ppm / r.required_W_silicate_ppm == pytest.approx(
            r.reference_mass_ratio, rel=1e-12
        )
        assert r.required_W_retention * r.W_bulk_ppm == pytest.approx(
            r.required_W_silicate_ppm * (1 - r.cmf), rel=1e-12
        )
    for _, group in b.groupby("planet"):
        tab = group.set_index("quantity")
        for col in ("prediction", "reference"):
            assert (
                abs(tab.at["Hf", col] / tab.at["W", col] - tab.at["Hf/W", col]) < 1e-12
            )
    if goal == 4189:
        base = s[s.model == "D0"].set_index("set_id")
        # KE precision changes the source weights. The major-element solution
        # changes the mantle mass denominator, so check both histories.
        old = pd.read_csv(
            DOC / "Stage_A_Ti_Hf_W/4189_events.csv", float_precision="round_trip"
        )
        refs = d[(d.model == "D0") & (d.set_id == "BSE_PO14")].set_index("element")

        def rmse(end, historical=False):
            sil_kg = end.mass_kg * (1 - end.CMF)
            errors = []
            for el in ("Ti", "Hf"):
                mass_g = (
                    oracle.at[(el, "D0", "D0"), "mantle_mol"] if historical else d0[el]
                ) * Elements[el]
                errors.append(
                    log10(mass_g * 1000 / sil_kg / refs.at[el, "reference_ppm"])
                )
            return np.sqrt(np.mean(np.square(errors)))

        assert rmse(old.iloc[-1], historical=True) == pytest.approx(
            0.12751151531790403, abs=1e-12
        )
        assert base.at["BSE_PO14", "diagnostic_log_rmse"] == pytest.approx(
            rmse(history.iloc[-1]), abs=1e-12
        )
        x = s[(s.model == "scaled") & (s.run == "X7")].set_index("set_id")
        assert (
            x.at["BSM_T13", "delta_rmse_vs_D0"]
            < 0
            < x.at["BSE_PO14", "delta_rmse_vs_D0"]
        )
        assert not x.within_budget.any()
        assert (
            abs(
                h[h.model == "D0"]
                .set_index("set_id")
                .at["BSE_PO14", "required_W_retention"]
                - 0.040832278900665445
            )
            < 1e-12
        )


def test_no_implicit_run():
    with pytest.raises(PermissionError):
        evaluate_tihfw(ROOT)


@pytest.mark.parametrize(
    "args",
    [(0, 1, 1, 0.2), (1, 0, 1, 0.2), (1, 1, 0, 0.2), (1, 1, 1, 1), (1, 1, 1, -0.1)],
)
def test_impossible_denominator(args):
    with pytest.raises(ValueError):
        required_w(*args)


def test_no_clipping():
    assert required_w(4, 1, 1, 0.25) == (4, 3)


@pytest.mark.parametrize(
    "case", ["good", "oxygen", "missing", "active_C", "duplicate", "permission"]
)
def test_w(case):
    args = json.loads((DOC / "Stage_C_Ti_Hf_W/fixture.json").read_text())
    for k in ("history", "leaves"):
        args[k] = pd.DataFrame(args[k])
    if case == "oxygen":
        args["leaves"]["oxygen_mol"] = 0
    if case == "missing":
        del args["conditions"]["e"]["oxide_wt"]["Na2O"]
    if case == "active_C":
        args["conditions"]["d"]["metal"]["C"] = 0.001
    if case == "duplicate":
        args["leaves"].loc[1, "zone"] = "EF"
    if case != "good":
        with pytest.raises(PermissionError if case == "permission" else ValueError):
            evaluate_w_case(**args, development=case != "permission")
        return
    result = evaluate_w_case(**args, development=True)
    ref = pd.read_csv(
        DOC / "Stage_B_Ti_Hf_W/synthetic_W_sources.csv", float_precision="round_trip"
    )
    assert result["valence"] == 6 and not result["formal_eligible"]
    assert result["max_residual_dex"] <= 1e-10
    for phase in ("core_mol", "mantle_mol"):
        np.testing.assert_allclose(result[phase], ref[phase].sum(), rtol=1e-12, atol=0)
        assert result[phase + "_share_error"] < 1e-10
    assert abs(result["oxygen_error_mol"]) < 1e-18
    assert "prediction_ppm" not in result
