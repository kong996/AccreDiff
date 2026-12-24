"""Certified silicate pool, independent stoichiometry and ancestry checks."""

from math import nextafter

import pandas as pd
import pytest

from accrediff.trace_elements.core import Pair
from accrediff.trace_elements.quickstart import CORE, MANTLE
from accrediff.trace_elements.vanadium_chromium import merge_silicate
from accrediff.trace_elements.vcr_evaluation import _local
from accrediff.trace_elements.vcr_history import Node, advance
from accrediff.trace_elements.vcr_sources import _subtrees


def row():
    return dict(
        key="single",
        target=1,
        impactor=2,
        kind="small",
        time_Myr=1,
        P_GPa=10,
        T_K=2200,
        mass_kg=10,
        u=0.25,
        v=0.75,
        phase="silicate_only",
        Co_p=0,
        major_kg=8,
        Ni_bulk_mol=0,
        Ni_core_mol=0,
        non_Ni_core_fraction=0.25,
        U_kg=1,
        V_kg=1,
        sulfur_kg=0,
        **{"local_" + k: float(k in MANTLE) for k in CORE + MANTLE},
    )


def parents():
    def node(v, cr, oxygen):
        paths = {label: ({"V": v, "Cr": cr}, oxygen) for label in ("base", "S3")}
        return Node({"V": v.total, "Cr": cr.total}, (1, 3), 0, paths, ())

    return node(Pair(2, 4), Pair(1, 5), 4), node(Pair(4, 6), Pair(8, 2), 14)


def test_oxidize_participating_core_only():
    node, info = advance(row(), None, parents(), None)
    assert not node.causes and info["status"] == "development_only"
    for model in ("base", "S3"):
        phases, oxygen = node.paths[model]
        assert phases == {"V": Pair(5, 11), "Cr": Pair(7, 9)}
        assert oxygen == 14.5 and info[model + "_net_O_mol"] == 3.5
        assert info[model + "_IW_X"] is None and info[model + "_evaluations"] == 0
        for el in ("V", "Cr"):
            name = model + "_" + el
            assert info[name + "_logKD"] is None
            assert info[name + "_p"] == 0 and info[name + "_sil_fraction"] == 1


def test_oxygen_and_phase_guards():
    left, right = [p.paths["base"][0] for p in parents()]
    args = {"u": 0.25, "v": 0, "phase": "silicate_only", "free_o": 3.5}
    with pytest.raises(PermissionError):
        merge_silicate(left, right, **args)
    assert merge_silicate(left, right, development=True, **args)[1] == 0
    for change in ({"phase": "two_phase"}, {"free_o": nextafter(3.5, 0)}, {"u": 1.1}):
        with pytest.raises(ValueError):
            merge_silicate(left, right, development=True, **(args | change))
    with pytest.raises(ValueError, match="inconsistent native phase"):
        advance(row() | {"local_Fe": 1e-25}, None, parents(), None)
    a, b = parents()
    b.paths["base"] = (right, 13)
    with pytest.raises(ValueError, match="inventory mismatch"):
        advance(row(), None, (a, b), None)


@pytest.mark.parametrize("case", ["pressure", "missing", "Co", "Co_gap"])
def test_blocked_parent_or_dependency(case):
    a, b = parents()
    r = row()
    if case == "pressure":
        a.causes = ("init-1:V:below",)
    elif case == "missing":
        del b.paths["S3"]
    elif case == "Co_gap":
        r["P_GPa"] = 4.0
    else:
        r["Co_p"] = None
    node, info = advance(r, None, (a, b), None)
    assert info["status"] == "blocked" and not node.paths
    assert node.bulk == {"V": 16, "Cr": 16}
    if case == "pressure":
        assert info["first_cause"] == "init-1:V:below"


@pytest.mark.parametrize("pressure", [3.25, 10.0])
def test_initial_single_sources_skip_redox(pressure):
    r = row() | {
        "kind": "initial",
        "u": 1,
        "v": 0,
        "impactor": None,
        "non_Ni_core_fraction": 0,
    }
    r["P_GPa"] = pressure
    _, info = advance(r, None, (), {"V": 2, "Cr": 3, "Ti": 0, "Hf": 0})
    assert info["S3_net_O_mol"] == 6 and info["S3_free_O_mol"] == 0
    events = pd.DataFrame([dict(info, parents=(), origins=1)])
    leaves = pd.DataFrame(
        [
            {
                "carrier_at_cut": 1,
                "origin": 1,
                "zone": "CI",
                "mass_kg": 10,
                "coverage": "continuous",
                "first_failed_state": None,
                "V_bulk_share": 1,
                "Cr_bulk_share": 1,
                "V_bulk_mol": 2,
                "Cr_bulk_mol": 3,
            }
        ]
    )
    phases, redox = _subtrees(
        events, leaves, {"goal": 1, "simulation": "test", "composition": "test"}
    )
    assert redox.empty and phases.core_mol.eq(0).all()
    assert phases.mantle_mol.equals(phases.bulk_mol)
    results = _local(events, phases, redox)
    assert len(results) == 2 and results.delta_IW.eq(0).all()
    assert results[["IW_X", "V_logDX", "Cr_logDX"]].isna().all().all()
