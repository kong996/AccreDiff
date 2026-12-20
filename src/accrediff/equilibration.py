"""Strict S7 collision histories. S8 initialization uses EarlyComUpdater_S."""
from math import isfinite, isclose
from .inventory import (MANTLE, CORE, PHASES, amounts, check_budget, elemental,
                        phase_mass, split)
from .differentiation_sulfur import (ForwardKDOSolverSulfur, SulfurKDCalculator,
                                    sulfur_params_from_composition)


def equilibrate(q, pressure, temperature):
    """Return re-equilibrated amounts and diagnostics. Never accept nearest fits."""
    scale = sum(q[k] for k in PHASES)
    if not all(isfinite(x) and x > 0 for x in (scale, temperature, pressure)):
        raise ValueError("Invalid pressure, temperature or inventory scale")
    calc = SulfurKDCalculator()
    p = sulfur_params_from_composition(
        {k: q[k]/scale for k in PHASES}, P=pressure, T=temperature,
        major_kd_calculator=calc)
    solver = ForwardKDOSolverSulfur(
        p, P=pressure, T=temperature, sulfur_model="boujibar",
        sulfur_kd_calculator=calc, root_search="thorough", allow_nearest=False)
    target = calc.get_KD("O", pressure, temperature)
    r = solver.solve_x_for_KD_O(target, tol=1e-8)
    residual = r.residuals["O_KD_log"]
    if not r.overall_converged or not abs(residual) <= 1e-8:
        raise ValueError("Strict S7 equilibrium failed")
    values = (p.u, p.m/2, p.n, r.x_, r.y_, r.z_, r.S_sil_,
              r.a_, r.b_, r.c_, r.d_, r.S_met_)
    out = {k: v*scale for k, v in zip(PHASES, values, strict=True)}
    if not all(isfinite(v) and v >= 0 for v in out.values()):
        raise ValueError("Invalid equilibrium phase amounts")
    check_budget(elemental(q), elemental(out))
    return out, dict(D_S_weight=r.D_S_weight, D_S_mole=r.D_S_mole,
                     sulfur_present=elemental(q)["S"] > 0, O_KD_log_residual=residual,
                     solver="boujibar/thorough", oxygen_tol=1e-8, accepted_approximate=False)


def process_history(initial, events, *, participation):
    """Consume mappings in chronological order without mutating caller state.

    participation(event) returns (target mantle fraction, impactor core fraction).
    Return event records and surviving bodies, including uninvolved bodies.
    """
    live = dict(initial)
    rows = []
    last = -float("inf")
    for index, event in enumerate(events, 1):
        time = float(event["Time"])
        a, b = event["target_id"], event["impactor_id"]
        if not isfinite(time) or time < last or a == b or a not in live or b not in live:
            raise ValueError(f"Invalid time or consumed particle at event {index}: {a}, {b}")
        t, i = live[a], live[b]
        mass = t["m_e"] + i["m_e"]
        for key, expected in (("Mass", mass), ("m_target", t["m_e"]), ("m_impactor", i["m_e"])):
            if not isclose(expected, event[key], rel_tol=1e-5, abs_tol=1e-12):
                raise ValueError(f"{key} mismatch at event {index}")
        tm, ic = participation(event)
        eq, locked, before = split(t, i, target_mantle=tm, impactor_core=ic)
        out, diag = equilibrate(eq, event["P_equil"], event["T_equil"])
        missing = sum(x["m_e"]*x["untracked_mass_fraction"] for x in (t, i))
        product = {k: (out[k]+locked[k])/mass for k in PHASES}
        product.update(S=elemental(product)["S"], m_e=mass,
                       untracked_mass_fraction=missing/mass,
                       tracked_mass_fraction=phase_mass(product, PHASES)/100)
        errors = check_budget(dict(elemental(before), untracked=missing),
                              dict(elemental(amounts(product)),
                                   untracked=product["untracked_mass_fraction"]*mass))
        rows.append(dict(event=event.copy(), product=product.copy(), locked=locked,
                         equilibrium_input=eq, equilibrium_output=out, errors=errors,
                         mantle_mass_eq=phase_mass(out, MANTLE)/100,
                         core_mass_eq=phase_mass(out, CORE)/100,
                         target_mantle=tm, impactor_core=ic, **diag))
        live[a] = product
        del live[b]
        last = time
    return rows, live
