# Compatibility notes for v1.2.0-rc.1

## Mixing basis and example inputs

Use [Quickstart 02–06](../examples/quickstart/README.md) for the high-precision note_02 development scenario. Pass the original Mg-normalized endmembers and source metadata to `initialize_quickstart`. That entry point applies the candidate M1.4.14 conversion once and checks the pure CI boundary. Carry the resulting inventories forward through collisions. Never multiply an evolved phase by the initial conversion factors.

`EarlyComUpdater` directly sums species using the caller's weights. With `m_ratio=True` it reads columns named `<zone>_ratio`. With `False` it reads `<zone>`. For mass fractions use endmembers expressed in moles per kilogram of whole body, on a common mass basis, and weights summing to one. An endmember supplied as Mg-normalized ratios needs its own independently justified Mg abundance in mol/kg. The general API does not select a conversion profile, normalize weights or impose the Quickstart pure CI rule.

The historical examples are independent demonstrations.

- [A_Embryos_Composition](../examples/Accrection/A_Embryos_Composition.ipynb) mixes compositions normalized to unit mole sum using mass weights. These relative results cannot be used for whole-body mass accounting. Running note_02 writes `Tables/note_02_early_composition_legacy.csv` to keep it separate from the bundled table. Other filenames are unchanged.
- [A_Major_Differentiation](../examples/Differentiation/A_Major_Differentiation.ipynb) uses the bundled note_02 table's original lower-precision masses, source metadata and existing Quickstart initialization step. It verifies the note_02 input digest before use. If a previous run overwrote the bundled input, keep that data separately and use a fresh checkout for this demonstration.
- [Subsequent_Differentiation_S7](../examples/Expansion_module/Fe_Ni_S_ternary/Subsequent_Differentiation_S7.ipynb) also needs the bundled historical table. This example tests the sulfur model separately. Its use of an equilibrium seed does not extend the sulfur-free single-phase rules to the sulfur model.

Historical notebook outputs may reflect earlier inputs and names. Run demonstrations in a disposable checkout to protect saved research products.

## Solver migration from v1.1.0

`ForwardKDOSolver` accepts the deprecated `nonneg`, `enforce_z_box`, `enforce_d_nonneg` and `grid_N` options for call compatibility. They have no effect on the strict numerical path. Omit these options in new calls. The default iteration budget is 64, previously 200. Explicit positive integer budgets remain supported.

Handle `accrediff.EquilibriumError` (a `ValueError`) for infeasible trials, invalid inputs or failure to verify equilibrium. Only set `conserved_zero=True` with an exact upstream inventory proof. A verified single phase has no oxygen exchange coefficient, IW or exchange residual. Check `result.phase` before using these fields. A failed `OLSolver.solve` can raise `RuntimeError`. Only read the cached result after a successful search.
