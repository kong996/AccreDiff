# AccreDiff 1.1.0

Historical integration record. For the 1.2.0 candidate use the [current verification instructions](release_notes/v1.2.0.md).

This integration branch starts at GMD v1.0.1 (16859ba). It selectively ports features from main (7136330). Use the v1.0.1 tag for the revised paper. Its data, pressure integration, growth calculations, gas migration and EDACM classification are unchanged. The local v1.1.0 tag has no published DOI. The GMD benchmark remains archived at https://doi.org/10.5281/zenodo.25219046.

## Build and test

On macOS arm64, from this checkout, choose a new prefix. The lock identifies 157 Conda builds including Python 3.12.7 and setuptools 80.10.2. Use the project build metadata from this checkout.

```bash
conda create --copy -p "$PWD/.integration" --file environments/conda-osx-arm64.lock
conda activate "$PWD/.integration"
python -m pip install --no-build-isolation --no-index --no-deps -e .
python -m pip check
python -m pytest -c /dev/null -q tests
python tools/replay_sulfur.py /path/to/work_flow_S/Tables
```

The final command requires the four external Kong 2027 tables listed in the script. It reuses the source mass ratios and the supplied pressure and temperature histories. No raw orbital integration is performed. The external batch tests are separate. The research runner, plotting outputs and experimental gas drag model are excluded.

## Inventory contract

Use EarlyComUpdater_S for S8. Provide endmember inventories in mol per 100 g of whole material and mass fractions that sum to one. Earth_bulk_mg and Mars_bulk_mg contain optional S_met reference ratios in mol per mol of mantle MgO. Never use these ratios as whole-body inputs.

Pass mappings keyed by unique particle ID and chronological event records to accrediff.equilibration.process_history. Each body carries the twelve inventory.PHASES, m_e in Earth masses and untracked_mass_fraction. Optional S and tracked_mass_fraction are validated. The callback returns the fractions of target mantle and impactor core to equilibrate. See tools/replay_sulfur.py for the research-specific fractions. Each event requires Time, target_id, impactor_id, m_target, m_impactor, Mass, P_equil in GPa and T_equil in K. Only complete mergers with a surviving target ID are supported.

The output is a list of event records and a new surviving-body map. Input, equilibrated and locked inventories are scaled by m_e. Divide them by the appropriate body mass to recover mol per 100 g. The two equilibrium phase masses are modeled masses in Earth units. D_S applies to the equilibrated portion only. Check sulfur_present before interpreting D_S. Untracked mass stays outside both phases. Errors are signed differences and relative magnitudes by element, with None for zero reference. The S7 solver uses strict thorough search, with no nearest-state acceptance. The external research fallback remains separate. The inventory kernel covers the current eight elements only.

AMD uses degrees and bound orbits. normalized=True divides by total mass. Use require_data=True with calculate_amd to distinguish missing selections from zero AMD. Invalid orbits in selected rows raise ValueError.
