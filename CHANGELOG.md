# Changelog

All notable changes to AccreDiff are documented here.

## Unreleased

## v1.2.0-rc.1 · Compatibility and distribution

- Aligned package and notebook version checks. See [migration and installation](docs/release_notes/v1.2.0.md).
- Separated the legacy note_02 composition export from the historical input used by downstream notebooks.
- Included the KE patch and validation tools in source distributions. Existing archive identifiers remain unchanged.

## v1.2.0-dev.3 · Nine-element development baseline

- Increased KE mass and radius precision. Updated note_02 data and whole-body inventory accounting with the M1.4.14 Quickstart profile.
- Kept verified pure CI seeds coreless and mixed metal-free impactors into the mantle.
- Added mantle provenance, stages and radial distributions. Ru defaults to a configurable late veneer (0.005) with an independent Laurenz comparison. Side branches await delivery for Ru phase assignment.

## v1.2.0-dev.2 · Equilibrium solver

- Stabilized Si and oxygen calculations, conserved the reduction inventory and checked solutions against the original balances. Added the certified silicate-only boundary.

## After v1.2.0-dev.1 · Reference corrections

- Corrected BER abundances for Nb, Ta, V, W and Cr from mass fractions to wt%. Each numeric value increased by a factor of 100. Co was already in wt%.
- Revised the IW−1.5 metal V reference from 3.86 × 10⁻⁵ to 3.86 × 10⁻⁴ wt% for consistency with V(III). This is a project correction to Fischer et al. (2017) Table S1. The original value and rationale are preserved in `constant.py`.
- Recorded the [low-pressure differentiation benchmark](docs/trace_elements/README.md) for Co, V and Cr. The default partition coefficients are unchanged.

## v1.2.0-dev.1 · Trace element test baseline

Python package version `1.2.0.dev1`. The local research directory `kong_2027_backup/` is excluded from this baseline. For a clean checkout, run the tests under `tests/` without the local backup workflows.

- Added nine-element inventory, provenance and diagnostic evaluation tools. [Scientific limits and verification](docs/trace_elements/README.md) apply to every batch.
- Kept Quickstart 01–07 as the GMD benchmark and isolated the experimental 4189 Ni–Co notebook.
- Tagged Ni–Co experiments by inputs and coefficients. Source aggregation rejects mixed runs. Exposed the raw oxygen exchange coefficient and flagged affected descendants while preserving the original equilibrium solver.
- Shared one argument parser across the four evaluation scripts. No new scientific approvals or release tags.

## v1.1.0 - 2026-12-20

Local stable baseline for trace-element development. The GMD benchmark remains at v1.0.1.

- Expose EarlyComUpdater_S and reject inconsistent total and phase sulfur inputs.
- Add inventory and equilibration modules with per-element budgets, locked phases, and strict S7 collision histories. A merged impactor cannot be consumed twice.
- Add Earth and Mars sulfur comparison ratios per mole of mantle MgO.
- Add AMD diagnostics for bound orbits. Mass normalization retains units.
- Include the macOS arm64 environment lock and external sulfur replay tool.

The trace-element model, research batch runner and experimental gas drag comparison are outside this release. See [validation instructions](docs/integration.md).

## v1.0.1 - 2026-12-15

- Sum reservoir masses once per merger and fit main-branch growth against final snapshot mass.
- Use 100 midpoint steps for basal pressure and retain the 9.31 mass conversion and 0.6 local pressure factor.
- Correct the EDACM grazing threshold and sulfur partitioning calculations.
- Align example units, composition plots and classification labels. Refresh the benchmark and Quickstart outputs.

## v1.0.0 - 2026-07-26

### Added
- Versioned release metadata for the GMD model-description paper.
- Expansion-module examples for gas-disk migration, EDACM-style collision outcomes, and Fe-Ni-S ternary differentiation.
- Sulfur-bearing differentiation module with Rose-Weston and Boujibar sulfur partitioning workflows.
- Reproducible quickstart, cosmochemistry, accretion, impact, differentiation, and outcome-analysis examples.

### Changed
- Publication version metadata is aligned with the manuscript title: AccreDiff v1.0.0.
- README installation, example, citation, and release guidance has been updated for archival release.

### Notes
- A citable Zenodo DOI should be minted from the GitHub release before GMD submission and then added to the manuscript code-availability section.
