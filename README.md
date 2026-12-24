# AccreDiff

**Release candidate v1.2.0-rc.1** · Python package `1.2.0rc1` · [Upgrade and verification](docs/release_notes/v1.2.0.md) · [API compatibility](docs/rc_compat.md) · [Model status](docs/trace_elements/model_status.md)

Run [Quickstart 01–08](examples/quickstart/README.md) in order. Regenerate 03 before 06 and 08 when upgrading. The new example uses high-precision masses, whole-body inventories and an explicit coreless CI boundary. The nine-element workflow is available for development validation. Scientific qualification remains open.

For the GMD benchmark, use the archived **v1.0.1** checkout. The existing citation and archive metadata refer to v1.1.0. See the [historical integration notes](docs/integration.md).

AccreDiff is an open-source Python framework for coupling N-body accretion
histories with multi-stage core-mantle differentiation calculations for
terrestrial planet formation.

The project is developed as a reproducible model-workflow package for the GMD
model-description paper:

> AccreDiff v1.0: a modular framework for coupling planetary accretion and
> core-mantle differentiation

## Main Capabilities

AccreDiff provides tools to:

- read and process GENGA-like N-body accretion outputs;
- reconstruct collision histories, parent-product relationships, and source
  reservoir fractions;
- initialize cosmochemical compositions from CI-based or meteoritic-reservoir
  prescriptions;
- assign impact regimes and pressure-temperature equilibration conditions;
- perform event-by-event metal-silicate differentiation;
- track mantle and core inventories, redox state, bulk composition, and core
  mass fraction;
- run extension examples for gas-disk migration, collision-outcome
  classification, and Fe-Ni-S sulfur-bearing differentiation.

AccreDiff is a post-processing and coupled geochemical evolution framework. It
does not recompute N-body dynamics and does not solve hydrodynamic impact
physics directly.

## Installation

AccreDiff requires Python 3.10 or later.

Clone the repository and select the release candidate when available. For a local review, use the checked-out candidate tree.

```bash
git clone https://github.com/kong996/AccreDiff.git
cd AccreDiff
git switch --detach v1.2.0-rc.1  # once published
```

Install the package in editable mode:

```bash
pip install -e .
```

For development and example notebooks, install the optional dependencies:

```bash
pip install -e ".[dev,examples]"
```

Alternatively, create a conda environment:

```bash
conda env create -f environment.yml
conda activate accrediff
```

## Quick Verification

Run the test suite from the repository root:

```bash
python -m pytest -q tests
```

Build the source and wheel distributions:

```bash
python -m build --sdist --wheel
```

Check the installed package version:

```bash
python -c "import accrediff as ad; print(ad.__version__)"
```

Expected version for this candidate:

```text
1.2.0rc1
```

## Project Structure

```text
AccreDiff/
├── src/accrediff/                    # Core Python package
├── examples/                         # Reproducible example workflows
│   ├── quickstart/                   # Eight notebooks including trace elements
│   ├── Cosmochemistry/               # Cosmochemical initialization examples
│   ├── Accrection/                   # Accretion reconstruction examples
│   ├── Impact/                       # Impact-regime examples
│   ├── Differentiation/              # Core-mantle differentiation examples
│   ├── Outcome_analysis/             # Diagnostic post-processing examples
│   ├── Expansion_module/             # Extension-module demonstrations
│   └── dataset/                      # Bundled demonstration datasets
├── tests/                            # Unit tests
├── docs/                             # Manuscript-support notes and documents
├── CITATION.cff                      # Software citation metadata
├── .zenodo.json                      # Zenodo archive metadata
├── CHANGELOG.md                      # Release notes
├── environment.yml                   # Conda environment for examples/tests
├── pyproject.toml                    # Package metadata
└── README.md
```

The directory name `examples/Accrection/` is retained for compatibility with
the distributed notebooks and manuscript paths.

## Example Workflows

The recommended starting point is the quickstart workflow. The notebooks are
designed to be run in order:

| Notebook | Purpose |
| --- | --- |
| `examples/quickstart/01_Constants_and_setup.ipynb` | Load constants and reference compositions |
| `examples/quickstart/02_Meteorite_bulk_composition.ipynb` | Build meteoritic endmember compositions |
| `examples/quickstart/03_Embryo_bulk_composition.ipynb` | Reconstruct embryo compositions |
| `examples/quickstart/04_Accrection_history.ipynb` | Reconstruct planetary accretion histories |
| `examples/quickstart/05_Impact_events.ipynb` | Assign impact regimes and equilibration pressure |
| `examples/quickstart/06_Differentiation.ipynb` | Run multi-stage core-mantle differentiation |
| `examples/quickstart/07_Comparison_bulk.ipynb` | Compare final model outputs with reference compositions |
| `examples/quickstart/08_Trace_element_test.ipynb` | Audit nine-element inventories, sources, stages and radial distributions |

Additional module-specific examples are provided in:

- `examples/Cosmochemistry/`
- `examples/Accrection/`
- `examples/Impact/`
- `examples/Differentiation/`
- `examples/Outcome_analysis/`
- `examples/Expansion_module/gas_disk/`
- `examples/Expansion_module/collision_detail/`
- `examples/Expansion_module/Fe_Ni_S_ternary/`

Each example folder includes a README describing its inputs, outputs, and main
AccreDiff APIs.

## Minimal Usage

```python
import accrediff as ad

print(ad.__version__)

elements = ad.constants.Elements
earth = ad.constants.Earth
ci = ad.constants.CI_bulk

mm = ad.MolarMassCalculator()
mg_o_mass = mm.molar_mass("MgO")
print(mg_o_mass)
```

For complete workflows, use the notebooks in `examples/quickstart/`.

## Extension Modules

AccreDiff includes prototype extension modules that demonstrate the
intended modular interface:

- `src/accrediff/gas_migration.py`: Python-side gas-disk migration and torque
  diagnostics, with a GENGA-compatible CUDA configuration example in
  `examples/dataset/gas_config/gas.cu`.
- `src/accrediff/collision_outcomes.py`: EDACM-style collision-outcome
  diagnostics for GENGA-like collision records.
- `src/accrediff/differentiation_sulfur.py`: standalone Fe-Ni-S
  metal-silicate differentiation extension with Rose-Weston and Boujibar sulfur
  partitioning examples.

These modules are distributed as extension examples rather than mandatory parts
of every default workflow.

## Citation

If you use AccreDiff, please cite the archived software release and the
accompanying GMD model-description paper. Citation metadata are provided in
`CITATION.cff`.

For the revised benchmark, cite the v1.0.1 archive linked from the
[release page](https://github.com/kong996/AccreDiff/releases/tag/v1.0.1).
For the original v1.0.0 archive,
see https://doi.org/10.5281/zenodo.21591696.

## License

AccreDiff is distributed under the MIT License. See `LICENSE` for details.

## Acknowledgements

AccreDiff draws on methods and parameterizations from planetary accretion,
metal-silicate partitioning, impact physics, and cosmochemical reservoir
studies. Key scientific references are discussed in the accompanying GMD
manuscript and in the example notebooks.

### Impact pressure settings in this revision

The benchmark converts Earth masses to Mars masses using the ratio of
`M_EARTH_KG` to `M_MARS_KG`, rounded to 9.31. The melt model integrates
pressure and enclosed mass inward with 100 explicit midpoint steps.
For local melt pools, `update_partial_melting_process(df)` uses 0.6 times
the basal pressure. Pass `P_ratio=0.7` to select the pressure factor
used in the companion study (Kong et al., 2026). This option alone does
not reproduce the entire study. It leaves the melt fraction, participating
metal fraction and global magma ocean pressure factor unchanged.
