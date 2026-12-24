## 📓 Quickstart Notebooks

### Running 01–08 in v1.2.0-rc.1

Use a fresh kernel per notebook with the working directory set to
`examples/quickstart`. The first cell gives this checkout's `src` directory
priority and verifies the module path and package version against
`pyproject.toml`. Restart the kernel after changing checkouts or updating
the package. Saved outputs show the repository-relative module path.

The RC retains the v1.2.0-dev.3 scientific assumptions. The nine-element
results are for development validation. They do not authorize scientific
production runs.

### KE precision update after v1.2.0-dev.2

The 1,001 note_02 snapshots retain their original time, ID and orbital columns.
Columns 11 and 12 were regenerated from GENGA Out files with %.20g for mass and radius.
03 and 04 use round-trip parsing. The archived Linux binary in the dataset predates this change.
For new output, rebuild KE with the [precision patch](../../tools/KE-precision.patch)
from the root of the corresponding GENGA source checkout.
Run KE in a scratch directory containing the original Out files.

```sh
git apply /path/to/AccreDiff/tools/KE-precision.patch
g++ -O2 -ffp-contract=off tools/KE.cpp -o /path/to/scratch/KE
cd /path/to/scratch
./KE -in note_02 -tmin 0 -tmax 6000000000 -step 6000000
```

The [trace input tables](../../docs/trace_elements/Quickstart_KE/) use the original
source IDs with updated masses. For development validation, 03 mixes the
Mg=1 vectors after multiplying by M1.4.14 Quickstart beta in mol Mg/kg.
06 carries the differentiated inventory forward using the full body mass.
03 and 06 report mol/kg of whole body. 07 reports ratios to MgO. 08 checks
Ni against the same mass basis. Rebuild 03 before 06 even if the old CSV
contains O_L. Run `python tools/check_mass_basis.py` from the repository root.
The modeled major-element core fraction remains a proxy. Pressure gaps and
trace oxygen feedback remain open for scientific review.

### Default sulfur-free solver in 03 and 06

Run 01–07 in order before replaying 08. The original
ForwardKDOSolver.solve_x_for_KD_O now checks balances and residuals automatically.
Rebuild 03 and 06 together. A previous CSV can carry O_L and conserved_zero
while still assigning a metal phase to pure CI. Do not mix those tables with
the current replay.

**Quickstart B, after v1.2.0-dev.2.** 03 initializes a coreless body only when
the full source ledger is pure CI, the input contains no metal and the mass
and oxygen budgets close. CMF is zero. A zero reducing budget alone is
insufficient. In 06, a verified coreless impactor mixes directly into the
mantle when no target metal participates. The target core is retained.
Receiving metal can give a coreless target its first core. The existing
single-phase certificate still applies when a metal-bearing pool loses its
metal during equilibration. See [Rubie et al. (2015), p. 22](https://arxiv.org/pdf/1410.3509#page=22)
and [Dale et al. (2025), Table 2](https://doi.org/10.1016/j.epsl.2025.119334).
These papers motivate the boundary assumption. The development replay
does not add water or evolve volatiles.
The local tag pre-equilibrium-fix-e14fbdb preserves the prior version.

The optional in-memory diagnostic replay from this directory reads the 02 endmembers, the initial IDs, masses, mixing fractions and
P–T from 03, and the 05 event ledger. It rebuilds all phase inventories in
memory. The saved 03 compositions and 06 results are never used as solutions.

```python
import accrediff as ad

strict = ad.run_strict_quickstart("Tables")
d = strict.diagnostics
print(d.groupby(["stage", "phase", "no_metal_input"]).size())
print(d.loc[(d.stage == "06") & d.no_metal_input,
            ["sheet", "row", "impactor_id", "P", "T", "target_kd", "lower_bound"]])
print(d[["Ni_error", "Si_error", "O_error", "balance_rel"]].max())
print(strict.events["planets_2"].tail(2))
```

Rows are zero-based within each sheet. Of 1,244 initial states, 271 are
coreless CI bodies. Of 264 impacts, 13 mix directly and 251 equilibrate
two phases. The former six cases of certified phase loss now start with
metal-free impactors, so none require the certificate. Exchange coefficients
and two-phase IW are undefined for direct transfers. The
[numerical contract](../../docs/trace_elements/strict_equilibrium.md)
describes the solver and its limits.

### Notebook regression

From the repository root with the example dependencies installed, run
`python tools/check_quickstart.py`. The checker runs 01–08 in a temporary
copy, verifies all six regenerated tables against the checkout and executes
the trace-element assertions. To test an installed wheel of the same version,
run `python -I tools/check_quickstart.py --installed` in its environment.
This uses the installed module with the checkout's notebooks and data.

### Separate trace-element experiment

[08 — Nine-element development validation](08_Trace_element_test.ipynb)
retains the interactive Ni/Co example and the historical screens. Run the
import cell followed by the nine-element section for all three targets.
The v1.2.0-dev.2 tag predates the nine-element replay and the KE precision update.

---

### 01 - Constants and Setup

**File:** `01_Constants_and_setup.ipynb`

The first notebook in the quickstart series. It loads and inspects all built-in constants and data structures provided by `accrediff`, and sets up the shared plotting style used throughout the series.

**What you will learn:**
- How to configure the plot style for publication-quality figures
- How to access the element atomic mass table (`Elements`)
- How to use `MolarMassCalculator` to compute molar masses of oxides and metals
- How to load meteorite bulk compositions (`EF`, `EC`, `OC`, `CI`) in wt%
- How to load planet mantle & core compositions (`Earth`, `Mars`) in wt%
- How to calculate bulk compositions of Earth & Mars from mantle/core data

**Key outputs:**

| Variable | Description |
|----------|-------------|
| `Elements` | Atomic/molar mass table (updated with oxide compounds) |
| `Colors` | Color palette for Earth, Mars, EF, EC, OC, CI |
| `EF_bulk`, `EC_bulk`, `OC_bulk`, `CI_bulk` | Meteorite bulk compositions (wt%) |
| `Earth_mantle`, `Earth_core` | Earth mantle & core compositions (wt%) |
| `Mars_mantle`, `Mars_core` | Mars mantle & core compositions (wt%) |
| `Earth_bulk`, `Mars_bulk` | Calculated planet bulk compositions (wt%) |

> ➡️ **Next:** `02_Meteorite_bulk_composition.ipynb`

---

### 02 - Meteorite Bulk Composition

**File:** `02_Meteorite_bulk_composition.ipynb`

This notebook processes meteorite bulk compositions step by step, from raw weight percentages to CI-normalized spider diagrams, and exports the results to CSV.

**What you will learn:**
- How to convert wt% to molar amounts using element/oxide molar masses
- How to normalize compositions to MgO as a reference element
- How to apply geochemical enrichment/depletion corrections to EF composition
- How to normalize to both Mg and CI chondrites for cross-system comparison
- How to visualize mantle and core compositions as a CI-normalized spider diagram
- How to export processed compositions to CSV

**Key outputs:**

| Variable | Description |
|----------|-------------|
| `EF/EC/OC/CI_bulk_molar` | Molar amounts converted from wt% |
| `EF/EC/OC/CI_bulk_mg` | MgO-normalized molar ratios |
| `mantle_CI` | CI-normalized mantle compositions for all systems |
| `core_CI` | CI-normalized core compositions for all systems |
| `./Tables/Meteorites_composition.csv` | Exported bulk composition table |

> ➡️ **Next:** `03_Embryo_bulk_composition.ipynb`

---

### 03 - Embryo Bulk Composition (~5 Myr)

**File:** `03_Embryo_bulk_composition.ipynb`

This notebook establishes the bulk composition of planetary embryos at the end of the gas disk phase (~5 Myr) by tracing collision histories from N-body simulations.

**What you will learn:**
- How to load N-body simulation snapshots (`aei` files) and convert mass to Earth units
- How to classify initial particle compositions by semi-major axis (EF / EC / OC / CI)
- How to load collision records and filter events within the gas disk lifetime (≤ 5 Myr)
- How to use `CollisionTracer` to reconstruct compositional mixing from full merger histories
- How to compute meteorite mass fractions and thermodynamic conditions (P, T)
- How to use `initialize_quickstart` to assign geochemical bulk compositions to each particle
- How to filter embryos (m ≥ 0.05 M⊕) and visualize CI-normalized spider diagrams
- How to export the full particle dataset to CSV

**Key outputs:**

| Variable | Description |
|----------|-------------|
| `A_dict` | N-body snapshots dict keyed by time string |
| `df_com` | Initial particle orbital & composition data at t = 0 Myr |
| `i_com_mapping` | Particle index → composition type mapping |
| `C_withgas` | Collision records within gas disk lifetime |
| `df_gas_all` | All particles at t = 5 Myr with composition, P, T |
| `df_embryos` | Filtered embryos (m ≥ 0.05 M⊕), sorted by mass |
| `./Tables/03_embryo_bulk_composition.csv` | Exported full particle dataset |

> ➡️ **Next:** `04_Accrection_history.ipynb`

---

### 04 - Accretion History (~5 Myr → 100 Myr)

**File:** `04_Accrection_history.ipynb`

This notebook reconstructs the post-gas-disk accretion history of planetary embryos by tracking mass evolution and tracing collision events across the full N-body simulation timeline.

**What you will learn:**
- How to load N-body snapshots and identify final planets (m ≥ 0.05 M⊕) at t = 100 Myr
- How to track each planet's mass and semi-major axis evolution across all time steps
- How to visualize full mass evolution (0 → 100 Myr) with bubble-size scatter plots
- How to load collision records and filter events after the gas disk phase (t > 5 Myr)
- How to use `CollisionTracer` to reconstruct complete merger trees for each planet
- How to visualize post-disk accretion events on a log-scale timeline
- How to export per-planet collision histories to Excel

**Key outputs:**

| Variable | Description |
|----------|-------------|
| `A_dict` | N-body snapshots dict keyed by time string |
| `df_planet` | Final planets (m ≥ 0.05 M⊕) at t = 100 Myr |
| `planets_index` | Particle indices of final planets |
| `df_history` | Mass & semi-major axis evolution for each planet |
| `collision_df` | Post-disk collision records with `product_id` |
| `dict_history` | Per-planet full collision history DataFrames |
| `./Tables/04_accretion_history.xlsx` | Exported collision history (one sheet per planet) |

> ➡️ **Next:** `05_Impact_events.ipynb`

---

### 05 - Impact Events & Melting Conditions

**File:** `05_Impact_events.ipynb`

This notebook classifies each post-disk collision event by melting type and establishes the corresponding metal–silicate equilibration pressure (P) conditions throughout planetary accretion.

**What you will learn:**
- How to load per-planet collision histories from `04_accretion_history.xlsx`
- How to use `ImpactEventProcessor` to classify impacts as **small**, **global**, or **partial** melting
- How to propagate global melting thermal effects using a cooling duration parameter
- How to identify partial melting episodes using `ad.update_partial_melting_process()`
- How to visualize mass and equilibration pressure evolution colored by event type
- How to export fully classified impact event tables to Excel

**Key outputs:**

| Variable | Description |
|----------|-------------|
| `data_dict` | Per-planet DataFrames with `events` and `P_equil` columns |
| `events` column | `small` / `global` / `partial` melting classification |
| `P_equil` column | Metal–silicate equilibration pressure at each event (GPa) |
| `./Tables/05_impact_events.xlsx` | Exported impact event table (one sheet per planet) |

> ➡️ **Next:** `06_Differentiation.ipynb`

---

### 06 - Multi-stage Core Formation & Differentiation

**File:** `06_Differentiation.ipynb`

This notebook simulates the multi-stage metal–silicate differentiation of growing planets by iterating through all impacts. Pools receiving metal undergo metal–silicate equilibration. Coreless impactors deliver silicates directly to the mantle.

**What you will learn:**
- How to load early embryo bulk compositions from `03_embryo_bulk_composition.csv`
- How to load classified impact event histories from `05_impact_events.xlsx`
- How to partition bulk material into re-equilibrating and non-re-equilibrating fractions based on event type (`small` / `global` / `partial`)
- How to compute partition coefficients (K_D) for Ni, Si, and O using `KDCalculator`
- How to solve for metal–silicate equilibrium using `KD_Params` + `ForwardKDOSolver`
- How to iteratively update target planet compositions after each collision event
- How to collect final planet compositions and normalize to Mg and CI chondrites
- How to visualize final mantle and core compositions as a CI-normalized spider diagram
- How to export the full differentiation history to Excel

**Key outputs:**

| Variable | Description |
|----------|-------------|
| `df_dict` | Per-planet differentiation history DataFrames (one per sheet) |
| `df_planets` | Final bulk compositions of all planets at t = 100 Myr |
| `df_planets_Mg` | MgO-normalized compositions |
| `df_planets_CI` | Mg- & CI-normalized compositions for spider diagram |
| `./Tables/06_differentiation.xlsx` | Exported differentiation history (one sheet per planet) |

> ➡️ **Next:** `07_Comparison_bulk.ipynb`

---

### 07 - Bulk Composition Comparison

**File:** `07_Comparison_bulk.ipynb`

This notebook compares the modeled final planet compositions against the bulk compositions of Earth and Mars, providing a direct observational benchmark for the accretion-differentiation model.

**What you will learn:**
- How to load the per-planet differentiation history from `06_differentiation.xlsx`
- How to extract final bulk compositions at t = 100 Myr from the last row of each planet's history
- How to normalize major element abundances to MgO
- How to load Earth and Mars reference compositions from `ad.constants`
- How to normalize modeled planets and Mars to Earth bulk values for cross-comparison
- How to visualize a spider diagram with Earth = 1 reference line and ±10% gray band
- How to export Mg-normalized planet compositions to CSV

**Key outputs:**

| Variable | Description |
|----------|-------------|
| `df_planets` | Final bulk compositions of all planets at t = 100 Myr |
| `df_planets_Mg` | MgO-normalized compositions |
| `df_Earth_bulk_mg` | Earth Mg-normalized reference composition |
| `df_Mars_bulk_mg` | Mars Mg-normalized reference composition |
| `df_planets_Earth` | Planet + Mars compositions normalized to Earth bulk |
| `./Tables/07_bulk_comparison.csv` | Exported Mg-normalized planet compositions |

### Low-pressure coefficient extension (development scenario)

Use `replay(root, goal, development=True, extend_low=True)` in
`accrediff.trace_elements.quickstart` for Co and the same arguments to
`accrediff.trace_elements.vcr_history.replay_vcr` for V and Cr including Co.
For two-phase exchange at 0 < P < 5 GPa use the existing M01 coefficients
in log10(KD) = a + (b + c P)/T with T in K. M02 starts at 5 GPa.
Original pressure support remains recorded. Co extends over (3.5, 5),
V and Cr over (0, 0.5) and (3, 5) GPa. The *_extrapolated flags refer to
local exchange only. Descendants can inherit upstream extrapolation.
The default comparison retains the strict pressure screen. Ni, upper bounds,
single-phase rules and the formal parameter registry are unchanged.

The low-pressure comparison in 08 uses `extended_mantle_sources(root, goal, development=True,
extend_low=True)` from `accrediff.trace_elements.terminal` for the three default
histories. Its five outputs are per-origin inventories, terminal totals,
endmember shares, accretion-stage shares and the radial CDF. Co, V base, V S3,
Cr base and Cr S3 are separate populations. All shares use the final mantle
inventory. Retention uses whole-body supply. Local extrapolation counts exclude
single-phase transfers. The LGI partition is absent for 4755.

### Nine-element development replay after v1.2.0-dev.2

`nine_report(root, goal, development=True, model="full", ru_model="Dauphas", f_lv=0.005)` in
`accrediff.trace_elements.nine_dev` follows the complete trees of 4189,
2768 and 4755. The three trees contain 267 starting bodies and 264 impacts.
The strict 03/06 solver continues to determine the major phases.
The development distributions use the existing low-pressure extension,
the V/Cr base variant and Ti/Hf D=0 with mandatory finite-D comparisons.
Inspect `sensitivity` before interpreting Ti or Hf. Some finite-D runs
exceed the original acceptance thresholds.

For Mo and W, the full scenario uses [Huang et al. (2021)](https://doi.org/10.1016/j.gca.2021.06.031)
Table 2 and the [Ma (2001)](https://doi.org/10.1007/s11663-001-0011-0)
activity equations at infinite tracer dilution. Ni enters the denominator.
Explicit Ni interactions are omitted. The structural proxy uses
2 (MgO + CaO + FeO + NiO − Al2O3) / (SiO2 + 2 Al2O3) in moles.
Its extension to P ≥ 25 GPa is flagged. The pyrolite scenario fixes
NBO/T at 2.7. The S3 scenario changes only the Mo activity correction to
log K − log KD = −log γFe, matching the supplement approximately. The
published Mo calibration remains unresolved. The activity contrast and
the structural contrast must be evaluated separately.

The default Ru calculation adopts the late veneer assumption of
[Dauphas (2017)](https://doi.org/10.1038/nature20830). Set `0 < f_lv <= 1`
in the nine-element section and rerun that section. The mantle retains
Ru supplied in the last `f_lv` of final whole-body mass. For a main-branch
delivery spanning cumulative mass fractions [u, v], each origin in it
contributes a fraction `max(0, v - max(u, 1 - f_lv)) / (v - u)` of its
bulk Ru to the mantle. The rest is assigned to the core for accounting.
Ru on a side branch stays in `unassigned_mol` until delivery, with undefined
phase inventories. This calculation uses no RuO reserve or equilibrium D.
Stage boundaries remain at 0.60 and 0.995. Stage contributions use only
the overlap with the retained part of each delivery.

Choose `ru_model="Laurenz"` for the independent Ru comparison in 08.
This sulfur-free development scenario uses the [Rubie et al.
supplement, Table S1](https://www.oca.eu/images/LAGRANGE/pages_perso/morby/papers/P198.pdf#page=48)
with log10 KD⁰ = 0.74 + (12760 − 63 P)/T and a divalent Ru assumption.
Every ordinary Laurenz calculation is marked as an extrapolation. A maximum
RuO oxygen reserve is carved out of unspecified passive mass once per
source. Oxygen ledger entries exclude native Ni and other major oxides.
The Ru reserve in kg and remaining mass in kg are event totals repeated
across elements. Never sum those columns across the nine rows.

The three lineages contain 14 coreless initial bodies and 13 direct
mantle additions. All elements except late veneer Ru follow the major phase boundary.
At line 5538 the metal-free impactor 5186 delivers its equilibrating elements to the
mantle of 6243. At line 5641 a metal-bearing impactor gives 6291 its first
core. The strict table records these events as coreless_initial and
direct_mantle_mix. The strict=True option tests the legacy Ni-rich
rejection rule. Neither those pools nor inherited blocks occur in these
three histories. Domain flags are marginal diagnostics and do not certify
joint experimental support.

Events use absolute mol, mantle ppm by mass on the major CMF proxy, and
local molar D for Mo/W and Laurenz Ru where defined. D_mass_final compares terminal
core and mantle mass concentrations. Source, zone, stage and radial
fractions refer to surviving mantle inventory. Retention refers to total
supply. Stage IIa and IIb subdivide II. All scenarios remain ineligible
for formal scientific runs.
