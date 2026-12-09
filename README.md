# ST-Sim modelling of Australian socioecological landscapes

Code, model files, and supporting documentation for reproducing the spatial
model inputs and sensitivity analyses reported in the associated paper.

## Repository status

CSIRO has approved the public release of this research software.

The repository contains the source code, tests, and documentation supporting the associated publication. The spatial and non-spatial ST-Sim model libraries and approved supporting data are distributed separately through the CSIRO Data Access Portal.

The software is provided as research code, without a commitment to ongoing maintenance or user support.

## Overview

The repository supports two linked modelling workflows:

1. A spatial ST-Sim workflow that evaluates BAU and Positive landscape
   scenarios over 100 annual timesteps and 100 Monte Carlo iterations.

2. A non-spatial ST-Sim workflow used for one-at-a-time transition screening
   and Morris global sensitivity analysis over 100 timesteps and 25 Monte
   Carlo iterations.

The spatial model uses study-specific state-class, primary-stratum,
salinity-stratum, and rainfall-stratum rasters. The canonical Python workflow
reproduces the validated spatial inputs from prepared derived inputs.

The non-spatial sensitivity workflow evaluates the same transition structure
without spatial raster processing. The repository scripts reproduce the
screening and Morris calculations from the released non-spatial ST-Sim
library and associated transition reference table.

## Repository structure

```text
.
|-- README.md
|-- generate_model_inputs.py
|-- reconstruction/
|   `-- reconstruct_inputs_from_raw.py
|-- sensitivity/
|   |-- stsim_screening_repo.R
|   |-- stsim_morris_repo.R
|   `-- Transitions_baseline.csv
|-- tests/
|   |-- test_raster_regression.py
|   |-- test_clum_intermediate_regression.py
|   |-- test_rainfall_distribution_regression.py
|   `-- test_rainfall_stratum_regression.py
|-- validation/
|   `-- validate_dea_landcover.py
|-- tools/
|   `-- audit_repository_text.py
|-- documentation/
|   |-- input_provenance.md
|   |-- publication_inventory.md
|   `-- stsim_model_inventory.md
|-- model/
|   |-- NSW_Spatial_release.ssim
|   `-- NSW_Nonspatial_release.ssim
|-- data/
|   |-- intermediate/
|   |-- reference/
|   `-- processed/
|-- lookups/
|   `-- pixels.csv
`-- figures/
```

Large model libraries, prepared spatial inputs, and regression-reference files
are intended for preservation through the CSIRO Data Access Portal rather than
ordinary Git tracking.

## Main workflows

### Canonical spatial-input generation

`generate_model_inputs.py` is the main spatial-data workflow. It begins from
prepared derived inputs and generates the canonical ST-Sim spatial inputs used
by the analysis.

The workflow generates:

- state-class rasters in EPSG:4283 and EPSG:28356;
- the primary-stratum raster;
- the salinity-stratum raster;
- the three-zone rainfall-stratum raster;
- the historical three-zone rainfall distribution.

Run this workflow when reproducing the exact model inputs used in the paper.

### Raw-layer reconstruction

`reconstruction/reconstruct_inputs_from_raw.py` documents reconstruction of
the classified spatial dataset from available source layers.

This workflow is retained for provenance and method transparency. The
reconstructed classified vector does not replace the archived classified
vector used by the canonical workflow.

The historical CLUM extraction is memory-intensive because it reprojects the
continental source raster before clipping. The prepared filtered CLUM raster
is therefore treated as a derived input for routine canonical generation.

### Spatial ST-Sim model

`model/NSW_Spatial_release.ssim` contains the spatial model configuration.

The final paper scenarios are:

- Positive: `[173] +ve - full baseline - 100 iterations`
- BAU: `[174] BAU - full baseline - 100 iterations`

Both merged run scenarios use 100 annual timesteps and 100 Monte Carlo
iterations. The model retains its component-scenario structure because those
components define the merged final runs.

The spatial library displays four relative raster filenames for the full
initial conditions. The cleaned workflow reproduces validated equivalents
under clearer filenames. The filename crosswalk is documented in
`documentation/publication_inventory.md` and
`documentation/stsim_model_inventory.md`.

### Non-spatial sensitivity model

`model/NSW_Nonspatial_release.ssim` contains the
`Sensitivity_Non_spatial` scenario used by the transition-screening and Morris
workflows.

The released model contains the validated 68-row transition table. Obsolete
November 2025 Morris evaluation results were removed from the release copy.
The unchanged original library is retained internally for provenance.

### Transition screening

`sensitivity/stsim_screening_repo.R` performs one-at-a-time screening of the
68 transition-table rows.

For interior probabilities, the perturbation increases the odds by 10 percent.
Probabilities equal to zero or one remain unchanged and are treated as
boundary controls.

The response, `GlobalShift`, is the L1 distance between mean final state-class
areas in the evaluated run and the validated baseline.

The repository script defaults to static-audit mode and will not modify the
SyncroSim library or run the model unless that setting is deliberately
changed.

### Morris sensitivity analysis

`sensitivity/stsim_morris_repo.R` applies the Morris method to transition IDs
2, 12, and 29.

The reported design uses:

- three parameters;
- six levels;
- 15 trajectories;
- grid jump one;
- 60 model evaluations.

Each parameter varies over a logit-scale interval corresponding to one-half
to twice its baseline odds. The response is the same area-based `GlobalShift`
used in transition screening.

The repository script defaults to static-audit mode.

## Software requirements

### Python

The spatial workflows and regression tests were prepared under Python 3.12.

A Conda environment specification is provided in `environment.yml`.

Create the environment with:

```bash
conda env create -f environment.yml
```

Activate it with:

```bash
conda activate stsim-landscape-modelling
```

### R and SyncroSim

The sensitivity analyses were developed and run using:

- R 4.6.1
- rsyncrosim 2.1.13
- sensitivity 1.31.0
- SyncroSim 3.1.9 Community Edition
- ST-Sim 4.5.1

The required R packages are listed in `sensitivity/R-packages.txt`.

#### Installing SyncroSim

SyncroSim is developed and maintained by ApexRMS and must be obtained
separately. It is not distributed with this repository.

1. Visit the [SyncroSim download page](https://syncrosim.com/download/).
2. Download the Windows installer. The reported analysis used SyncroSim
   3.1.9; previous versions can be requested through the download page.
3. Run the installer and follow the installation instructions.
4. Open SyncroSim Studio.
5. Create or sign in to a SyncroSim account and complete the activation
   process.
6. Ensure that your SyncroSim licence permits your intended use.

Detailed installation instructions are available in the 
[SyncroSim documentation](https://docs.syncrosim.com/install/inst_windows.html).

#### Installing ST-Sim

ST-Sim is a SyncroSim package and must be installed separately from the
main SyncroSim application.

1. Open SyncroSim Studio.
2. Select File > Local Packages.
3. Select Install from Server.
4. Find and select the ST-Sim package.
5. Complete the installation and confirm that ST-Sim appears in the
   installed package list.

The reported analysis used ST-Sim 4.5.1. Users reproducing the analysis
should use this version where available, rather than assuming that
results will be identical with newer versions.

See the [SyncroSim package installation guide](https://docs.syncrosim.com/learn/packages_manager.html) 
for further instructions, including installation from downloaded
package files.

#### Using the ST-Sim model libraries

The model libraries are provided separately through the CSIRO Data
Access Portal:

- `model/NSW_Spatial_release.ssim`
- `model/NSW_Nonspatial_release.ssim`

After obtaining the model files, open them in SyncroSim Studio.

The spatial library contains the BAU and Positive model configurations.
The non-spatial library contains the `Sensitivity_Non_spatial` scenario
used for transition screening and Morris sensitivity analysis.

The model libraries retain the ST-Sim configuration used for the
reported research. Users should check package compatibility before
updating either library.

#### Running the R sensitivity workflows

Install the R packages listed in `sensitivity/R-packages.txt`.

The sensitivity scripts use `rsyncrosim` to communicate with a locally
installed SyncroSim application. SyncroSim must therefore be installed
and accessible before model execution.

Both repository scripts default to static-audit mode. This validates
the configured analysis without starting model runs or modifying the
SyncroSim library.

Users must deliberately disable static-audit mode before running
simulations. The analyses are computationally intensive and require
the corresponding model libraries, transition data, and baseline
checkpoints or sufficient resources to regenerate them.

The reported analyses used a Windows virtual machine with up to eight
SyncroSim multiprocessing jobs. Runtime and resource requirements may
differ on other systems.

## Data availability

Large model libraries, prepared spatial inputs, and regression-reference files
are not intended for ordinary Git tracking.

The public release package is expected to be preserved through the CSIRO Data
Access Portal. The DAP collection identifier and download link will be added
after release approval.

Original externally sourced datasets are not redistributed by default. Source
locations, custodians, preparation steps, and outstanding licence checks are
documented in:

- `documentation/input_provenance.md`
- `documentation/publication_inventory.md`
- `documentation/stsim_model_inventory.md`

The source datasets were reviewed as part of CSIRO's software-release due diligence. Most are licensed under Creative Commons Attribution 4.0 International (CC BY 4.0), which permits reuse and adaptation subject to attribution requirements. INDRA rainfall observations are subject to a separate CSIRO Data License Agreement.

Source attribution, dataset versions, preparation methods, and licensing information are documented in `documentation/input_provenance.md`.

## Required data placement

After obtaining the DAP release package, place the prepared inputs and
regression references in the following locations.

```text
data/
|-- intermediate/
|   |-- CLUM_NSS_CTCW_Ag_Riv.tif
|   |-- HCAS_VAST_NSS_CTCW.tif
|   |-- TSRs.gpkg
|   |-- rainfall_points_data.csv
|   `-- rainfall_secondary_stratum_13_regions.tif
|-- reference/
|   |-- CLUM_NSS_CTCW_Ag_Riv_reference.tif
|   |-- rainfall_distribution_3_zones_reference.csv
|   |-- rainfall_secondary_stratum_3_zones_reference.tif
|   |-- state_class_reference_epsg28356.tif
|   |-- state_class_reference_epsg4283.tif
|   `-- state_class_vector_reference.gpkg
`-- processed/
```

Place the ST-Sim libraries in:

```text
model/
|-- NSW_Spatial_release.ssim
`-- NSW_Nonspatial_release.ssim
```

Place the state-class lookup in:

```text
lookups/
`-- pixels.csv
```

The `data/processed/` directory may initially be empty. The canonical workflow
creates its outputs there.

## Reproducing the spatial inputs

Run the following command from the repository root:

```bash
python generate_model_inputs.py
```

The workflow writes the generated spatial inputs and rainfall distribution to
`data/processed/`.

The workflow replaces its own generated outputs where required. It does not
modify the prepared inputs or regression references.

## Regression tests

Run the complete Python regression suite from the repository root:

```bash
pytest tests -v -s
```

The suite contains five tests:

- exact comparison of the filtered CLUM intermediate with its reference;
- comparison of the reconstructed rainfall distribution with its reference;
- exact pixel comparison of the three-zone rainfall stratum;
- exact pixel comparison of the EPSG:4283 state raster;
- exact pixel comparison of the EPSG:28356 state raster.

The validated staging run produced:

```bash
5 passed
```

The rainfall-distribution comparison allows a numeric tolerance of `1e-9`.
The observed maximum absolute difference in the validated staging run was
`4.889699756205346e-10`.

The rainfall-stratum regression compared 9,282,950 pixels and found zero
differences.

## Independent land-cover validation

The independent comparison with Digital Earth Australia Land Cover
Classification is implemented in:

```text
validation/validate_dea_landcover.py
```

This validation requires the separately prepared DEA reference raster. The
source and preparation method are documented in
`documentation/input_provenance.md`.

The DEA validation is independent of canonical model-input generation and is
not run by the regression-test suite.

## Repository content audit

The publication-content audit utility is:

```text
tools/audit_repository_text.py
```

Run the utility from the repository root before creating a public release. It
reports potentially private paths, usernames, temporary terms, and other text
requiring review.

The audit is a publication-maintenance utility rather than a scientific
regression test.

## Current validation scope

The Python canonical workflow and five regression tests have been executed
successfully from the clean staging directory.

The release-copy ST-Sim libraries were inspected for scenario structure,
merged dependencies, transition-table structure, obsolete sensitivity
artefacts, and spatial-input references.

The complete ST-Sim simulations were not rerun after cleaning the release
copies. The unchanged original libraries are retained internally for
provenance.

## Licence

This source code is licensed under the GNU General Public License, version 3 or later (GPL-3.0-or-later).

See the `LICENSE.txt` file for the full licence terms.

SyncroSim/ST-Sim and separately installed software dependencies remain subject to their respective licences.