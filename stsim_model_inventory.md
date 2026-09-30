# ST-Sim model inventory

## Release-library validation status

The release copies were inspected for scenario structure, merged dependencies,
transition-table structure, spatial-input references, and obsolete sensitivity
artefacts.

The complete ST-Sim models were not rerun after release-copy cleaning.
SyncroSim was unstable during the audit, and the removed items were not
dependencies of the retained final scenarios.

The original model libraries remain unchanged as internal provenance copies.

## Spatial model

### Terminology

This inventory distinguishes:

- SyncroSim scenario: a scenario-tree object within SyncroSim.
- Component scenario: a SyncroSim scenario containing inputs later combined with other component scenarios.
- Merged run scenario: a SyncroSim scenario assembled from component scenarios and used for simulation.
- Paper scenario: the substantive analytical configuration reported in the paper, including BAU and Positive.

A paper scenario may therefore correspond to several component scenarios and one or more merged run scenarios.

### Spatial scenario architecture

The spatial library contains multiple component scenarios used to assemble the final model runs. Separate scenario sets support the BAU and Positive paper scenarios.

The legacy non-spatial sensitivity scenario was removed from the spatial release copy. No other scenario-tree cleanup was performed.

- Original provenance library: `NEW_NSW_Spatial.ssim`
- Public release copy: `model/NSW_Spatial_release.ssim`
- File size: approximately 688 MB
- File last modified: 16 December 2025
- SyncroSim version: 3.1.9 Community Edition
- ST-Sim package version: 4.5.1
- Primary scenario used for the paper: BAU - full baseline; +ve - full baseline
- Number of timesteps: 100
- Number of Monte Carlo iterations: 100
- Spatial resolution: approximately 92.7803 metres
- Coordinate reference system: GDA94 / MGA Zone 56, EPSG:28356
- External file paths present: No absolute paths were visible in the full-dataset initial-conditions table; not verified across all datasheets
- Spatial-input storage: Four relative raster filenames are displayed; whether the raster contents are embedded was not conclusively verified
- Local or private paths requiring removal: Not yet verified
- Notes: Embedded spatial-input filenames predate the cleaned repository workflow. The cleaned code reproduces the corresponding validated inputs under different filenames. A filename crosswalk is required.

#### Spatial inputs

- State-class raster embedded name: "EARWSR_classified_90m_V2.tif"
- Corresponding cleaned-workflow file: `SWS_state_class_epsg28356.tif`

- Primary-stratum raster embedded name: "stratum_90m_V3.tif"
- Corresponding cleaned-workflow file: `SWS_stratum_90m_MGA56.tif`

- Salinity-stratum raster embedded name: "salinity_stratum.tif"
- Corresponding cleaned-workflow file: `SWS_salinity_stratum_MGA56.tif`

- Rainfall secondary-stratum embedded name: "rainfall_secondary_stratum_3_zones.tif"
- Corresponding validated file: `rainfall_secondary_stratum_3_zones.tif`

## Spatial-input filename crosswalk

The spatial library displays raster filenames that predate the cleaned repository workflow. The displayed names may be relative file references;
the library interface does not establish whether the raster contents are fully embedded.

| Input role | Filename displayed in SyncroSim | Cleaned workflow filename | Validation status |
|---|---|---|---|
| Primary stratum, labelled IBRA region | `stratum_90m_V3.tif` | `SWS_stratum_90m_MGA56.tif` | Generated from the validated state-raster footprint |
| Rainfall stratum | `rainfall_secondary_stratum_3_zones.tif` | `rainfall_secondary_stratum_3_zones.tif` | Exact regression match |
| Salinity stratum | `salinity_stratum.tif` | `SWS_salinity_stratum_MGA56.tif` | Validated during canonical generation |
| State classes | `EARWSR_classified_90m_V2.tif` | `SWS_state_class_epsg28356.tif` | Exact regression match |
| Age raster | None specified | None | Not used |

- External file paths present: No absolute paths visible in the full-dataset initial-conditions table. Four relative raster filenames are displayed.
- Embedded model inputs: Not conclusively verified.
- External files recommended for release: The four validated raster inputs corresponding to the filenames displayed in SyncroSim.

### Spatial raster configuration

The full-dataset initial-conditions scenario displays:

- rows: 2,825;
- columns: 3,286;
- cell size: 92.7803 metres;
- valid cells: 3,628,203;
- cell area: 0.8608 hectares;
- total valid area: 3,123,224.7060 hectares.

The displayed raster filenames are relative filenames without visible drive letters, usernames, or network paths.

### Spatial SyncroSim scenario tree

The spatial library contains component scenarios, merged run scenarios, stored
results, and one visible non-spatial sensitivity scenario. Scenario numbering
below is the SyncroSim identifier displayed in the library.

#### Baseline scenarios

- `[82] +ve - full baseline`: historical or superseded run configuration; not used in the final analysis; retained unchanged
- `[99] BAU - full baseline`: historical or superseded run configuration; not used in the final analysis; retained unchanged
- `Scenarios` folder: not used in the final analysis; contents not inventoried; retained unchanged
- Results under `[173]` and `[174]`: final paper-scenario results; retained unchanged

- `[173] +ve - full baseline - 100 iterations`
  - Role: merged run scenario for the Positive paper scenario.
  - Dependencies `[Merged]`:
    - `[32] Run Control - 100 years 100 iterations`
    - `[20] Salinity rehab transition targets - 500ha`
    - `[109] Reveg transition targets - 500 ha/year`
    - `[81] Positive scenario - euc tweaks`
    - `[16] Initial conditions full dataset`
    - `[10] Output options`
    - `[14] Rainfall - 1990-2020 historic rainfall 3 zones`
    - `[13] Rainfall distribution multipliers`
    - `[8] Transition pathways - Wetlands`
    - `[6] Transition pathways - Rivers`
    - `[4] Transition pathways - Euc`
    - `[2] Transition pathways - Ag`
  - Results: present.

- `[174] BAU - full baseline - 100 iterations`
  - Role: merged run scenario for the BAU paper scenario.
  - Dependencies `[Merged]`:
    - `[32] Run Control - 100 years 100 iterations`
    - `[89] Transition multipliers - Euc tweaks BAU`
    - `[16] Initial conditions full dataset`
    - `[9] Transition multipliers - Wetlands`
    - `[10] Output options`
    - `[14] Rainfall - 1990-2020 historic rainfall 3 zones`
    - `[13] Rainfall distribution multipliers`
    - `[8] Transition pathways - Wetlands`
    - `[7] Transition multipliers - Rivers`
    - `[6] Transition pathways - Rivers`
    - `[4] Transition pathways - Euc`
    - `[3] Transition multipliers - Ag`
    - `[2] Transition pathways - Ag`
  - Results: present.

#### Sub-scenarios

##### Agriculture

- `[2] Transition pathways - Ag`
- `[3] Transition multipliers - Ag`

##### Eucalypt woodlands

- `[4] Transition pathways - Euc`
- `[5] Transition multipliers - Euc`
- `[89] Transition multipliers - Euc tweaks BAU`

##### Rivers

- `[6] Transition pathways - Rivers`
- `[7] Transition multipliers - Rivers`

##### Setup scenarios

- `[10] Output options`
- `[11] Run control - 1000 years`
- `[12] Initial conditions - 100x100px`
- `[13] Rainfall distribution multipliers`
- `[14] Rainfall - 1990-2020 historic rainfall 3 zones`
- `[15] Initial conditions 500x500px subset`
- `[16] Initial conditions full dataset`
- `[17] Run Control - 70 years - dates`
- `[18] Rainfall transition targets - don't use`: retained as an explicitly superseded component scenario. It is not included in either final merged run.
- `[19] Scenario transition multipliers`
- `[20] Salinity rehab transition targets - 500ha`
- `[27] Transition targets - wetlands cropping BAU`
- `[32] Run Control - 100 years 100 iterations`
- `[35] Initial conditions 500x500px subset no salinity stratum`
- `[79] Reveg transition targets - 100 ha/year`
- `[81] Positive scenario - euc tweaks`
- `[87] Run Control - 7 years test`
- `[109] Reveg transition targets - 500 ha/year`
- `[187] Run Control_100y_nonspatial`
- `[188] Output options nonspatial`
- `[189] BAU_Transitions_probs`
- `[198] Initial conditions full non spatial`

##### Wetlands

- `[8] Transition pathways - Wetlands`
- `[9] Transition multipliers - Wetlands`

### Paper-scenario crosswalk

| Paper scenario | Merged SyncroSim run scenario | RunControl | Iterations | Results visible |
|---|---|---|---:|---:|
| Positive | `[173] +ve - full baseline - 100 iterations` | `[32] Run Control - 100 years 100 iterations` | 100 | Yes |
| BAU | `[174] BAU - full baseline - 100 iterations` | `[32] Run Control - 100 years 100 iterations` | 100 | Yes |  

### Temporal and tabular inputs

- Rainfall distribution: `Historic rainfall`, with 31 annual values for each of rainfall regions 101, 102, and 103
- Rainfall distribution multiplier: multiplier 1; samples `Historic rainfall` by iteration and timestep
- Transition probabilities: Embedded in the ST-Sim library; exact table not yet inventoried
- Transition targets: The superseded `[18] Rainfall transition targets - don't use` component remains in the library but is not included in either final merged run; other transition targets are listed in the merged dependencies above
- Other datafeeds: Not yet verified

## Non-spatial model

- Original provenance library: `NSW_Nonspatial.ssim`
- Public release copy: `model/NSW_Nonspatial_release.ssim`
- Proposed public release copy: `model/NSW_Nonspatial_release.ssim`
- File size: approximately 688 MB
- File last modified: 29 September 2026
- SyncroSim version: 3.1.9 Community Edition
- ST-Sim package version: 4.5.1
- Baseline scenario used for sensitivity analysis: Sensitivity_Non_spatial
- Number of timesteps: 100
- Number of Monte Carlo iterations: 25
- External file paths present:
- External datafeeds or imports required: None identified during the sensitivity-analysis runs; not yet independently verified
- Embedded model inputs: Transition table and non-spatial initial conditions; complete inventory not yet verified
- Temporary sensitivity-analysis scenarios present: None
- Stored model results: Obsolete `Morris_eval_sknr` results dated 22 November 2025 were removed from the release copy
- Transition table: 68 rows
- Release-copy validation: Scenario and transition-table structure checked; full model execution not repeated
- Notes: SyncroSim was unstable during the release audit. The original library remains unchanged, and all cleaning was performed on the release copy.

### Release decisions

- Stored spatial results: Retain the final results under merged run scenarios `[173]` and `[174]`.
- Temporary or diagnostic scenarios: Retained except for the legacy non-spatial sensitivity scenario removed from the spatial release copy.
- External paths: Four relative raster filenames are documented; no absolute paths were visible in the inspected initial-conditions table.
- Clean-machine execution: Not verified.
- Redistribution restrictions: Require review for the ST-Sim libraries and the prepared spatial derivatives.
- Full post-cleaning rerun: Not performed.
