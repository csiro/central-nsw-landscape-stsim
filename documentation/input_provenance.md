# Input provenance

This document records the source datasets, preparation steps, derived inputs, and redistribution questions for the spatial and rainfall inputs used in the ST-Sim models.

The proposed public release model files are:

- `model/NSW_Spatial_release.ssim`: spatial ST-Sim model.
- `model/NSW_Nonspatial_release.ssim`: non-spatial ST-Sim model used for screening and Morris sensitivity analysis.

The unchanged original model libraries are retained internally for provenance.

Externally sourced datasets should normally be obtained from their original custodians. Copies of original source datasets are not intended for redistribution through this repository. Prepared derivatives will be assessed separately for release through the CSIRO Data Access Portal.

## Study-area boundary

### Interim Biogeographic Regionalisation for Australia

- Dataset: Interim Biogeographic Regionalisation for Australia, Version 7, subregions.
- Custodian stated in the historical workflow: Department of Climate Change, Energy, the Environment and Water.
- Source: [IBRA Version 7 subregions](https://datasets.seed.nsw.gov.au/dataset/interim-biogeographic-regionalisation-for-australia-ibra-version-7-subregions)
- Source file used by the reconstruction workflow: `ibra7_subregions.shp`
- Selection: NSW Southwestern Slopes subregions `NSS1` and `NSS2`.
- Redistribution decision: point users to the custodian source unless redistribution permission is confirmed.

### Natural Resource Management Regions

- Dataset: Natural Resource Management Regions.
- Source year stated in the historical workflow: 2020.
- Custodian stated in the historical workflow: Department of Climate Change, Energy, the Environment and Water.
- Source: [Natural Resource Management Regions](https://digital.atlas.gov.au/datasets/natural-resource-management-regions/about)
- Source file used by the reconstruction workflow: `NRM_regions_2020.shp`
- Selection: Central Tablelands and Central West regions.
- Derived boundary: intersection of the selected NRM regions with IBRA subregions `NSS1` and `NSS2`.
- Source licence: Creative Commons Attribution 4.0 International (CC BY 4.0), as recorded in the CSIRO IP due diligence register.
- Attribution: Required. The original source and any modifications must be identified when distributing derived material.
- Distribution approach: Users will be directed to the authoritative source. Inclusion of prepared derivatives in DAP will be determined separately.

## Land use

### Catchment Scale Land Use of Australia

- Dataset: Catchment Scale Land Use of Australia, Update December 2020.
- Custodian stated in the historical workflow: ABARES.
- Source: [Catchment Scale Land Use of Australia](https://www.agriculture.gov.au/abares/aclump/catchment-scale-land-use-of-australia-update-december-2020)
- Source raster used by the reconstruction workflow: `clum_50m1220m.tif`
- Source classification documentation: https://www.agriculture.gov.au/sites/default/files/documents/CLUM_DescriptiveMetadata_December2020.pdf
- Preparation:
  - reprojected and clipped to the study-area boundary;
  - retained selected agricultural, river, and channel classes;
  - converted to vector polygons for the raw-layer reconstruction;
  - detailed classes were grouped to broader modelling classes by rounding source codes down to the nearest multiple of ten.
- Prepared canonical input: `data/intermediate/CLUM_NSS_CTCW_Ag_Riv.tif`
- Regression reference: `data/reference/CLUM_NSS_CTCW_Ag_Riv_reference.tif`
- Source licence: Creative Commons Attribution 4.0 International (CC BY 4.0), as recorded in the CSIRO IP due diligence register.
- Attribution: Required. The original source and any modifications must be identified when distributing derived material.
- Distribution approach: Users will be directed to the authoritative source. Inclusion of prepared derivatives in DAP will be determined separately.

## Vegetation

### National Vegetation Information System

- Dataset: National Vegetation Information System, Version 6.0.
- Product used: Major Vegetation Subgroups.
- Custodian stated in the historical workflow: Department of Agriculture, Water and the Environment.
- Source year stated in the historical workflow: 2020.
- Source file used by the reconstruction workflow: `aus6_0e_mvs`
- Classification reference: [NVIS Major Vegetation Subgroups numeric order](https://www.dcceew.gov.au/sites/default/files/env/pages/ba1d4b30-d46f-42f7-bec2-fac391f26072/files/mvsg60-numeric-order.pdf)
- Preparation:
  - reprojected and clipped to the study area;
  - retained Major Vegetation Subgroup values 8, 9, 10, 18, 19, 47, 48, 53, 59, and 65;
  - vectorised retained cells;
  - merged with the prepared CLUM vector, with CLUM taking precedence in overlapping areas.
* Source licence: Creative Commons Attribution 4.0 International (CC BY 4.0), as recorded in the CSIRO IP due diligence register.
- Attribution: Required. The original source and any modifications must be identified when distributing derived material.
- Distribution approach: Users will be directed to the authoritative source. Inclusion of prepared derivatives in DAP will be determined separately.

## Habitat condition

### Habitat Condition Assessment System

- Dataset: HCAS 3.1, 1988 to 2022 base-model estimate of habitat condition, National Connectivity Index 2.0, and three-year rolling products.
- Citation recorded in the historical workflow: Valavi R, Williams K, Liu N, et al. 2024.
- Source: [HCAS 3.1 collection](https://data.csiro.au/collection/csiro%3A63571v7)
- Source raster used by the reconstruction workflow: `HCAS_VAST_CTW.tif`
- Prepared canonical input: `data/intermediate/HCAS_VAST_NSS_CTCW.tif`
- Preparation:
  - reprojected to the study-area coordinate reference system;
  - clipped to the study area;
  - aligned to the canonical state-raster grid using nearest-neighbour resampling;
  - used to refine generic eucalypt woodland into condition classes.
- Condition thresholds used:
  - at least 0.75: code 21;
  - 0.51 to less than 0.75: code 25;
  - 0.30 to less than 0.51: code 23;
  - 0.16 to less than 0.30: code 24;
  - 0.07 to less than 0.16: code 11;
  - values below 0.07, and woodland pixels without finite HCAS values, retain generic woodland code 20.
- Source licence: Creative Commons Attribution 4.0 International (CC BY 4.0), as recorded in the CSIRO IP due diligence register.
- Attribution: Required. The original source and any modifications must be identified when distributing derived material.
- Distribution approach: Users will be directed to the authoritative source. Inclusion of prepared derivatives in DAP will be determined separately.

## Wetlands

### NSW Wetlands

- Dataset: NSW Wetlands.
- Source year stated in the historical workflow: 2010.
- Custodian stated in the historical workflow: NSW Department of Climate Change, Energy, the Environment and Water.
- Source: [NSW Wetlands](https://datasets.seed.nsw.gov.au/dataset/nsw-wetlands047c7)
- Source file used by the reconstruction workflow: `WetlandsNSW.shp`
- Preparation:
  - reprojected and clipped to the study area;
  - retained features classified as `Floodplain Wetland`;
  - wetland polygons took precedence over underlying land-use polygons;
  - agricultural land use overlapping floodplain wetlands was classified as cropped wetland.
- Source licence: Creative Commons Attribution 4.0 International (CC BY 4.0), as recorded in the CSIRO IP due diligence register.
- Attribution: Required. The original source and any modifications must be identified when distributing derived material.
- Distribution approach: Users will be directed to the authoritative source. Inclusion of prepared derivatives in DAP will be determined separately.

## Salinity

### NSW State-wide Hydrogeological Landscapes

- Dataset: NSW State-wide Hydrogeological Landscapes 2020, First Edition.
- Source year stated in the historical workflow: 2020.
- Custodian stated in the historical workflow: NSW Department of Climate Change, Energy, the Environment and Water.
- Source: [NSW State-wide Hydrogeological Landscapes 2020](https://datasets.seed.nsw.gov.au/dataset/nsw-state-wide-hydrogeological-landscapes-2020-first-edition)
- Source geodatabase used by the reconstruction workflow: `NSW_HGL_2020.gdb`
- Preparation:
  - reprojected and clipped to the study area;
  - retained HGL polygons with `Salt_Load` classified as `High`;
  - assigned `High_Salt=True` only to eligible land-use polygons completely within a high salt-load HGL polygon.
- Prepared ST-Sim salinity stratum:
  - code 101 for selected irrigated CLUM classes;
  - code 299 for other valid classes in the filtered CLUM raster;
  - code 0 for NoData;
  - aligned to the canonical EPSG:28356 state-raster grid using nearest-neighbour resampling.
- Source licence: Creative Commons Attribution 4.0 International (CC BY 4.0), as recorded in the CSIRO IP due diligence register.
- Attribution: Required. The original source and any modifications must be identified when distributing derived material.
- Distribution approach: Users will be directed to the authoritative source. Inclusion of prepared derivatives in DAP will be determined separately.

## River condition

### River Condition Index

- Dataset: River Condition Index.
- Source year stated in the historical workflow: 2022.
- Custodian stated in the historical workflow: NSW Department of Climate Change, Energy, the Environment and Water.
- Source: [River Condition Index](https://datasets.seed.nsw.gov.au/dataset/river-condition-index-rci)
- Prepared source used by the reconstruction workflow: `RCI_CTW_NSS.gpkg`
- Preparation note: the historical workflow states that the RCI layer was accessed through an ESRI web service in QGIS and extracted to a GeoPackage.
- Assignment method:
  - clipped to the study area;
  - applied to river and channel features;
  - where a river polygon intersected multiple RCI polygons, selected the category with the greatest positive-area overlap;
  - calculated overlap areas in Australian Albers, EPSG:3577.
- Source licence: Creative Commons Attribution 4.0 International (CC BY 4.0), as recorded in the CSIRO IP due diligence register.
- Attribution: Required. The original source and any modifications must be identified when distributing derived material.
- Distribution approach: Users will be directed to the authoritative source. Inclusion of prepared derivatives in DAP will be determined separately.

## Travelling Stock Reserves

### Conservation value of NSW Travelling Stock Reserves

- Dataset: Conservation value of NSW Travelling Stock Reserves.
- Source year stated in the historical workflow: 2018.
- Custodian stated in the historical workflow: Department of Regional New South Wales.
- Source: [NSW Travelling Stock Reserves](https://data.nsw.gov.au/data/dataset/travelling-stock-reserves)
- Source layer used by the reconstruction workflow: `LLS_TSR_Conservation2019` from `TSR_Conservation.gdb`
- Preparation:
  - clipped to the study area;
  - retained as geometry;
  - assigned the state class `Eucalypt woodland:TSRs and road reserves`;
  - applied with highest precedence during canonical state-raster generation.
- Prepared canonical input: `data/intermediate/TSRs.gpkg`
- Source licence: Creative Commons Attribution 4.0 International (CC BY 4.0), as recorded in the CSIRO IP due diligence register.
- Attribution: Required. The original source and any modifications must be identified when distributing derived material.
- Distribution approach: Users will be directed to the authoritative source. Inclusion of prepared derivatives in DAP will be determined separately.

## Rainfall

### INDRA annual precipitation observations

- Service identified in the historical workflow: INDRA.
- API host recorded in the historical workflow: `dev.indraweb.io`
- Endpoint recorded in the historical workflow: `/observations/timeslice/annual`
- Variable requested: `precip`.
- Period requested: 1990 to 2020 inclusive.
- Sampling design:
  - generated a 0.5-degree point grid;
  - retained 13 points within the study-area polygon;
  - requested annual precipitation at each point;
  - obtained 31 annual observations at each sampling point.
- Prepared rainfall table: `data/intermediate/rainfall_points_data.csv`
- Security note: the historical rainfall script contained a plaintext API credential. The credential must not be archived or published.
- Provenance limitation: the historical code does not record an INDRA dataset version, formal dataset title, licence, citation, or redistribution terms. These details require confirmation before releasing the rainfall table.
- Rainfall-zone derivation:
  - calculated time-series mean, standard deviation, skewness, linear trend, and lag-one autocorrelation for each sampling location;
  - standardised these features;
  - used agglomerative clustering with Ward linkage and three clusters;
  - assigned Groups 1 to 4 to rainfall zone 101;
  - assigned Groups 5 and 6 to rainfall zone 102;
  - assigned Groups 7 to 13 to rainfall zone 103.
- Prepared spatial input: `data/intermediate/rainfall_secondary_stratum_13_regions.tif`
- Canonical three-zone derivative: `data/reference/rainfall_secondary_stratum_3_zones_reference.tif`
- Rainfall distribution:
  - averaged annual rainfall within each of the three grouped zones;
  - divided each annual value by its zone mean;
  - created the `Historic rainfall` distribution for secondary-stratum IDs 101, 102, and 103;
  - produced 93 distribution rows, comprising 31 years for each of three rainfall zones.
- Canonical distribution reference: `data/reference/rainfall_distribution_3_zones_reference.csv`
- Source licence: CSIRO Data License Agreement.
- Licence status: Recorded in the CSIRO IP due diligence register.
- Redistribution of derived rainfall data: Requires confirmation against the applicable agreement.
- Data contact: indra@csiro.au

## Independent land-cover validation

### Digital Earth Australia Land Cover Classification

- Product: DEA Land Cover Classification.
- Year used: 2020.
- Native resolution stated in the historical workflow: 30 metres.
- Preparation recorded in the historical workflow:
  - multiple raster tiles covering the study area were mosaicked in QGIS 3.28.15 Firenze;
  - tiles were reprojected to GDA94 / MGA Zone 56, EPSG:28356;
  - tiles were merged;
  - the mosaic was clipped to the case-study boundary;
  - the clipped raster was used as the independent reference in `validation/validate_dea_landcover.py`.
- Source licence: Creative Commons Attribution 4.0 International (CC BY 4.0), as recorded in the CSIRO IP due diligence register.
- Attribution: Required. The original source and any modifications must be identified when distributing derived material.
- Distribution approach: Users will be directed to the authoritative source. Inclusion of prepared derivatives in DAP will be determined separately.

## Canonical study-derived inputs

The following files are study-derived inputs or regression references rather than unmodified external source datasets:

- `data/reference/state_class_vector_reference.gpkg`
- `data/reference/state_class_reference_epsg4283.tif`
- `data/reference/state_class_reference_epsg28356.tif`
- `data/reference/CLUM_NSS_CTCW_Ag_Riv_reference.tif`
- `data/reference/rainfall_secondary_stratum_3_zones_reference.tif`
- `data/reference/rainfall_distribution_3_zones_reference.csv`

Release of each derived file remains subject to the licence and redistribution conditions of its source datasets.

### Outstanding provenance and release checks

The following checks must be resolved before the public DAP release:

- Confirm the authoritative INDRA dataset title, version, citation, licence, and
  redistribution conditions.
- Confirm whether `rainfall_points_data.csv` may be redistributed.
- Confirm redistribution conditions for the prepared HCAS subset.
- Confirm redistribution conditions for the filtered CLUM raster and its
  regression reference.
- Confirm redistribution conditions for the clipped TSR GeoPackage.
- Confirm whether the prepared DEA validation mosaic may be redistributed.
- Confirm whether the study-derived state-class vector and regression rasters
  may be released under the proposed DAP licence.
- Record source-file access dates and checksums where these can be recovered.
- Record the final DAP inclusion decision for each prepared derivative.

Original externally sourced datasets will not be redistributed. Users will be
directed to the authoritative custodian sources.