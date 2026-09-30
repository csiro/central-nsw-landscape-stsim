"""
Reconstruct the classified spatial dataset from available source layers.

This workflow documents the derivation of the archived classified vector.
It is retained for provenance and method transparency. The reconstructed
vector does not replace the archived classified vector used for exact
model-input generation.

Important
---------
The historical CLUM extraction reprojects the continental source raster
before clipping it to the case-study area. This operation is
memory-intensive and may exceed available system memory. The prepared
filtered CLUM raster in data/intermediate can be used to resume the
reconstruction from later cells.

Run generate_model_inputs.py to reproduce the spatial model inputs used
in the paper.
"""

# %% Package import

from pathlib import Path

import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
import rioxarray as rio
from rasterio.enums import Resampling
from rasterio.features import shapes
from shapely.geometry import shape

# %% Run configuration

MAKE_PLOTS = False

# Historical intermediate class retained in the reference raster.
#
# Code 20 represents NVIS eucalypt woodland pixels that were not
# assigned to a condition-specific woodland subclass through HCAS.
#
# This code was present in the raster used for ST-Sim modelling and
# validation, but it is not included in the current pixels.csv.

GENERIC_WOODLAND_CODE = 20

# %% File path configuration

PROJECT_ROOT = (
    Path(__file__)
    .resolve()
    .parents[1]
)
print(f"Project root: {PROJECT_ROOT}")

DATA_DIR = PROJECT_ROOT / "data"
RAW_DIR = DATA_DIR / "raw"
INTERMEDIATE_DIR = DATA_DIR / "intermediate"
PROCESSED_DIR = DATA_DIR / "processed"
LOOKUP_DIR = PROJECT_ROOT / "lookups"
FIGURE_DIR = PROJECT_ROOT / "figures"

REFERENCE_DIR = DATA_DIR / "reference"

STATE_VECTOR_REFERENCE = (
    REFERENCE_DIR
    / "state_class_vector_reference.gpkg"
)

STATE_RASTER_REFERENCE_4283 = (
    REFERENCE_DIR
    / "state_class_reference_epsg4283.tif"
)

for directory in [INTERMEDIATE_DIR, PROCESSED_DIR, FIGURE_DIR]:
    directory.mkdir(parents=True, exist_ok=True)
    
# Raw spatial inputs
IBRA_SUBREGIONS = (RAW_DIR / "IBRA7_subregions" / "ibra7_subregions.shp")
NRM_REGIONS = (RAW_DIR / "NRM_regions_2020" / "NRM_regions_2020.shp")
CLUM_RASTER = (RAW_DIR / "geotiff_clum_50m1220m" / "geotiff_clum_50m1220m" / "clum_50m1220m.tif")
NVIS_RASTER = (RAW_DIR / "GRID_NVIS6_0_AUST_EXT_MVS" / "aus6_0e_mvs")
WETLANDS_RAW = (RAW_DIR / "WetlandsNSW.shp")
HGL_GDB = (RAW_DIR / "nswhgl2020" / "NSW_HGL_2020.gdb")
RCI_RAW = RAW_DIR / "RCI_CTW_NSS.gpkg"
TSR_GDB = RAW_DIR / "TSR_Conservation.gdb"

# Lookup tables
PIXEL_MAP_CSV = LOOKUP_DIR / "pixels.csv"

BOUNDARY_GPKG = INTERMEDIATE_DIR / "NSS_CTCW.gpkg"   

CLUM_AG_RIV_TIF = INTERMEDIATE_DIR / "CLUM_NSS_CTCW_Ag_Riv.tif"
CLUM_AG_RIV_VECTOR = INTERMEDIATE_DIR / "Vectorised_CLUM_NSS_CTCW_Ag_Riv.gpkg"
CLUM_AG_RIV_FINAL = INTERMEDIATE_DIR / "Vectorised_CLUM_NSS_CTCW_Ag_Riv_Final.gpkg"

NVIS_CLIPPED_TIF = INTERMEDIATE_DIR / "NVIS_NSS_CTCW.tif"
NVIS_EUC_VECTOR = INTERMEDIATE_DIR / "Vectorised_NVIS_NSS_CTCW_Euc_only.gpkg"

CLUM_NVIS_MERGED = INTERMEDIATE_DIR / "Vectorised_NSS_CTCW_Ag_Riv_Euc.gpkg"
CLUM_NVIS_MERGED_FINAL = INTERMEDIATE_DIR / "Vectorised_NSS_CTCW_Ag_Riv_Euc_Final.gpkg"

WETLANDS_CLIPPED = INTERMEDIATE_DIR / "Wetlands_NSS_CTCW.gpkg"
FLOODPLAIN_WETLANDS = INTERMEDIATE_DIR / "CTW_NSS_FWL.gpkg"
LANDUSE_WETLANDS = INTERMEDIATE_DIR / "Vectorised_NSS_CTCW_Wetlands_Ag_Riv_Euc.gpkg"

STATE_RASTER_TIF = (PROCESSED_DIR / "SWS_state_class_epsg4283.tif")
STRATUM_RASTER_TIF = PROCESSED_DIR / "SWS_stratum_90m.tif"
STATE_RASTER_MGA56_TIF = (PROCESSED_DIR / "SWS_state_class_epsg28356.tif")
STRATUM_RASTER_MGA56_TIF = PROCESSED_DIR / "SWS_stratum_90m_MGA56.tif"
SALINITY_STRATUM_TIF = PROCESSED_DIR / "SWS_salinity_stratum_MGA56.tif"

HGL_CLIPPED = INTERMEDIATE_DIR / "NSS_CTCW_HGL.gpkg"
LANDUSE_SALINITY = INTERMEDIATE_DIR / "Vectorised_NSS_CTCW_Wetlands_Ag_Riv_Euc_Sal.gpkg"
RCI_CLIPPED = INTERMEDIATE_DIR / "RCI_CTW_NSS_clipped.gpkg"
LANDUSE_SALINITY_RCI = INTERMEDIATE_DIR / "Vectorised_NSS_CTCW_Wetlands_Ag_Riv_Euc_Sal_RCI.gpkg"

TSRS_CLIPPED = INTERMEDIATE_DIR / "TSRs.gpkg"
CLASSIFIED_BASE_VECTOR = (INTERMEDIATE_DIR  / "Vectorised_NSS_CTCW_state_classes.gpkg")

## Prepared HCAS-VAST input.
##
## The continental HCAS-VAST dataset was clipped to the case-study
## area in QGIS before use because the full dataset was too large to
## manipulate efficiently within this workflow. The prepared raster is
## aligned to the study-area CRS and is treated as a required derived
## input for exact reproduction.

HCAS_VAST_CLIPPED = INTERMEDIATE_DIR / "HCAS_VAST_NSS_CTCW.tif"

# %% Input check
REQUIRED_INPUTS = [
    IBRA_SUBREGIONS,
    NRM_REGIONS,
    CLUM_RASTER,
    NVIS_RASTER,
    WETLANDS_RAW,
    HGL_GDB,
    RCI_RAW,
    TSR_GDB,
    HCAS_VAST_CLIPPED,
    PIXEL_MAP_CSV,
]

missing_inputs = [
    path for path in REQUIRED_INPUTS
    if not path.exists()
]

if missing_inputs:
    formatted_paths = "\n".join(
        f"  - {path}" for path in missing_inputs
    )
    raise FileNotFoundError(
        "Required input files or directories were not found:\n"
        f"{formatted_paths}"
    )    
    
# %%Spatial data assembly
# Spatial data file assembly for ST-Sim State class stratum raster

# Datasets included:
# Catchment Scale Land Use of Australia (CLUM) (ABARES (2021) Catchment Scale Land Use of Australia – Update December 2020, https://www.agriculture.gov.au/abares/aclump/catchment-scale-land-use-of-australia-update-december-2020)
# National Vegetation Information System (NVIS) (Department of Agriculture, Water and the Environment (2020) National Vegetation Information Systems V6.0)
# Habitat Condition Assessment System (HCAS) (Valavi R, Williams K, Liu N, et al (2024) HCAS 3.1 (1988-2022) base model estimate of habitat condition (90m grid), National Connectivity Index (NCI) 2.0, 3-year average annually rolling epochs of HCAS and NCI from 1990 to 2022 for continental Australia. 1.64 TB, https://data.csiro.au/collection/csiro%3A63571v7)
# NSW Travelling Stock Reserves (Department of Regional New South Wales (2018) Conservation value of NSW Travelling Stock Reserves (TSRs), https://data.nsw.gov.au/data/dataset/travelling-stock-reserves)
# NSW Wetlands (NSW Department of Climate Change, Energy, the Environment and Water (2010) NSW Wetlands, https://datasets.seed.nsw.gov.au/dataset/nsw-wetlands047c7)
# River Condition Index (NSW Department of Climate Change, Energy, the Environment and Water (2022) River Condition Index (RCI), https://datasets.seed.nsw.gov.au/dataset/river-condition-index-rci)
# NSW Hydrogeological Landscapes (NSW Department of Climate Change, Energy, the Environment and Water (2020) NSW State-wide Hydrogeological Landscapes 2020 (First Edition), https://datasets.seed.nsw.gov.au/dataset/nsw-state-wide-hydrogeological-landscapes-2020-first-edition)

# %% Creating case study boundary
# Using IBRA subregions dataset: (Department of Climate Change, Energy, the Environment, and Water (2016) Interim Biogeographic Regionalisation for Australia (IBRA), Version 7 (Subregions), 
# https://datasets.seed.nsw.gov.au/dataset/interim-biogeographic-regionalisation-for-australia-ibra-version-7-subregions)

# Import IBRA shapefile
IBRA = gpd.read_file(IBRA_SUBREGIONS)

# Extract NSW Southwestern Slopes region
NSS = IBRA.loc[(IBRA["SUB_CODE_6"] == "NSS1") | (IBRA["SUB_CODE_6"] == "NSS2")]

# Plot
if MAKE_PLOTS:
    NSS.plot(edgecolor = "black", color = "none", figsize = (10,10))
    plt.show()

# Using NRM regions dataset: (Department of Climate Change, Energy, the Environment, and Water (2020) Natural Resource Management Regions, 
# https://digital.atlas.gov.au/datasets/natural-resource-management-regions/about)

# Import NRM shapefile
NRM = gpd.read_file(NRM_REGIONS)

# Extract Central Tablelands and Central West regions
NRM_CTCW = NRM.loc[(NRM["NRM_REGION"] == "Central Tablelands") | (NRM["NRM_REGION"] == "Central West")]

# Plot
if MAKE_PLOTS:
    NRM_CTCW.plot(edgecolor = "black", color = "none", figsize = (10,10))
    plt.show()

# Check and align CRS
print("NSS", NSS.crs)
print("NRM_CTCW", NRM_CTCW.crs)

# reproject CRS if needed
# data = data.to_crs("EPSG:XXXX")
# Create subset of NRM and NSS

NSS_CTCW = gpd.overlay(NSS, NRM_CTCW, how="intersection",)

# Retain only the geometry because this file is used as a clipping boundary.
NSS_CTCW = (NSS_CTCW[["geometry"]]
    .dissolve()
    .reset_index(drop=True))

# Remove an output left by an earlier or failed test run.
if BOUNDARY_GPKG.exists():
    BOUNDARY_GPKG.unlink()

NSS_CTCW.to_file(BOUNDARY_GPKG, driver="GPKG",)

# This boundary file is used to extract data from all subsequent datasets

# %% CLUM
# Open boundary file
NSS_CTCW = gpd.read_file(BOUNDARY_GPKG)
# Open CLUM dataset
# Might be easier to work with in QGIS

CLUM = rio.open_rasterio(CLUM_RASTER)
# Check crs
print("CLUM", CLUM.rio.crs)
print("NSS_CTCW", NSS_CTCW.crs)
# Reproject if necessary
if CLUM.rio.crs != NSS_CTCW.crs:
    CLUM = CLUM.rio.reproject(NSS_CTCW.crs)
# Clip raster to geopackage extent
CLUM_NSS_CTCW = CLUM.rio.clip(NSS_CTCW.geometry)

# CLUM only used for agriculture or rivers - filter out other values

# Retain CLUM classes used to reconstruct agricultural, intensive land
# use, and river features. Other source classes are assigned NoData.

CLUM_VALUES_TO_RETAIN = {
    210,
    320,
    321,
    322,
    325,
    330,
    335,
    340,
    341,
    342,
    346,
    348,
    349,
    350,
    420,
    430,
    440,
    441,
    442,
    449,
    450,
    453,
    454,
    511,
    512,
    630,
    640,
}

clum_nodata = CLUM_NSS_CTCW.rio.nodata

if clum_nodata is None:
    clum_nodata = -9999

# Convert to NumPy array and mask
raster_data = CLUM_NSS_CTCW.values
masked_data = np.where(np.isin(raster_data, list(CLUM_VALUES_TO_RETAIN)), raster_data, clum_nodata)

# Create a new raster object with the masked data
masked_raster = CLUM_NSS_CTCW.copy()
masked_raster.values = masked_data

# Set NoData value explicitly
masked_raster.rio.write_nodata(clum_nodata, inplace=True)

# Save the filtered CLUM raster.
if CLUM_AG_RIV_TIF.exists():
    CLUM_AG_RIV_TIF.unlink()

masked_raster.rio.to_raster(CLUM_AG_RIV_TIF)

# Converting to vector data for easier assembly

def raster_to_vector(raster_path, output_vector_path):
    with rasterio.open(raster_path) as src:
        image = src.read(1)  # Read first band
        mask = image != src.nodata  # Mask out NoData values
        transform = src.transform  # Get affine transformation

        # Convert raster to polygons
        polygons = [
            {"geometry": shape(geom), "value": value}
            for geom, value in shapes(image, mask=mask, transform=transform)
        ]

    # Convert to GeoDataFrame
    gdf = gpd.GeoDataFrame(polygons, crs=src.crs)
    
    # Save to file
    if output_vector_path.exists():
        output_vector_path.unlink()
    
    gdf.to_file(output_vector_path, driver="GPKG",)
    print(f"Saved vectorised raster to {output_vector_path}")

# Convert raster to vector
raster_to_vector(CLUM_AG_RIV_TIF, CLUM_AG_RIV_VECTOR)
# Reduce CLUM categories to broader categories suitable for modelling state classes

# Bin pixel values to broader categories
vector_data = gpd.read_file(CLUM_AG_RIV_VECTOR)
vector_data["value"] = (vector_data["value"] // 10) * 10

# Save the binned CLUM vector.

if CLUM_AG_RIV_FINAL.exists():
    CLUM_AG_RIV_FINAL.unlink()

vector_data.to_file(CLUM_AG_RIV_FINAL, driver="GPKG",)

# %% NVIS
# Open boundary file
NSS_CTCW = gpd.read_file(BOUNDARY_GPKG)
# Open NVIS Major Vegetation Subgroups (MVS) dataset
# This is an ESRI format dataset - steps here to extract and save to accessible raster
# Might be easier to work with in QGIS

NVIS = rio.open_rasterio(NVIS_RASTER)

if NVIS.rio.crs is None:
    raise ValueError("NVIS raster has no CRS defined.")

if NSS_CTCW.crs is None:
    raise ValueError("Case-study boundary has no CRS defined.")

# Reproject NVIS to the boundary CRS if required.
if NVIS.rio.crs != NSS_CTCW.crs:
    NVIS = NVIS.rio.reproject(
        NSS_CTCW.crs,
        resampling=Resampling.nearest,
    )

# Clip NVIS to the case-study boundary.
NVIS_NSS_CTCW = NVIS.rio.clip(
    NSS_CTCW.geometry,
    crs=NSS_CTCW.crs,
    drop=True,
)

# Save the clipped NVIS raster.
if NVIS_CLIPPED_TIF.exists():
    NVIS_CLIPPED_TIF.unlink()

NVIS_NSS_CTCW.rio.to_raster(NVIS_CLIPPED_TIF)

# NVIS used only for Eucalypt woodland - filter out other values - data from here:
# https://www.dcceew.gov.au/sites/default/files/env/pages/ba1d4b30-d46f-42f7-bec2-fac391f26072/files/mvsg60-numeric-order.pdf

# Vectorise NVIS dataset

def raster_to_vector_filtered(raster_path, output_vector_path, allowed_values):
    with rasterio.open(raster_path) as src:
        image = src.read(1)
        mask = (image != src.nodata) & (np.isin(image, allowed_values))
        transform = src.transform

        polygons = [
            {"geometry": shape(geom), "value": value}
            for geom, value in shapes(image, mask=mask, transform=transform)
            if value in allowed_values
        ]

    gdf = gpd.GeoDataFrame(polygons, crs=src.crs)
    if output_vector_path.exists():
        output_vector_path.unlink()

    gdf.to_file(output_vector_path, driver="GPKG",)
    print(f"Saved filtered vectorized raster to {output_vector_path}")

raster_to_vector_filtered(
    NVIS_CLIPPED_TIF,
    NVIS_EUC_VECTOR,
    allowed_values=[8, 9, 10, 18, 19, 47, 48, 53, 59, 65] # Filter out non-Eucalypt woodland
)

# %% Merge CLUM and NVIS filtered datasets

# Define attribute descriptions from CLUM and NVIS metadata
ATTRIBUTE_DESCRIPTIONS = {
    8: "Eucalyptus woodlands with a shrubby understorey",
    9: "Eucalyptus woodlands with a tussock grass understorey",
    19: "Eucalyptus low open woodlands with tussock grass",
    47: "Eucalyptus open woodlands with shrubby understorey",
    48: "Eucalyptus open woodlands with a grassy understorey",
    59: "Eucalyptus woodlands with ferns, herbs, sedges, rushes or wet tussock grassland",
    65: "Eucalyptus woodlands with a chenopod or samphire understorey",
    210: "Grazing native vegetation",
    320: "Grazing modified pastures",
    330: "Cropping",
    340: "Perennial horticulture",
    350: "Seasonal horticulture",
    420: "Grazing irrigated modified pastures",
    430: "Irrigated cropping",
    440: "Irrigated perennial horticulture",
    450: "Irrigated seasonal horticulture",
    510: "Intensive horticulture",
    630: "River",
    640: "Channel/aqueduct",
}


def get_description(value):
    """Return the description associated with a land-cover value."""
    return ATTRIBUTE_DESCRIPTIONS.get(value, "Unknown")


def merge_vectors_with_precedence(
    primary_path,
    secondary_path,
    output_path,
):
    """
    Merge vector datasets while giving the primary dataset precedence.

    Areas in the secondary dataset that overlap the primary dataset are
    removed before the two datasets are combined.
    """
    primary_gdf = gpd.read_file(primary_path)
    secondary_gdf = gpd.read_file(secondary_path)

    if primary_gdf.crs is None or secondary_gdf.crs is None:
        raise ValueError(
            "The primary or secondary vector dataset has no CRS defined."
        )

    # Align the secondary dataset to the primary dataset CRS.
    if secondary_gdf.crs != primary_gdf.crs:
        secondary_gdf = secondary_gdf.to_crs(primary_gdf.crs)

    # Remove missing, empty, or invalid primary geometries before unioning.
    primary_valid = (
        primary_gdf.geometry.notna()
        & ~primary_gdf.geometry.is_empty
        & primary_gdf.geometry.is_valid
    )
    primary_gdf = primary_gdf.loc[primary_valid].copy()

    # Combine the primary geometries into one geometry.
    primary_union = primary_gdf.geometry.union_all()

    # Remove areas of the secondary dataset overlapped by the primary dataset.
    secondary_gdf["geometry"] = (
        secondary_gdf.geometry.difference(primary_union)
    )

    # Remove geometries made missing, empty, or invalid by the difference.
    secondary_valid = (
        secondary_gdf.geometry.notna()
        & ~secondary_gdf.geometry.is_empty
        & secondary_gdf.geometry.is_valid
    )
    secondary_gdf = secondary_gdf.loc[secondary_valid].copy()

    # Add a common description field.
    primary_gdf["attribute_desc"] = (
        primary_gdf["value"].map(get_description)
    )
    secondary_gdf["attribute_desc"] = (
        secondary_gdf["value"].map(get_description)
    )

    # Retain a common schema before concatenating.
    output_columns = [
        "value",
        "attribute_desc",
        "geometry",
    ]
    primary_gdf = primary_gdf[output_columns]
    secondary_gdf = secondary_gdf[output_columns]

    merged_gdf = gpd.GeoDataFrame(
        pd.concat(
            [primary_gdf, secondary_gdf],
            ignore_index=True,
        ),
        geometry="geometry",
        crs=primary_gdf.crs,
    )

    # Remove an output from an earlier test run.
    if output_path.exists():
        output_path.unlink()

    merged_gdf.to_file(
        output_path,
        driver="GPKG",
    )

    print(
        f"Saved merged vector file to {output_path}"
    )


# Merge CLUM and NVIS, giving CLUM precedence.
merge_vectors_with_precedence(
    primary_path=CLUM_AG_RIV_FINAL,
    secondary_path=NVIS_EUC_VECTOR,
    output_path=CLUM_NVIS_MERGED,
)


# Final geometry clean-up
NSS_CTCW_ARE = gpd.read_file(CLUM_NVIS_MERGED)

valid_geometry = (
    NSS_CTCW_ARE.geometry.notna()
    & ~NSS_CTCW_ARE.geometry.is_empty
    & NSS_CTCW_ARE.geometry.is_valid
)

cleaned_gdf = NSS_CTCW_ARE.loc[
    valid_geometry
].copy()

removed_count = len(NSS_CTCW_ARE) - len(cleaned_gdf)

print(
    f"Removed {removed_count} features with "
    "missing, empty, or invalid geometries."
)

# Remove the previous cleaned output before writing.
if CLUM_NVIS_MERGED_FINAL.exists():
    CLUM_NVIS_MERGED_FINAL.unlink()

cleaned_gdf.to_file(
    CLUM_NVIS_MERGED_FINAL,
    driver="GPKG",
)

print(
    f"Cleaned vector file saved to "
    f"{CLUM_NVIS_MERGED_FINAL}"
)

print("Merged feature count:", len(NSS_CTCW_ARE))
print("Cleaned feature count:", len(cleaned_gdf))
print("Output CRS:", cleaned_gdf.crs)
print(
    "Output geometry types:",
    cleaned_gdf.geometry.geom_type.value_counts().to_dict(),
)

# %% Wetlands
# Open boundary file
NSS_CTCW = gpd.read_file(BOUNDARY_GPKG)
# Open wetlands datafile

wetlands = gpd.read_file(WETLANDS_RAW)

# Align CRS
if wetlands.crs != NSS_CTCW.crs:
    wetlands = wetlands.to_crs(NSS_CTCW.crs)

# Clip wetlands to study region
wetlands_NSS_CTCW = gpd.clip(wetlands, NSS_CTCW,)

if WETLANDS_CLIPPED.exists():
    WETLANDS_CLIPPED.unlink()

wetlands_NSS_CTCW.to_file(WETLANDS_CLIPPED, driver="GPKG",)

# Filter to Floodplain Wetlands

wetlands_NSS_CTCW = gpd.read_file(WETLANDS_CLIPPED)
FWL = wetlands_NSS_CTCW.loc[wetlands_NSS_CTCW["GROUP_"] == "Floodplain Wetland"]

if FWL.empty:
    raise ValueError(
        "No floodplain wetlands found after filtering the wetlands dataset.")

if FLOODPLAIN_WETLANDS.exists():
    FLOODPLAIN_WETLANDS.unlink()

FWL.to_file(FLOODPLAIN_WETLANDS, driver="GPKG",)

# Merge Wetlands with existing dataset, wetlands take priority
merged = gpd.read_file(CLUM_NVIS_MERGED_FINAL)  # existing dataset
wetlands = gpd.read_file(FLOODPLAIN_WETLANDS)

# Align CRS
if merged.crs != wetlands.crs:
    wetlands = wetlands.to_crs(merged.crs)

# Merge
merged = gpd.overlay(merged, wetlands, how="union")

# Create new Cropped wetland category to align with Wetland:Dry cropping state class

agriculture_values = {210, 320, 330, 430, 350, 340, 440, 420, 450}

is_wetland = merged["GROUP_"] == "Floodplain Wetland"
is_agriculture = merged["value"].isin(agriculture_values)

merged.loc[is_wetland, "attribute_desc"] = "Wetland"
merged.loc[is_wetland & is_agriculture, "attribute_desc"] = "Cropped Wetland"

# Save the reconstructed land-use vector with wetlands.

if LANDUSE_WETLANDS.exists():
    LANDUSE_WETLANDS.unlink()

merged.to_file(LANDUSE_WETLANDS, driver="GPKG",)

# %% Salinity
# Overlay high-salinity zones from the Hydrogeological Landscapes
# dataset onto the reconstructed land-use vector.
#
# Historical rule:
# High_Salt is True only when an eligible land-use polygon is
# completely within an HGL polygon classified as High salt load.
#
# This section belongs to the documented raw-layer reconstruction
# pathway. It does not generate the canonical model input.
# Historical salinity assignment:
#
# Assign High_Salt=True to eligible land-use polygons that are
# completely within an HGL polygon classified as High salt load.
#
# This reproduces the historical high-salinity pixel total closely.
# Residual pixel-level differences reflect differences between the
# reconstructed and historical pre-salinity vector geometries.

# Load hydrogeology dataset and clip to case study
NSW_HGL = gpd.read_file(HGL_GDB)

NSS_CTCW = gpd.read_file(BOUNDARY_GPKG)

# Check crs
print("NSW_HGL", NSW_HGL.crs)
print("NSS_CTCW", NSS_CTCW.crs)

# Align CRS
if NSW_HGL.crs != NSS_CTCW.crs:
    NSW_HGL = NSW_HGL.to_crs(NSS_CTCW.crs)

# Clip to case study area
NSS_CTCW_HGL = gpd.clip(NSW_HGL, NSS_CTCW)

# Save the clipped HGL vector

if HGL_CLIPPED.exists():
    HGL_CLIPPED.unlink()

NSS_CTCW_HGL.to_file(HGL_CLIPPED, driver="GPKG",)

# Load datasets
NSS_CTCW_AREW = gpd.read_file(LANDUSE_WETLANDS)
NSS_CTCW_HGL = gpd.read_file(HGL_CLIPPED)

# Reproject HGL to match landuse CRS (assume EPSG:4283 target)
if NSS_CTCW_HGL.crs != NSS_CTCW_AREW.crs:
    NSS_CTCW_HGL = NSS_CTCW_HGL.to_crs(NSS_CTCW_AREW.crs)

print(f"Original high salinity count: {NSS_CTCW_HGL[NSS_CTCW_HGL['Salt_Load'] == 'High'].shape[0]}")

# Keep only agricultural and river land uses
SALINITY_ELIGIBLE_DESCRIPTIONS = {
    "Cropping",
    "Grazing modified pastures",
    "Grazing irrigated modified pastures",
    "Irrigated perennial horticulture",
    "Irrigated cropping",
    "Seasonal horticulture",
    "Perennial horticulture",
    "Intensive horticulture",
    "River",
    "Channel/aqueduct",
    "Cropped Wetland",
}

salinity_eligible = NSS_CTCW_AREW.loc[
    NSS_CTCW_AREW["attribute_desc"].isin(
        SALINITY_ELIGIBLE_DESCRIPTIONS
    )
].copy()

# Keep only high-salinity polygons
high_salt = NSS_CTCW_HGL[NSS_CTCW_HGL["Salt_Load"] == "High"]

# Historical spatial relation: the complete eligible polygon must be
# within a High salt-load HGL polygon.

high_salt = high_salt.loc[
    high_salt.geometry.notna()
    & ~high_salt.geometry.is_empty
    & high_salt.geometry.is_valid,
    ["geometry"],
].copy()

if high_salt.empty:
    raise ValueError(
        "No valid High salt-load HGL polygons remain after filtering."
    )

salinity_matches = gpd.sjoin(
    salinity_eligible[["geometry"]],
    high_salt,
    how="inner",
    predicate="within",
)

# Flag polygons in full dataset
matched_landuse_indices = salinity_matches.index.unique()

NSS_CTCW_AREW["High_Salt"] = (
    NSS_CTCW_AREW.index.isin(matched_landuse_indices)
)

if NSS_CTCW_AREW["High_Salt"].isna().any():
    raise ValueError(
        "High_Salt contains missing values after salinity assignment."
    )

ineligible_high_salt = (
    NSS_CTCW_AREW["High_Salt"]
    & ~NSS_CTCW_AREW["attribute_desc"].isin(
        SALINITY_ELIGIBLE_DESCRIPTIONS
    )
)

if ineligible_high_salt.any():
    raise ValueError(
        "High_Salt was assigned to one or more ineligible "
        "land-use features."
    )

print(
    "Eligible land-use features:",
    f"{len(salinity_eligible):,}",
)
print(
    "Features assigned High_Salt=True:",
    f"{NSS_CTCW_AREW['High_Salt'].sum():,}",
)

# Save result
if LANDUSE_SALINITY.exists():
    LANDUSE_SALINITY.unlink()

NSS_CTCW_AREW.to_file(
    LANDUSE_SALINITY,
    driver="GPKG",
)

print(
    "Reconstructed land-use vector with historical salinity "
    f"assignment written to: {LANDUSE_SALINITY}"
)

# %% River Condition Index
# Overlay River Condition Index (RCI) data onto the merged land use + salinity dataset
# Assigns RCI categories to river and channel/aqueduct polygons and leaves all other land use polygons unchanged

# Load RCI dataset and clip to case study area
NSS_CTCW = gpd.read_file(BOUNDARY_GPKG)
RCI = gpd.read_file(RCI_RAW) # This is ESRI webserver data from the NSW SEED Portal - connected using QGIS, extracted and saved as a geopackage

# Reproject if needed
if RCI.crs != NSS_CTCW.crs:
    RCI = RCI.to_crs(NSS_CTCW.crs)

# Clip to case study boundary
RCI = gpd.overlay(RCI, NSS_CTCW, how="intersection", keep_geom_type=True,)

if RCI_CLIPPED.exists():
    RCI_CLIPPED.unlink()

RCI.to_file( RCI_CLIPPED, driver="GPKG",)

# Load in-progress vector file
NSS_CTCW_AREW_S = gpd.read_file(LANDUSE_SALINITY)
    
# Filter to river features
Rivers = NSS_CTCW_AREW_S[NSS_CTCW_AREW_S["attribute_desc"].isin(["River", "Channel/aqueduct"])]

if Rivers.empty:
    raise ValueError("No river or channel/aqueduct features found for RCI assignment.")

# Historical source data contain river polygons that intersect more
# than one RCI polygon, including matches with conflicting categories.
# Resolve these cases by selecting the category with the greatest
# positive-area overlap. This avoids dependence on source row order.

# Assign RCI categories using maximum area of overlap.
#
# A river polygon may intersect more than one RCI polygon. Where this
# occurs, assign the category from the RCI polygon covering the
# largest area of the river polygon.
#
# Calculate overlap areas in Australian Albers because area should
# not be calculated directly in the geographic source CRS.

AREA_CRS = "EPSG:3577"

rivers_for_rci = Rivers[
    ["geometry"]
].copy()

rivers_for_rci["_river_index"] = (
    rivers_for_rci.index
)

rci_for_assignment = RCI[
    ["RCI_category", "geometry"]
].copy()

# Remove RCI features that cannot support a valid area intersection.

valid_rci_geometry = (
    rci_for_assignment.geometry.notna()
    & ~rci_for_assignment.geometry.is_empty
    & rci_for_assignment.geometry.is_valid
)

rci_for_assignment = rci_for_assignment.loc[
    valid_rci_geometry
].copy()

if rci_for_assignment.empty:
    raise ValueError(
        "No valid RCI polygons remain for river-condition assignment."
    )

# Project temporary copies for area calculation.

rivers_projected = rivers_for_rci.to_crs(
    AREA_CRS
)

rci_projected = rci_for_assignment.to_crs(
    AREA_CRS
)

# Identify candidate river-RCI pairs.

rci_candidates = gpd.sjoin(
    rivers_projected,
    rci_projected[
        ["RCI_category", "geometry"]
    ],
    how="left",
    predicate="intersects",
)

matched_candidates = rci_candidates.loc[
    rci_candidates["index_right"].notna()
].copy()

if matched_candidates.empty:
    raise ValueError(
        "No river features intersect the RCI dataset."
    )

# Retrieve the matching RCI geometry for each candidate row.

matched_rci_indices = (
    matched_candidates["index_right"]
    .astype(rci_projected.index.dtype)
)

left_geometries = (
    matched_candidates.geometry
    .reset_index(drop=True)
)

right_geometries = gpd.GeoSeries(
    rci_projected.geometry.loc[
        matched_rci_indices
    ].to_numpy(),
    crs=AREA_CRS,
).reset_index(drop=True)

# Calculate the polygon intersection area for each candidate match.

matched_candidates["overlap_area_m2"] = (
    left_geometries
    .intersection(right_geometries)
    .area
    .to_numpy()
)

# Exclude boundary-only contacts and empty intersections.

positive_overlap = matched_candidates.loc[
    matched_candidates["overlap_area_m2"] > 0
].copy()

if positive_overlap.empty:
    raise ValueError(
        "River and RCI features have no positive-area overlaps."
    )

# Sort each river's candidate matches from greatest to least overlap.
#
# index_right provides deterministic ordering if two source RCI
# features produce exactly equal overlap areas.

resolved_rci = (
    positive_overlap
    .sort_values(
        by=[
            "_river_index",
            "overlap_area_m2",
            "index_right",
        ],
        ascending=[
            True,
            False,
            True,
        ],
    )
    .drop_duplicates(
        subset="_river_index",
        keep="first",
    )
)

# Build a one-category-per-river lookup.

rci_category_by_river = (
    resolved_rci
    .set_index("_river_index")[
        "RCI_category"
    ]
)

if rci_category_by_river.index.has_duplicates:
    raise ValueError(
        "RCI resolution produced duplicate river indices."
    )

unknown_river_indices = (
    rci_category_by_river.index.difference(
        Rivers.index
    )
)

if not unknown_river_indices.empty:
    raise ValueError(
        "RCI resolution produced indices that are not present "
        "in the source river features."
    )

if rci_category_by_river.isna().any():
    raise ValueError(
        "One or more resolved river features have a missing "
        "RCI category."
    )

# Initialise every feature as having no assigned RCI category, then
# assign the resolved value to matched river features.

NSS_CTCW_AREW_S["RCI_category"] = pd.Series(
    "None",
    index=NSS_CTCW_AREW_S.index,
    dtype="object",
)

NSS_CTCW_AREW_S.loc[
    rci_category_by_river.index,
    "RCI_category",
] = rci_category_by_river

unmatched_river_count = (
    len(Rivers) - len(rci_category_by_river)
)

print(
    "RCI assignment complete:",
    f"{len(rci_category_by_river):,} matched; "
    f"{unmatched_river_count:,} unmatched."
)

# Save the reconstructed land-use vector with salinity and RCI.

if LANDUSE_SALINITY_RCI.exists():
    LANDUSE_SALINITY_RCI.unlink()

NSS_CTCW_AREW_S.to_file(LANDUSE_SALINITY_RCI, driver="GPKG",)


# %% Assign base ST-Sim state classes

# Assign state classes before the HCAS and TSR raster overlays.
#
# These rules reproduce the classifications used to create the
# historical ST-Sim input. Generic eucalypt woodland is refined
# later using HCAS. TSRs are applied later with highest precedence.

classified_base = gpd.read_file(
    LANDUSE_SALINITY_RCI
)

required_columns = {
    "attribute_desc",
    "High_Salt",
    "RCI_category",
    "geometry",
}

missing_columns = (
    required_columns
    - set(classified_base.columns)
)

if missing_columns:
    raise ValueError(
        "The assembled vector is missing columns required "
        "for state-class assignment: "
        f"{sorted(missing_columns)}"
    )


# ------------------------------------------------------------------
# Standardise source fields
# ------------------------------------------------------------------
# Normalise High_Salt without treating the string "False" as True.
def normalise_boolean(series, field_name):
    """Convert common Boolean representations to True or False."""

    boolean_mapping = {
        True: True,
        False: False,
        1: True,
        0: False,
        1.0: True,
        0.0: False,
        "True": True,
        "False": False,
        "TRUE": True,
        "FALSE": False,
        "true": True,
        "false": False,
        "Yes": True,
        "No": False,
        "YES": True,
        "NO": False,
        "yes": True,
        "no": False,
        "1": True,
        "0": False,
    }

    original = series.copy()

    normalised = (
        original
        .map(boolean_mapping)
    )

    # Missing source values are treated as False.
    missing_source = original.isna()

    normalised.loc[
        missing_source
    ] = False

    invalid_values = sorted(
        original.loc[
            normalised.isna()
            & ~missing_source
        ]
        .astype(str)
        .unique()
        .tolist()
    )

    if invalid_values:
        raise ValueError(
            f"{field_name} contains unrecognised Boolean values: "
            f"{invalid_values}"
        )

    return normalised.astype(bool)


classified_base["High_Salt"] = (
    normalise_boolean(
        classified_base["High_Salt"],
        field_name="High_Salt",
    )
)

print("\nNormalised High_Salt counts:")
print(
    classified_base["High_Salt"]
    .value_counts(dropna=False)
    .to_string()
)

# Earlier files used both missing values and the literal string
# "None" for rivers without an RCI category.
rci_category = (
    classified_base["RCI_category"]
    .fillna("None")
    .astype(str)
)

attribute_desc = (
    classified_base["attribute_desc"]
    .fillna("")
    .astype(str)
)


# ------------------------------------------------------------------
# Define source categories
# ------------------------------------------------------------------

AGRICULTURE_DESCRIPTIONS = {
    "Cropping",
    "Grazing modified pastures",
    "Grazing native vegetation",
    "Irrigated cropping",
    "Irrigated perennial horticulture",
    "Irrigated seasonal horticulture",
    "Perennial horticulture",
    "Seasonal horticulture",
    "Intensive horticulture",
    "Grazing irrigated modified pastures",
}

is_agriculture = (
    attribute_desc.isin(
        AGRICULTURE_DESCRIPTIONS
    )
)

is_generic_woodland = (
    attribute_desc.str.contains(
        "Eucalyptus",
        case=False,
        na=False,
    )
)

is_wetland = (
    attribute_desc.eq("Wetland")
)

is_cropped_wetland = (
    attribute_desc.eq("Cropped Wetland")
)

is_river = (
    attribute_desc.eq("River")
)

is_managed_channel = (
    attribute_desc.eq("Channel/aqueduct")
)

is_high_salt = (
    classified_base["High_Salt"]
)


# ------------------------------------------------------------------
# Assign historical base state classes
# ------------------------------------------------------------------

# The ordering is explicit. More specific classes are assigned before
# broader classes so that salinity, wetland, and river condition rules
# take precedence where relevant.

conditions = [
    # Agriculture
    is_agriculture & is_high_salt,
    is_agriculture & ~is_high_salt,

    # Eucalypt woodland before HCAS refinement
    is_generic_woodland,

    # Wetlands
    is_cropped_wetland,
    is_wetland,

    # Rivers
    is_river & is_high_salt,
    is_managed_channel,
    (
        is_river
        & rci_category.eq("Very Good")
    ),
    (
        is_river
        & rci_category.isin(
            {
                "Good",
                "Moderate",
            }
        )
    ),
    (
        is_river
        & rci_category.isin(
            {
                "Poor",
                "Very Poor",
            }
        )
    ),
]

state_classes = [
    "Agriculture:Salinised",
    "Agriculture:Crops or Pasture",
    "Eucalypt woodland",
    "Wetlands:Dry cropping",
    "Wetlands:Wet",
    "Rivers:Salinised river",
    "Rivers:Managed flow",
    "Rivers:Undisturbed",
    "Rivers:Semi-disturbed",
    "Rivers:Disturbed",
]

classified_base["state_class"] = np.select(
    conditions,
    state_classes,
    default="Unassigned",
)


# ------------------------------------------------------------------
# Validate unassigned features
# ------------------------------------------------------------------

unassigned = classified_base.loc[
    classified_base["state_class"]
    .eq("Unassigned")
].copy()

print("Generated base state-class counts")
print("---------------------------------")

print(
    classified_base["state_class"]
    .value_counts(dropna=False)
    .to_string()
)

print(
    "\nUnassigned features:",
    f"{len(unassigned):,}",
)

if not unassigned.empty:
    unassigned_summary = (
        unassigned[
            [
                "attribute_desc",
                "High_Salt",
                "RCI_category",
            ]
        ]
        .value_counts(dropna=False)
        .reset_index(name="feature_count")
    )

    print("\nUnassigned-feature summary:")
    print(
        unassigned_summary
        .head(20)
        .to_string(index=False)
    )

    unexpected_unassigned = unassigned.loc[
        ~(
            unassigned["attribute_desc"].eq("River")
            & ~unassigned["High_Salt"]
            & (
                unassigned["RCI_category"].isna()
                | unassigned["RCI_category"]
                .astype(str)
                .eq("None")
            )
        )
    ]

    if not unexpected_unassigned.empty:
        raise ValueError(
            "Unexpected features remain unassigned. "
            "Review the printed summary before proceeding."
        )


# ------------------------------------------------------------------
# Save the reconstructed classified vector
#
# This vector documents reconstruction from the available raw source
# layers. It is not used to generate the canonical ST-Sim inputs.
# ------------------------------------------------------------------

usable_geometry = (
    classified_base.geometry.notna()
    & ~classified_base.geometry.is_empty
    & classified_base.geometry.is_valid
)

invalid_geometry_count = np.count_nonzero(
    ~usable_geometry
)

if invalid_geometry_count:
    raise ValueError(
        f"{invalid_geometry_count:,} classified features "
        "have missing, empty, or invalid geometries."
    )

if CLASSIFIED_BASE_VECTOR.exists():
    CLASSIFIED_BASE_VECTOR.unlink()

classified_base.to_file(
    CLASSIFIED_BASE_VECTOR,
    driver="GPKG",
)

print(
    "\nClassified base vector written to:",
    CLASSIFIED_BASE_VECTOR,
)

# %% Prepare Travelling Stock Route polygons

## Clip the Travelling Stock Route conservation dataset to the case-study
## boundary.
##
## TSR polygons are applied directly to the canonical state raster after
## the base classifications and HCAS woodland refinement. They therefore
## have highest classification precedence.

case_study_boundary = gpd.read_file(
    BOUNDARY_GPKG
)

tsr_vector = gpd.read_file(
    TSR_GDB,
    layer="LLS_TSR_Conservation2019",
)

if case_study_boundary.crs is None:
    raise ValueError(
        "The case-study boundary has no CRS."
    )

if tsr_vector.crs is None:
    raise ValueError(
        "The Travelling Stock Route dataset has no CRS."
    )

if tsr_vector.crs != case_study_boundary.crs:
    tsr_vector = tsr_vector.to_crs(
        case_study_boundary.crs
    )

tsr_vector = gpd.clip(
    tsr_vector,
    case_study_boundary,
)

valid_tsr_geometry = (
    tsr_vector.geometry.notna()
    & ~tsr_vector.geometry.is_empty
    & tsr_vector.geometry.is_valid
)

tsr_vector = tsr_vector.loc[
    valid_tsr_geometry,
    ["geometry"],
].copy()

if tsr_vector.empty:
    raise ValueError(
        "No valid Travelling Stock Route polygons remain "
        "after clipping."
    )

if TSRS_CLIPPED.exists():
    TSRS_CLIPPED.unlink()

tsr_vector.to_file(
    TSRS_CLIPPED,
    driver="GPKG",
)

print(
    "Clipped Travelling Stock Route polygons written to:",
    TSRS_CLIPPED,
)

print(
    "Valid Travelling Stock Route polygons:",
    f"{len(tsr_vector):,}",
)

print(
    "\nRaw-layer reconstruction completed successfully."
)

print(
    "Reconstructed classified vector:",
    CLASSIFIED_BASE_VECTOR,
)

print(
    "Prepared TSR polygons:",
    TSRS_CLIPPED,
)

print(
    "Use generate_model_inputs.py to create the canonical "
    "ST-Sim raster inputs."
)
