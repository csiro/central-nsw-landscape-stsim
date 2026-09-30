"""
Generate the canonical spatial inputs used by the ST-Sim analysis.

This workflow begins from preserved derived inputs. It does not rerun
the exploratory reconstruction from continental and state-wide source
datasets.

Required prepared inputs
------------------------
- archived classified state vector;
- canonical EPSG:4283 raster grid;
- prepared HCAS-VAST subset;
- clipped Travelling Stock Route polygons;
- filtered CLUM raster;
- prepared annual rainfall table;
- prepared 13-region rainfall raster;
- state-class code lookup.

The exact state-raster outputs and rainfall inputs are checked
separately by regression tests in tests/.
"""


# %% Package imports

from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio

from rasterio.enums import Resampling
from rasterio.features import rasterize
from rasterio.warp import (
    calculate_default_transform,
    reproject,
)


# %% File paths and constants

PROJECT_ROOT = Path(__file__).resolve().parent

DATA_DIR = PROJECT_ROOT / "data"
INTERMEDIATE_DIR = DATA_DIR / "intermediate"
PROCESSED_DIR = DATA_DIR / "processed"
REFERENCE_DIR = DATA_DIR / "reference"
LOOKUP_DIR = PROJECT_ROOT / "lookups"

PROCESSED_DIR.mkdir(
    parents=True,
    exist_ok=True,
)

STATE_VECTOR_REFERENCE = (
    REFERENCE_DIR
    / "state_class_vector_reference.gpkg"
)

STATE_RASTER_REFERENCE_4283 = (
    REFERENCE_DIR
    / "state_class_reference_epsg4283.tif"
)

HCAS_VAST_CLIPPED = (
    INTERMEDIATE_DIR
    / "HCAS_VAST_NSS_CTCW.tif"
)

TSRS_CLIPPED = (
    INTERMEDIATE_DIR
    / "TSRs.gpkg"
)

CLUM_AG_RIV_TIF = (
    INTERMEDIATE_DIR
    / "CLUM_NSS_CTCW_Ag_Riv.tif"
)

RAINFALL_POINTS_CSV = (
    INTERMEDIATE_DIR
    / "rainfall_points_data.csv"
)

RAINFALL_REGIONS_TIF = (
    INTERMEDIATE_DIR
    / "rainfall_secondary_stratum_13_regions.tif"
)

PIXEL_MAP_CSV = (
    LOOKUP_DIR
    / "pixels.csv"
)

STATE_RASTER_TIF = (
    PROCESSED_DIR
    / "SWS_state_class_epsg4283.tif"
)

STATE_RASTER_MGA56_TIF = (
    PROCESSED_DIR
    / "SWS_state_class_epsg28356.tif"
)

STRATUM_RASTER_TIF = (
    PROCESSED_DIR
    / "SWS_stratum_90m.tif"
)

STRATUM_RASTER_MGA56_TIF = (
    PROCESSED_DIR
    / "SWS_stratum_90m_MGA56.tif"
)

SALINITY_STRATUM_TIF = (
    PROCESSED_DIR
    / "SWS_salinity_stratum_MGA56.tif"
)

RAINFALL_STRATUM_TIF = (
    PROCESSED_DIR
    / "rainfall_secondary_stratum_3_zones.tif"
)

RAINFALL_DISTRIBUTION_CSV = (
    PROCESSED_DIR
    / "rainfall_distribution_3_zones.csv"
)

GENERIC_WOODLAND_CODE = 20


print(
    "Project root:",
    PROJECT_ROOT,
)

print(
    "Processed outputs:",
    PROCESSED_DIR,
)


# %% Input check

REQUIRED_INPUTS = [
    STATE_VECTOR_REFERENCE,
    STATE_RASTER_REFERENCE_4283,
    HCAS_VAST_CLIPPED,
    TSRS_CLIPPED,
    CLUM_AG_RIV_TIF,
    RAINFALL_POINTS_CSV,
    RAINFALL_REGIONS_TIF,
    PIXEL_MAP_CSV,
]

missing_inputs = [
    path
    for path in REQUIRED_INPUTS
    if not path.exists()
]

if missing_inputs:
    formatted_paths = "\n".join(
        f"  - {path}"
        for path in missing_inputs
    )

    raise FileNotFoundError(
        "Required prepared inputs were not found:\n"
        f"{formatted_paths}"
    )
    
# %% Rainfall constants

RAINFALL_ZONE_GROUPS = {
    101: [
        "Group1",
        "Group2",
        "Group3",
        "Group4",
    ],
    102: [
        "Group5",
        "Group6",
    ],
    103: [
        "Group7",
        "Group8",
        "Group9",
        "Group10",
        "Group11",
        "Group12",
        "Group13",
    ],
}

RAINFALL_REGION_TO_ZONE = {
    101: 101,
    102: 101,
    103: 101,
    104: 101,
    105: 102,
    106: 102,
    107: 103,
    108: 103,
    109: 103,
    110: 103,
    111: 103,
    112: 103,
    113: 103,
}

RAINFALL_EXPECTED_YEARS = list(
    range(1990, 2021)
)

RAINFALL_DISTRIBUTION_NAME = (
    "Historic rainfall"
)

RAINFALL_EXPECTED_REGION_CODES = {
    0,
    101,
    102,
    103,
    104,
    105,
    106,
    107,
    108,
    109,
    110,
    111,
    112,
    113,
}

RAINFALL_EXPECTED_ZONE_COUNTS = {
    0: 5_448_208,
    101: 1_360_544,
    102: 572_067,
    103: 1_902_131,
}
    
# %% Generate canonical ST-Sim state-class rasters

# Generate the state-class rasters used by the ST-Sim analysis.
#
# The archived classified vector is the canonical derived input.
# Raw-layer reconstruction above is retained for documentation and
# does not supply classifications to this section.
#
# Classification precedence:
#
# 1. Rasterise the base vector classifications.
# 2. Refine generic eucalypt woodland using HCAS condition values.
# 3. Assign rivers without an RCI category to Rivers:Disturbed.
# 4. Apply TSR polygons last, giving them highest precedence.
# 5. Reproject the completed raster to EPSG:28356.
#
# The preserved EPSG:4283 raster supplies the canonical rasterisation
# grid. Exact output equality is verified separately by the regression
# tests in tests/test_raster_regression.py.


# ------------------------------------------------------------------
# Load and normalise the canonical classified vector
# ------------------------------------------------------------------

classified_vector = gpd.read_file(
    STATE_VECTOR_REFERENCE
)

if "state_class" not in classified_vector.columns:
    raise ValueError(
        "The canonical classified vector has no "
        "'state_class' column."
    )

LEGACY_LABEL_CROSSWALK = {
    "Rivers:Salinised": (
        "Rivers:Salinised river"
    ),
    "Wetlands:Dry Cropping": (
        "Wetlands:Dry cropping"
    ),
    "Eucalypt woodland: TSRs and road reserves": (
        "Eucalypt woodland:TSRs and road reserves"
    ),
}

classified_vector["state_class"] = (
    classified_vector["state_class"]
    .replace(LEGACY_LABEL_CROSSWALK)
)


# ------------------------------------------------------------------
# Build and validate the state-class code mapping
# ------------------------------------------------------------------

pixel_lookup = pd.read_csv(
    PIXEL_MAP_CSV
)

required_lookup_columns = {
    "state_class",
    "code",
}

missing_lookup_columns = (
    required_lookup_columns
    - set(pixel_lookup.columns)
)

if missing_lookup_columns:
    raise ValueError(
        "pixels.csv is missing required columns: "
        f"{sorted(missing_lookup_columns)}"
    )

state_class_to_code = dict(
    zip(
        pixel_lookup["state_class"],
        pixel_lookup["code"],
    )
)

# Historical intermediate class not present in pixels.csv.
state_class_to_code["Eucalypt woodland"] = (
    GENERIC_WOODLAND_CODE
)

classified_vector["state_class_code"] = (
    classified_vector["state_class"]
    .map(state_class_to_code)
)

unmapped_classes = sorted(
    classified_vector.loc[
        classified_vector["state_class_code"].isna(),
        "state_class",
    ]
    .dropna()
    .astype(str)
    .unique()
    .tolist()
)

unexpected_unmapped = [
    state_class
    for state_class in unmapped_classes
    if state_class != "Unassigned"
]

if unexpected_unmapped:
    raise ValueError(
        "Unexpected state classes lack raster codes: "
        f"{unexpected_unmapped}"
    )

print("Classes without an initial raster code:")
if unmapped_classes:
    for state_class in unmapped_classes:
        print(f"  {state_class}")
else:
    print("  None")


# ------------------------------------------------------------------
# Load the canonical EPSG:4283 grid template
# ------------------------------------------------------------------

with rasterio.open(
    STATE_RASTER_REFERENCE_4283
) as reference_src:
    reference_crs_4283 = reference_src.crs
    reference_transform_4283 = reference_src.transform
    reference_shape_4283 = (
        reference_src.height,
        reference_src.width,
    )
    output_meta_4283 = reference_src.meta.copy()

if reference_crs_4283 is None:
    raise ValueError(
        "The preserved EPSG:4283 grid template has no CRS."
    )
# ------------------------------------------------------------------
# Prepare geometries for base-class rasterisation
# ------------------------------------------------------------------

if classified_vector.crs is None:
    raise ValueError(
        "The canonical classified vector has no CRS."
    )

if classified_vector.crs != reference_crs_4283:
    classified_vector = classified_vector.to_crs(
        reference_crs_4283
    )

usable_geometry = (
    classified_vector.geometry.notna()
    & ~classified_vector.geometry.is_empty
    & classified_vector.geometry.is_valid
)

coded_vector = classified_vector.loc[
    classified_vector["state_class_code"].notna()
    & usable_geometry
].copy()

coded_vector["state_class_code"] = (
    coded_vector["state_class_code"]
    .astype(np.int16)
)

if coded_vector.empty:
    raise ValueError(
        "No coded vector features are available "
        "for rasterisation."
    )

print(
    f"Rasterising {len(coded_vector):,} of "
    f"{len(classified_vector):,} vector features."
)


# ------------------------------------------------------------------
# Rasterise the base state classes
# ------------------------------------------------------------------

state_data_4283 = rasterize(
    [
        (geometry, code)
        for geometry, code in zip(
            coded_vector.geometry,
            coded_vector["state_class_code"],
        )
    ],
    out_shape=reference_shape_4283,
    transform=reference_transform_4283,
    fill=0,
    dtype="int16",
)


# ------------------------------------------------------------------
# Align HCAS to the exact historical grid
# ------------------------------------------------------------------

if not HCAS_VAST_CLIPPED.exists():
    raise FileNotFoundError(
        "Prepared HCAS raster not found: "
        f"{HCAS_VAST_CLIPPED}"
    )
with rasterio.open(
    HCAS_VAST_CLIPPED
) as hcas_src:

    if hcas_src.crs is None:
        raise ValueError(
            "The clipped HCAS raster has no CRS."
        )

    hcas_source = hcas_src.read(1)

    hcas_values = np.full(
        reference_shape_4283,
        np.nan,
        dtype=np.float32,
    )

    reproject(
        source=hcas_source,
        destination=hcas_values,
        src_transform=hcas_src.transform,
        src_crs=hcas_src.crs,
        src_nodata=hcas_src.nodata,
        dst_transform=reference_transform_4283,
        dst_crs=reference_crs_4283,
        dst_nodata=np.nan,
        resampling=Resampling.nearest,
    )

finite_hcas_count = np.count_nonzero(
    np.isfinite(hcas_values)
)

if finite_hcas_count == 0:
    raise ValueError(
        "HCAS alignment produced no finite values."
    )

print(
    "Finite HCAS pixels on the historical grid:",
    f"{finite_hcas_count:,}",
)


# ------------------------------------------------------------------
# Apply HCAS classifications to generic woodland pixels
# ------------------------------------------------------------------

generic_woodland = (
    state_data_4283
    == GENERIC_WOODLAND_CODE
)

# VAST State 1: Residual
state_data_4283[
    generic_woodland
    & (hcas_values >= 0.75)
] = 21

# VAST State 2: Modified
state_data_4283[
    generic_woodland
    & (hcas_values >= 0.51)
    & (hcas_values < 0.75)
] = 25

# VAST State 3: Transformed
state_data_4283[
    generic_woodland
    & (hcas_values >= 0.30)
    & (hcas_values < 0.51)
] = 23

# VAST State 4: Replaced - Adventive
state_data_4283[
    generic_woodland
    & (hcas_values >= 0.16)
    & (hcas_values < 0.30)
] = 24

# VAST State 5: Replaced - Managed
state_data_4283[
    generic_woodland
    & (hcas_values >= 0.07)
    & (hcas_values < 0.16)
] = 11

# VAST State 6 and woodland pixels without finite HCAS values
# retain the historical generic woodland code 20.


# ------------------------------------------------------------------
# Assign rivers without an RCI category
# ------------------------------------------------------------------

unassigned_rivers = classified_vector.loc[
    classified_vector["state_class"]
    .eq("Unassigned")
].copy()

unassigned_river_geometry = (
    unassigned_rivers.geometry.notna()
    & ~unassigned_rivers.geometry.is_empty
    & unassigned_rivers.geometry.is_valid
)

unassigned_rivers = unassigned_rivers.loc[
    unassigned_river_geometry
].copy()

if unassigned_rivers.empty:
    raise ValueError(
        "No valid historically unassigned river "
        "features were found."
    )

unassigned_river_footprint = rasterize(
    [
        (geometry, 1)
        for geometry in unassigned_rivers.geometry
    ],
    out_shape=reference_shape_4283,
    transform=reference_transform_4283,
    fill=0,
    dtype="uint8",
)

# Assign only pixels that remain unclassified.
state_data_4283[
    (unassigned_river_footprint == 1)
    & (state_data_4283 == 0)
] = 31


# ------------------------------------------------------------------
# Apply TSR polygons last
# ------------------------------------------------------------------

tsr_vector = gpd.read_file(
    TSRS_CLIPPED
)

if tsr_vector.crs is None:
    raise ValueError(
        "The TSR vector has no CRS."
    )

if tsr_vector.crs != reference_crs_4283:
    tsr_vector = tsr_vector.to_crs(
        reference_crs_4283
    )

valid_tsr_geometry = (
    tsr_vector.geometry.notna()
    & ~tsr_vector.geometry.is_empty
    & tsr_vector.geometry.is_valid
)

tsr_vector = tsr_vector.loc[
    valid_tsr_geometry
].copy()

if tsr_vector.empty:
    raise ValueError(
        "No valid TSR polygons remain after "
        "geometry checks."
    )

tsr_footprint = rasterize(
    [
        (geometry, 1)
        for geometry in tsr_vector.geometry
    ],
    out_shape=reference_shape_4283,
    transform=reference_transform_4283,
    fill=0,
    dtype="uint8",
)

state_data_4283[
    tsr_footprint == 1
] = 25


# ------------------------------------------------------------------
# Write the EPSG:4283 production raster
# ------------------------------------------------------------------

output_meta_4283.update(
    {
        "driver": "GTiff",
        "count": 1,
        "dtype": "int16",
        "nodata": 0,
        "compress": "lzw",
    }
)

if STATE_RASTER_TIF.exists():
    STATE_RASTER_TIF.unlink()

with rasterio.open(
    STATE_RASTER_TIF,
    "w",
    **output_meta_4283,
) as dst:

    dst.write(
        state_data_4283.astype(np.int16),
        1,
    )

print(
    "EPSG:4283 state raster written to:",
    STATE_RASTER_TIF,
)

if state_data_4283.shape != reference_shape_4283:
    raise ValueError(
        "Generated EPSG:4283 raster does not match the "
        "canonical grid-template shape."
    )

if not np.any(state_data_4283 != 0):
    raise ValueError(
        "Generated EPSG:4283 raster contains no classified pixels."
    )

# ------------------------------------------------------------------
# Reproject the completed raster to EPSG:28356
# ------------------------------------------------------------------

target_crs_28356 = "EPSG:28356"

with rasterio.open(
    STATE_RASTER_TIF
) as src:

    (
        projected_transform,
        projected_width,
        projected_height,
    ) = calculate_default_transform(
        src.crs,
        target_crs_28356,
        src.width,
        src.height,
        *src.bounds,
    )

    projected_meta = src.meta.copy()

    projected_meta.update(
        {
            "crs": target_crs_28356,
            "transform": projected_transform,
            "width": projected_width,
            "height": projected_height,
            "dtype": "int16",
            "nodata": 0,
            "compress": "lzw",
        }
    )

    state_data_28356 = np.zeros(
        (
            projected_height,
            projected_width,
        ),
        dtype=np.int16,
    )

    reproject(
        source=src.read(1),
        destination=state_data_28356,
        src_transform=src.transform,
        src_crs=src.crs,
        src_nodata=src.nodata,
        dst_transform=projected_transform,
        dst_crs=target_crs_28356,
        dst_nodata=0,
        resampling=Resampling.nearest,
    )

if STATE_RASTER_MGA56_TIF.exists():
    STATE_RASTER_MGA56_TIF.unlink()

with rasterio.open(
    STATE_RASTER_MGA56_TIF,
    "w",
    **projected_meta,
) as dst:

    dst.write(
        state_data_28356,
        1,
    )

print(
    "EPSG:28356 state raster written to:",
    STATE_RASTER_MGA56_TIF,
)

print(
    "Projected resolution:",
    (
        projected_transform.a,
        abs(projected_transform.e),
    ),
)

print(
    "Projected shape:",
    state_data_28356.shape,
)

if state_data_28356.ndim != 2:
    raise ValueError(
        "Generated EPSG:28356 state raster is not two-dimensional."
    )

if not np.any(state_data_28356 != 0):
    raise ValueError(
        "Generated EPSG:28356 raster contains no classified pixels."
    )

# ------------------------------------------------------------------
# Final state-class summary
# ------------------------------------------------------------------

state_codes, state_counts = np.unique(
    state_data_28356,
    return_counts=True,
)

print("\nFinal EPSG:28356 state-class pixel counts")
print("-----------------------------------------")

for state_code, pixel_count in zip(
    state_codes,
    state_counts,
):
    print(
        f"Code {int(state_code):>2}: "
        f"{pixel_count:,} pixels"
    )    
    
# %% Generate primary ST-Sim stratum rasters

# Create binary stratum rasters matching the canonical state rasters.
#
# Stratum value 1 identifies each classified state-raster pixel.
# Value 0 represents NoData outside the modelled footprint.


def create_binary_stratum(
    state_raster_path,
    stratum_raster_path,
):
    """Create and validate a binary stratum from a state raster."""

    if not state_raster_path.exists():
        raise FileNotFoundError(
            f"State raster not found: {state_raster_path}"
        )

    with rasterio.open(state_raster_path) as state_src:
        state_data = state_src.read(1)
        state_profile = state_src.profile.copy()
        state_crs = state_src.crs
        state_transform = state_src.transform
        state_shape = (
            state_src.height,
            state_src.width,
        )
        state_nodata = state_src.nodata

    if state_crs is None:
        raise ValueError(
            f"State raster has no CRS: {state_raster_path}"
        )

    # Code 0 represents pixels outside the modelled footprint.
    # Also exclude an explicit non-zero NoData value, if present.

    valid_footprint = state_data != 0

    if state_nodata is not None and state_nodata != 0:
        valid_footprint &= state_data != state_nodata

    stratum_data = valid_footprint.astype(np.uint8)

    modelled_pixel_count = np.count_nonzero(
        stratum_data == 1
    )

    if modelled_pixel_count == 0:
        raise ValueError(
            "The state raster contains no classified pixels: "
            f"{state_raster_path}"
        )

    stratum_profile = state_profile.copy()
    stratum_profile.update(
        {
            "driver": "GTiff",
            "count": 1,
            "dtype": "uint8",
            "nodata": 0,
            "compress": "lzw",
        }
    )

    if stratum_raster_path.exists():
        stratum_raster_path.unlink()

    with rasterio.open(
        stratum_raster_path,
        "w",
        **stratum_profile,
    ) as stratum_dst:
        stratum_dst.write(stratum_data, 1)

    # Reopen and validate the written raster.

    with rasterio.open(stratum_raster_path) as stratum_src:
        written_stratum = stratum_src.read(1)

        if stratum_src.crs != state_crs:
            raise ValueError(
                "Stratum CRS does not match its state raster."
            )

        if stratum_src.transform != state_transform:
            raise ValueError(
                "Stratum transform does not match its state raster."
            )

        if (
            stratum_src.height,
            stratum_src.width,
        ) != state_shape:
            raise ValueError(
                "Stratum dimensions do not match its state raster."
            )

        if stratum_src.nodata != 0:
            raise ValueError(
                "Stratum NoData value is not 0."
            )

        if stratum_src.dtypes[0] != "uint8":
            raise ValueError(
                "Stratum data type is not uint8."
            )

    unexpected_values = np.setdiff1d(
        np.unique(written_stratum),
        np.array(
            [0, 1],
            dtype=np.uint8,
        ),
    )

    if unexpected_values.size > 0:
        raise ValueError(
            "Stratum contains values other than 0 and 1: "
            f"{unexpected_values.tolist()}"
        )

    written_footprint = written_stratum == 1

    if not np.array_equal(
        written_footprint,
        valid_footprint,
    ):
        differing_pixels = np.count_nonzero(
            written_footprint != valid_footprint
        )

        raise ValueError(
            "Stratum footprint does not match its state raster at "
            f"{differing_pixels:,} pixels."
        )

    print(
        "Binary stratum written to:",
        stratum_raster_path,
    )
    print(
        "Modelled footprint:",
        f"{modelled_pixel_count:,} pixels",
    )


create_binary_stratum(
    state_raster_path=STATE_RASTER_TIF,
    stratum_raster_path=STRATUM_RASTER_TIF,
)

create_binary_stratum(
    state_raster_path=STATE_RASTER_MGA56_TIF,
    stratum_raster_path=STRATUM_RASTER_MGA56_TIF,
)

# %% Generate salinity stratum raster

# Create the ST-Sim salinity stratum from selected irrigated CLUM
# classes.
#
# Stratum values:
#   101 = selected irrigated agricultural land uses
#   299 = other valid classes in the filtered CLUM raster
#     0 = NoData
#
# The output is aligned exactly to the canonical EPSG:28356 state
# raster. Nearest-neighbour resampling preserves categorical values.

SALINITY_STRATUM_KEEP_VALUES = {
    400,
    420,
    421,
    422,
    423,
    424,
    430,
    431,
    432,
    433,
    434,
    435,
    436,
    437,
    438,
    440,
    441,
    442,
    443,
    444,
    445,
    446,
    447,
    448,
    449,
    450,
    451,
    452,
    453,
    454,
    460,
    461,
    462,
    463,
    464,
    465,
}

SALINITY_ELIGIBLE_CODE = 101
SALINITY_OTHER_CODE = 299
SALINITY_NODATA = 0

if not CLUM_AG_RIV_TIF.exists():
    raise FileNotFoundError(
        "Filtered CLUM raster not found: "
        f"{CLUM_AG_RIV_TIF}"
    )

if not STATE_RASTER_MGA56_TIF.exists():
    raise FileNotFoundError(
        "Canonical EPSG:28356 state raster not found: "
        f"{STATE_RASTER_MGA56_TIF}"
    )

# Load and reclassify the filtered CLUM raster.

with rasterio.open(CLUM_AG_RIV_TIF) as clum_src:
    clum_data = clum_src.read(1)
    clum_crs = clum_src.crs
    clum_transform = clum_src.transform
    clum_nodata = clum_src.nodata

if clum_crs is None:
    raise ValueError(
        "The filtered CLUM raster has no CRS."
    )

if clum_nodata is None:
    raise ValueError(
        "The filtered CLUM raster has no NoData value."
    )

valid_clum = clum_data != clum_nodata

salinity_source = np.full(
    clum_data.shape,
    SALINITY_NODATA,
    dtype=np.uint16,
)

selected_irrigated = (
    valid_clum
    & np.isin(
        clum_data,
        list(SALINITY_STRATUM_KEEP_VALUES),
    )
)

other_valid_clum = (
    valid_clum
    & ~selected_irrigated
)

salinity_source[
    selected_irrigated
] = SALINITY_ELIGIBLE_CODE

salinity_source[
    other_valid_clum
] = SALINITY_OTHER_CODE

# Load the canonical projected grid.

with rasterio.open(
    STATE_RASTER_MGA56_TIF
) as reference_src:
    reference_crs = reference_src.crs
    reference_transform = reference_src.transform
    reference_shape = (
        reference_src.height,
        reference_src.width,
    )
    output_profile = reference_src.profile.copy()

if reference_crs is None:
    raise ValueError(
        "The canonical EPSG:28356 state raster has no CRS."
    )

# Align the categorical stratum to the canonical projected grid.

aligned_salinity = np.full(
    reference_shape,
    SALINITY_NODATA,
    dtype=np.uint16,
)

reproject(
    source=salinity_source,
    destination=aligned_salinity,
    src_transform=clum_transform,
    src_crs=clum_crs,
    src_nodata=SALINITY_NODATA,
    dst_transform=reference_transform,
    dst_crs=reference_crs,
    dst_nodata=SALINITY_NODATA,
    resampling=Resampling.nearest,
)

# Validate the in-memory result.

expected_values = {
    SALINITY_NODATA,
    SALINITY_ELIGIBLE_CODE,
    SALINITY_OTHER_CODE,
}

unexpected_values = (
    set(np.unique(aligned_salinity).tolist())
    - expected_values
)

if unexpected_values:
    raise ValueError(
        "Aligned salinity stratum contains unexpected values: "
        f"{sorted(unexpected_values)}"
    )

if not np.any(
    aligned_salinity == SALINITY_ELIGIBLE_CODE
):
    raise ValueError(
        "The aligned salinity stratum contains no code-101 pixels."
    )

if not np.any(
    aligned_salinity == SALINITY_OTHER_CODE
):
    raise ValueError(
        "The aligned salinity stratum contains no code-299 pixels."
    )

# Write the salinity stratum.

output_profile.update(
    {
        "driver": "GTiff",
        "count": 1,
        "dtype": "uint16",
        "nodata": SALINITY_NODATA,
        "compress": "lzw",
    }
)

if SALINITY_STRATUM_TIF.exists():
    SALINITY_STRATUM_TIF.unlink()

with rasterio.open(
    SALINITY_STRATUM_TIF,
    "w",
    **output_profile,
) as salinity_dst:
    salinity_dst.write(
        aligned_salinity,
        1,
    )

# Reopen and validate the written raster.

with rasterio.open(
    SALINITY_STRATUM_TIF
) as salinity_src:
    written_salinity = salinity_src.read(1)

    if salinity_src.crs != reference_crs:
        raise ValueError(
            "Salinity-stratum CRS does not match the "
            "canonical projected grid."
        )

    if salinity_src.transform != reference_transform:
        raise ValueError(
            "Salinity-stratum transform does not match the "
            "canonical projected grid."
        )

    if (
        salinity_src.height,
        salinity_src.width,
    ) != reference_shape:
        raise ValueError(
            "Salinity-stratum dimensions do not match the "
            "canonical projected grid."
        )

    if salinity_src.nodata != SALINITY_NODATA:
        raise ValueError(
            "Salinity-stratum NoData value is not 0."
        )

    if salinity_src.dtypes[0] != "uint16":
        raise ValueError(
            "Salinity-stratum data type is not uint16."
        )

if not np.array_equal(
    written_salinity,
    aligned_salinity,
):
    differing_pixels = np.count_nonzero(
        written_salinity != aligned_salinity
    )

    raise ValueError(
        "Written salinity stratum differs from the in-memory "
        f"result at {differing_pixels:,} pixels."
    )

output_values, output_counts = np.unique(
    written_salinity,
    return_counts=True,
)

print(
    "Salinity stratum written to:",
    SALINITY_STRATUM_TIF,
)

print("Salinity-stratum pixel counts")
print("-----------------------------")

for value, pixel_count in zip(
    output_values,
    output_counts,
):
    print(
        f"Code {int(value):>3}: "
        f"{int(pixel_count):>12,} pixels"
    )
    
# %% Generate rainfall secondary-stratum raster

# Reclassify the prepared 13-region rainfall raster to the three
# secondary-stratum zones used in the final SyncroSim library.
#
# Region mapping:
# 101-104 = rainfall zone 101
# 105-106 = rainfall zone 102
# 107-113 = rainfall zone 103
# 0       = outside the rainfall-region footprint

with rasterio.open(
    RAINFALL_REGIONS_TIF
) as rainfall_regions_src:

    if rainfall_regions_src.count != 1:
        raise ValueError(
            "The prepared rainfall-region raster must contain "
            "one band."
        )

    if (
        rainfall_regions_src.crs is None
        or rainfall_regions_src.crs.to_epsg() != 28356
    ):
        raise ValueError(
            "The prepared rainfall-region raster must use "
            "EPSG:28356."
        )

    rainfall_region_profile = (
        rainfall_regions_src.profile.copy()
    )

    observed_rainfall_region_codes = set()

    for _, window in rainfall_regions_src.block_windows(1):
        rainfall_region_block = rainfall_regions_src.read(
            1,
            window=window,
        )

        observed_rainfall_region_codes.update(
            int(value)
            for value in np.unique(rainfall_region_block)
        )


if (
    observed_rainfall_region_codes
    != RAINFALL_EXPECTED_REGION_CODES
):
    raise ValueError(
        "The prepared rainfall-region raster contains "
        "unexpected values. "
        f"Observed: "
        f"{sorted(observed_rainfall_region_codes)}"
    )


rainfall_region_profile.update(
    {
        "driver": "GTiff",
        "count": 1,
        "dtype": "uint8",
    }
)


if RAINFALL_STRATUM_TIF.exists():
    RAINFALL_STRATUM_TIF.unlink()


with rasterio.open(
    RAINFALL_REGIONS_TIF
) as rainfall_regions_src:

    with rasterio.open(
        RAINFALL_STRATUM_TIF,
        "w",
        **rainfall_region_profile,
    ) as rainfall_stratum_dst:

        for _, window in rainfall_regions_src.block_windows(1):
            rainfall_region_block = rainfall_regions_src.read(
                1,
                window=window,
            )

            rainfall_zone_block = np.zeros(
                rainfall_region_block.shape,
                dtype=np.uint8,
            )

            for region_code, zone_code in (
                RAINFALL_REGION_TO_ZONE.items()
            ):
                rainfall_zone_block[
                    rainfall_region_block == region_code
                ] = zone_code

            unmapped_rainfall_regions = (
                (rainfall_region_block != 0)
                & (rainfall_zone_block == 0)
            )

            if unmapped_rainfall_regions.any():
                unknown_rainfall_codes = np.unique(
                    rainfall_region_block[
                        unmapped_rainfall_regions
                    ]
                ).tolist()

                raise ValueError(
                    "Unmapped rainfall-region codes found: "
                    f"{unknown_rainfall_codes}"
                )

            rainfall_stratum_dst.write(
                rainfall_zone_block,
                1,
                window=window,
            )


# Reopen and validate the written rainfall raster.

rainfall_zone_counts = {}


with rasterio.open(
    RAINFALL_STRATUM_TIF
) as rainfall_stratum_src:

    if rainfall_stratum_src.count != 1:
        raise ValueError(
            "The rainfall stratum must contain one band."
        )

    if (
        rainfall_stratum_src.crs is None
        or rainfall_stratum_src.crs.to_epsg() != 28356
    ):
        raise ValueError(
            "The rainfall stratum must use EPSG:28356."
        )

    if rainfall_stratum_src.dtypes != ("uint8",):
        raise TypeError(
            "The rainfall stratum must use uint8 values. "
            f"Observed: {rainfall_stratum_src.dtypes}"
        )

    for _, window in rainfall_stratum_src.block_windows(1):
        rainfall_zone_block = rainfall_stratum_src.read(
            1,
            window=window,
        )

        values, counts = np.unique(
            rainfall_zone_block,
            return_counts=True,
        )

        for value, pixel_count in zip(values, counts):
            value = int(value)
            pixel_count = int(pixel_count)

            rainfall_zone_counts[value] = (
                rainfall_zone_counts.get(value, 0)
                + pixel_count
            )


rainfall_zone_counts = dict(
    sorted(rainfall_zone_counts.items())
)


if (
    rainfall_zone_counts
    != RAINFALL_EXPECTED_ZONE_COUNTS
):
    raise ValueError(
        "Rainfall-zone pixel counts differ from the "
        "established model input. "
        f"Observed: {rainfall_zone_counts}"
    )


print(
    "Rainfall stratum written to:",
    RAINFALL_STRATUM_TIF,
)

print("Rainfall-stratum pixel counts")
print("--------------------------------")

for value, pixel_count in rainfall_zone_counts.items():
    print(
        f"Code {value:>3}: "
        f"{pixel_count:>12,} pixels"
    )


# %% Generate historical rainfall distribution

# Aggregate the 13 preserved annual rainfall series into the three
# rainfall regions. Normalise each regional series by its own
# 1990-2020 mean, then format the result for SyncroSim import.

rainfall_points = pd.read_csv(
    RAINFALL_POINTS_CSV
)


rainfall_expected_columns = {
    "year",
}

for group_columns in RAINFALL_ZONE_GROUPS.values():
    rainfall_expected_columns.update(group_columns)


rainfall_observed_columns = set(
    rainfall_points.columns
)

missing_rainfall_columns = (
    rainfall_expected_columns
    - rainfall_observed_columns
)

unexpected_rainfall_columns = (
    rainfall_observed_columns
    - rainfall_expected_columns
)


if missing_rainfall_columns:
    raise ValueError(
        "The rainfall table is missing required columns: "
        f"{sorted(missing_rainfall_columns)}"
    )


if unexpected_rainfall_columns:
    raise ValueError(
        "The rainfall table contains unexpected columns: "
        f"{sorted(unexpected_rainfall_columns)}"
    )


if (
    rainfall_points["year"].tolist()
    != RAINFALL_EXPECTED_YEARS
):
    raise ValueError(
        "Rainfall years do not match the expected "
        "1990-2020 sequence."
    )


if rainfall_points.isna().any().any():
    raise ValueError(
        "The rainfall table contains missing values."
    )


rainfall_value_columns = [
    column
    for column in rainfall_points.columns
    if column != "year"
]


if not all(
    pd.api.types.is_numeric_dtype(
        rainfall_points[column]
    )
    for column in rainfall_value_columns
):
    raise TypeError(
        "All rainfall-value columns must be numeric."
    )


if (
    rainfall_points[rainfall_value_columns] < 0
).any().any():
    raise ValueError(
        "Rainfall values must not be negative."
    )


zonal_rainfall = rainfall_points[["year"]].copy()


for zone_id, group_columns in (
    RAINFALL_ZONE_GROUPS.items()
):
    zonal_rainfall[f"Zone{zone_id}"] = (
        rainfall_points[group_columns].mean(axis=1)
    )


normalised_rainfall = zonal_rainfall.copy()


for zone_id in RAINFALL_ZONE_GROUPS:
    column = f"Zone{zone_id}"
    zone_mean = zonal_rainfall[column].mean()

    if not np.isfinite(zone_mean) or zone_mean <= 0:
        raise ValueError(
            "Invalid long-term mean for rainfall zone "
            f"{zone_id}: {zone_mean}"
        )

    normalised_rainfall[column] = (
        zonal_rainfall[column] / zone_mean
    )


rainfall_distribution = normalised_rainfall.melt(
    id_vars="year",
    value_vars=[
        "Zone101",
        "Zone102",
        "Zone103",
    ],
    var_name="zone",
    value_name="Value",
)


rainfall_distribution["SecondaryStratumId"] = (
    rainfall_distribution["zone"]
    .str.replace("Zone", "", regex=False)
    .astype("int64")
)


rainfall_distribution["DistributionTypeId"] = (
    RAINFALL_DISTRIBUTION_NAME
)


rainfall_distribution[
    "ValueDistributionRelativeFrequency"
] = 1


rainfall_distribution = (
    rainfall_distribution.rename(
        columns={
            "year": "Timestep",
        }
    )
)


rainfall_distribution = rainfall_distribution[
    [
        "DistributionTypeId",
        "Timestep",
        "SecondaryStratumId",
        "Value",
        "ValueDistributionRelativeFrequency",
    ]
]


rainfall_distribution = (
    rainfall_distribution.sort_values(
        [
            "SecondaryStratumId",
            "Timestep",
        ]
    )
    .reset_index(drop=True)
)


# Validate the distribution before writing.

if len(rainfall_distribution) != 93:
    raise ValueError(
        "The rainfall distribution must contain 93 rows: "
        "31 years for each of three rainfall zones."
    )


observed_distribution_zones = sorted(
    rainfall_distribution[
        "SecondaryStratumId"
    ]
    .unique()
    .tolist()
)


if observed_distribution_zones != [101, 102, 103]:
    raise ValueError(
        "Unexpected rainfall-zone identifiers in the "
        "rainfall distribution: "
        f"{observed_distribution_zones}"
    )


rainfall_records_per_zone = (
    rainfall_distribution.groupby(
        "SecondaryStratumId"
    )
    .size()
    .to_dict()
)


if rainfall_records_per_zone != {
    101: 31,
    102: 31,
    103: 31,
}:
    raise ValueError(
        "Each rainfall zone must contain 31 annual "
        "records. "
        f"Observed: {rainfall_records_per_zone}"
    )


if rainfall_distribution.isna().any().any():
    raise ValueError(
        "The rainfall distribution contains missing "
        "values."
    )


if not np.isfinite(
    rainfall_distribution["Value"]
).all():
    raise ValueError(
        "The rainfall distribution contains non-finite "
        "values."
    )


if not (
    rainfall_distribution[
        "ValueDistributionRelativeFrequency"
    ] == 1
).all():
    raise ValueError(
        "All rainfall relative-frequency values must "
        "equal 1."
    )


# Write the historical rainfall distribution.

if RAINFALL_DISTRIBUTION_CSV.exists():
    RAINFALL_DISTRIBUTION_CSV.unlink()


rainfall_distribution.to_csv(
    RAINFALL_DISTRIBUTION_CSV,
    index=False,
)


print(
    "Rainfall distribution written to:",
    RAINFALL_DISTRIBUTION_CSV,
)

print(
    "Rainfall-distribution rows:",
    f"{len(rainfall_distribution):,}",
)    

print(
    "\nCanonical ST-Sim input generation completed successfully."
)    
