"""
Regression tests for the canonical ST-Sim state-class rasters.

These tests compare generated model inputs against preserved reference
rasters. They are separate from the production workflow so that
reference rasters are used for verification, not generation.
"""

from pathlib import Path

import numpy as np
import rasterio


PROJECT_ROOT = Path(__file__).resolve().parents[1]

DATA_DIR = PROJECT_ROOT / "data"
PROCESSED_DIR = DATA_DIR / "processed"
REFERENCE_DIR = DATA_DIR / "reference"

GENERATED_RASTER_4283 = (
    PROCESSED_DIR
    / "SWS_state_class_epsg4283.tif"
)

GENERATED_RASTER_28356 = (
    PROCESSED_DIR
    / "SWS_state_class_epsg28356.tif"
)

REFERENCE_RASTER_4283 = (
    REFERENCE_DIR
    / "state_class_reference_epsg4283.tif"
)

REFERENCE_RASTER_28356 = (
    REFERENCE_DIR
    / "state_class_reference_epsg28356.tif"
)


def read_raster(path):
    """Read one raster band and the grid metadata used for comparison."""

    if not path.exists():
        raise FileNotFoundError(
            f"Required regression-test raster not found: {path}"
        )

    with rasterio.open(path) as src:
        data = src.read(1)

        grid = {
            "crs": src.crs,
            "transform": src.transform,
            "width": src.width,
            "height": src.height,
            "nodata": src.nodata,
            "dtype": src.dtypes[0],
        }

    return data, grid


def assert_rasters_identical(
    generated_path,
    reference_path,
):
    """Assert that raster grids and pixel values are identical."""

    generated_data, generated_grid = read_raster(
        generated_path
    )

    reference_data, reference_grid = read_raster(
        reference_path
    )

    assert generated_grid["crs"] == reference_grid["crs"], (
        "Generated and reference raster CRSs differ."
    )

    assert (
        generated_grid["transform"]
        == reference_grid["transform"]
    ), (
        "Generated and reference raster transforms differ."
    )

    assert (
        generated_grid["width"]
        == reference_grid["width"]
    ), (
        "Generated and reference raster widths differ."
    )

    assert (
        generated_grid["height"]
        == reference_grid["height"]
    ), (
        "Generated and reference raster heights differ."
    )

    assert (
        generated_grid["nodata"]
        == reference_grid["nodata"]
    ), (
        "Generated and reference raster NoData values differ."
    )

    assert (
        generated_grid["dtype"]
        == reference_grid["dtype"]
    ), (
        "Generated and reference raster data types differ."
    )

    differing_pixels = np.count_nonzero(
        generated_data != reference_data
    )

    assert differing_pixels == 0, (
        "Generated and reference raster values differ at "
        f"{differing_pixels:,} pixels."
    )


def test_epsg4283_state_raster_matches_reference():
    """The canonical EPSG:4283 output must match its reference exactly."""

    assert_rasters_identical(
        GENERATED_RASTER_4283,
        REFERENCE_RASTER_4283,
    )


def test_epsg28356_state_raster_matches_reference():
    """The canonical EPSG:28356 output must match its reference exactly."""

    assert_rasters_identical(
        GENERATED_RASTER_28356,
        REFERENCE_RASTER_28356,
    )
    
if __name__ == "__main__":
    test_epsg4283_state_raster_matches_reference()
    print("EPSG:4283 regression test passed.")

    test_epsg28356_state_raster_matches_reference()
    print("EPSG:28356 regression test passed.")    
    
