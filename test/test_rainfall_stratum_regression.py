# %% Imports

from pathlib import Path

import numpy as np
import rasterio


# %% Repository paths

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]

GENERATED_PATH = (
    REPOSITORY_ROOT
    / "data"
    / "processed"
    / "rainfall_secondary_stratum_3_zones.tif"
)

REFERENCE_PATH = (
    REPOSITORY_ROOT
    / "data"
    / "reference"
    / "rainfall_secondary_stratum_3_zones_reference.tif"
)


# %% Expected raster properties

EXPECTED_CRS = "EPSG:28356"

EXPECTED_PIXEL_COUNTS = {
    0: 5_448_208,
    101: 1_360_544,
    102: 572_067,
    103: 1_902_131,
}


# %% Test utilities

def count_values_by_block(dataset):
    """Count raster values without loading the full raster."""
    counts = {}

    for _, window in dataset.block_windows(1):
        block = dataset.read(1, window=window)

        values, frequencies = np.unique(
            block,
            return_counts=True,
        )

        for value, frequency in zip(values, frequencies):
            value = int(value)
            frequency = int(frequency)

            counts[value] = (
                counts.get(value, 0) + frequency
            )

    return dict(sorted(counts.items()))


# %% Regression test

def test_rainfall_stratum_matches_reference():
    """Compare the generated rainfall stratum with its reference."""
    if not GENERATED_PATH.exists():
        raise FileNotFoundError(
            f"Generated rainfall stratum not found: {GENERATED_PATH}"
        )

    if not REFERENCE_PATH.exists():
        raise FileNotFoundError(
            f"Reference rainfall stratum not found: {REFERENCE_PATH}"
        )

    with (
        rasterio.open(GENERATED_PATH) as generated,
        rasterio.open(REFERENCE_PATH) as reference,
    ):
        assert generated.count == reference.count == 1
        assert generated.crs == reference.crs
        assert generated.crs.to_string() == EXPECTED_CRS
        assert generated.width == reference.width
        assert generated.height == reference.height
        assert generated.transform == reference.transform
        assert generated.bounds == reference.bounds
        assert generated.dtypes == reference.dtypes
        assert generated.nodata == reference.nodata

        generated_counts = count_values_by_block(generated)
        reference_counts = count_values_by_block(reference)

        assert generated_counts == EXPECTED_PIXEL_COUNTS
        assert reference_counts == EXPECTED_PIXEL_COUNTS

        differing_pixels = 0
        compared_pixels = 0
        maximum_absolute_difference = 0

        for _, window in reference.block_windows(1):
            generated_block = generated.read(
                1,
                window=window,
            )
            reference_block = reference.read(
                1,
                window=window,
            )

            difference = generated_block != reference_block

            differing_pixels += int(
                np.count_nonzero(difference)
            )
            compared_pixels += int(reference_block.size)

            if difference.any():
                absolute_difference = np.abs(
                    generated_block.astype(np.int16)
                    - reference_block.astype(np.int16)
                )

                maximum_absolute_difference = max(
                    maximum_absolute_difference,
                    int(absolute_difference.max()),
                )

    agreement = (
        100
        * (compared_pixels - differing_pixels)
        / compared_pixels
    )

    print(f"Compared pixels: {compared_pixels:,}")
    print(f"Differing pixels: {differing_pixels:,}")
    print(f"Agreement: {agreement:.12f}%")
    print(
        "Maximum absolute difference: "
        f"{maximum_absolute_difference}"
    )

    assert differing_pixels == 0
    assert maximum_absolute_difference == 0
