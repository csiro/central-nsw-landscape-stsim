"""
Regression test for the filtered CLUM intermediate.

The test compares the generated filtered CLUM raster with the preserved
reference without loading either complete raster into memory.
"""

from pathlib import Path

import numpy as np
import rasterio


PROJECT_ROOT = Path(__file__).resolve().parents[1]

GENERATED_CLUM = (
    PROJECT_ROOT
    / "data"
    / "intermediate"
    / "CLUM_NSS_CTCW_Ag_Riv.tif"
)

REFERENCE_CLUM = (
    PROJECT_ROOT
    / "data"
    / "reference"
    / "CLUM_NSS_CTCW_Ag_Riv_reference.tif"
)


def test_filtered_clum_matches_reference():
    """The filtered CLUM raster must match its reference exactly."""

    for path in [
        GENERATED_CLUM,
        REFERENCE_CLUM,
    ]:
        if not path.exists():
            raise FileNotFoundError(
                f"Required CLUM raster not found: {path}"
            )

    differing_pixels = 0

    with (
        rasterio.open(GENERATED_CLUM) as generated_src,
        rasterio.open(REFERENCE_CLUM) as reference_src,
    ):
        assert generated_src.crs == reference_src.crs, (
            "Generated and reference CLUM CRSs differ."
        )

        assert generated_src.transform == reference_src.transform, (
            "Generated and reference CLUM transforms differ."
        )

        assert generated_src.width == reference_src.width, (
            "Generated and reference CLUM widths differ."
        )

        assert generated_src.height == reference_src.height, (
            "Generated and reference CLUM heights differ."
        )

        assert generated_src.count == reference_src.count, (
            "Generated and reference CLUM band counts differ."
        )

        assert generated_src.dtypes == reference_src.dtypes, (
            "Generated and reference CLUM data types differ."
        )

        assert generated_src.nodata == reference_src.nodata, (
            "Generated and reference CLUM NoData values differ."
        )

        for _, window in reference_src.block_windows(1):
            generated_block = generated_src.read(
                1,
                window=window,
            )

            reference_block = reference_src.read(
                1,
                window=window,
            )

            differing_pixels += np.count_nonzero(
                generated_block != reference_block
            )

    assert differing_pixels == 0, (
        "Generated and reference CLUM values differ at "
        f"{differing_pixels:,} pixels."
    )


if __name__ == "__main__":
    test_filtered_clum_matches_reference()

    print(
        "Filtered CLUM regression test passed."
    )
