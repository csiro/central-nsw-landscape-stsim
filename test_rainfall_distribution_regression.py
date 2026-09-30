# %% Imports

from pathlib import Path

import numpy as np
import pandas as pd


# %% Repository paths

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]

GENERATED_PATH = (
    REPOSITORY_ROOT
    / "data"
    / "processed"
    / "rainfall_distribution_3_zones.csv"
)

REFERENCE_PATH = (
    REPOSITORY_ROOT
    / "data"
    / "reference"
    / "rainfall_distribution_3_zones_reference.csv"
)


# %% Expected structure

EXPECTED_COLUMNS = [
    "DistributionTypeId",
    "Timestep",
    "SecondaryStratumId",
    "Value",
    "ValueDistributionRelativeFrequency",
]

SORT_COLUMNS = [
    "SecondaryStratumId",
    "Timestep",
]

VALUE_TOLERANCE = 1e-9


# %% Test utilities

def load_distribution(path):
    """Load and consistently order a rainfall distribution."""
    if not path.exists():
        raise FileNotFoundError(
            f"Rainfall distribution not found: {path}"
        )

    distribution = pd.read_csv(path)

    if distribution.columns.tolist() != EXPECTED_COLUMNS:
        raise AssertionError(
            f"Unexpected columns in {path.name}: "
            f"{distribution.columns.tolist()}"
        )

    return (
        distribution
        .sort_values(SORT_COLUMNS)
        .reset_index(drop=True)
    )


# %% Regression test

def test_rainfall_distribution_matches_reference():
    """Compare the reconstructed distribution with its reference."""
    generated = load_distribution(GENERATED_PATH)
    reference = load_distribution(REFERENCE_PATH)

    assert len(generated) == len(reference) == 93

    exact_columns = [
        "DistributionTypeId",
        "Timestep",
        "SecondaryStratumId",
        "ValueDistributionRelativeFrequency",
    ]

    pd.testing.assert_frame_equal(
        generated[exact_columns],
        reference[exact_columns],
        check_dtype=True,
        check_exact=True,
    )

    np.testing.assert_allclose(
        generated["Value"].to_numpy(),
        reference["Value"].to_numpy(),
        rtol=0,
        atol=VALUE_TOLERANCE,
    )

    maximum_absolute_difference = np.max(
        np.abs(
            generated["Value"].to_numpy()
            - reference["Value"].to_numpy()
        )
    )

    print(
        "Maximum absolute rainfall-value difference: "
        f"{maximum_absolute_difference:.16g}"
    )
