"""
Validate the canonical EPSG:28356 state-class raster against the
Digital Earth Australia Land Cover Classification.

This analysis evaluates the generated model input. It is separate from
the production workflow because it does not contribute to model-input
generation.
"""

from pathlib import Path

import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
import rioxarray as rio

from matplotlib.colors import ListedColormap
from rasterio.enums import Resampling
from rasterio.warp import reproject
from sklearn.metrics import (
    ConfusionMatrixDisplay,
    cohen_kappa_score,
    confusion_matrix,
)


MAKE_PLOTS = False

PROJECT_ROOT = Path(__file__).resolve().parents[1]

DATA_DIR = PROJECT_ROOT / "data"
RAW_DIR = DATA_DIR / "raw"
INTERMEDIATE_DIR = DATA_DIR / "intermediate"
PROCESSED_DIR = DATA_DIR / "processed"
LOOKUP_DIR = PROJECT_ROOT / "lookups"
FIGURE_DIR = PROJECT_ROOT / "figures"

BOUNDARY_GPKG = (
    INTERMEDIATE_DIR
    / "NSS_CTCW.gpkg"
)

DEA_MERGED_TIF = (
    RAW_DIR
    / "DEA_Landcover_2020_Merged.tif"
)

DEA_CLIPPED_TIF = (
    INTERMEDIATE_DIR
    / "NSS_CTCW_DEA_Landcover_2020_clip.tif"
)

STATE_RASTER_MGA56_TIF = (
    PROCESSED_DIR
    / "SWS_state_class_epsg28356.tif"
)

PIXEL_MAP_CSV = (
    LOOKUP_DIR
    / "pixels.csv"
)

DISAGREEMENT_BINARY_TIF = (
    PROCESSED_DIR
    / "disagreement_binary.tif"
)

FIGURE_DIR.mkdir(
    parents=True,
    exist_ok=True,
)

required_inputs = [
    BOUNDARY_GPKG,
    DEA_MERGED_TIF,
    STATE_RASTER_MGA56_TIF,
    PIXEL_MAP_CSV,
]

missing_inputs = [
    path
    for path in required_inputs
    if not path.exists()
]

if missing_inputs:
    formatted_paths = "\n".join(
        f"  - {path}"
        for path in missing_inputs
    )

    raise FileNotFoundError(
        "DEA validation inputs were not found:\n"
        f"{formatted_paths}"
    )
    
# %% Data validation
# Land cover validation data were obtained from Digital Earth Australia (DEA) (product: DEA Land Cover Classification (LCC), year: 2020, resolution: 30m). Multiple raster tiles covering the study area were mosaicked in QGIS (V3.28.15-Firenze). Tiles were first reprojected to GDA94 / MGA Zone 56 (EPSG:28356) and then merged using Raster → Miscellaneous → Merge. The merged DEA raster was clipped to the boundary of the case study area and exported as a GeoTIFF for analysis in Python.

# ----------------------------
# Read boundary and (if needed) project to DEA CRS
# ----------------------------
# Load boundary polygons
boundary = gpd.read_file(BOUNDARY_GPKG)

# Load DEA raster as xarray with rioxarray
dea = rio.open_rasterio(DEA_MERGED_TIF, masked=True)

# Make sure boundary is in the same CRS as the DEA raster for clipping
if boundary.crs is None:
    raise ValueError("Boundary file has no CRS defined.")
boundary_in_dea_crs = boundary.to_crs(dea.rio.crs)

# %% Clip DEA to boundary

# Clip: uses geometry in the same CRS as the raster
dea_clipped = dea.rio.clip(boundary_in_dea_crs.geometry, drop=True, invert=False)

# Save clipped DEA in its native CRS
if DEA_CLIPPED_TIF.exists():
    DEA_CLIPPED_TIF.unlink()
dea_clipped.rio.to_raster(DEA_CLIPPED_TIF, compress="lzw",)

# --- Load target (90 m) raster ---
with rasterio.open(STATE_RASTER_MGA56_TIF) as src_90:
    target_data = src_90.read(1)                 # array we want other rasters aligned to
    target_meta = src_90.meta.copy()
    target_crs = src_90.crs
    target_transform = src_90.transform
    target_nodata = src_90.nodata

print("Target (90m) CRS:", target_crs)
print("Target (90m) NoData:", target_nodata)

# --- Load DEA raster and align to target grid/CRS if needed ---
with rasterio.open(DEA_CLIPPED_TIF) as src_dea:
    dea_data = src_dea.read(1)
    dea_crs = src_dea.crs
    dea_transform = src_dea.transform
    dea_nodata = src_dea.nodata

print("DEA CRS:", dea_crs)
print("DEA NoData:", dea_nodata)

# Create destination array (same shape/dtype as target)
aligned_dea = np.empty_like(target_data)

# Decide whether alignment is needed (CRS or grid mismatch)
needs_alignment = (dea_crs != target_crs) or (dea_transform != target_transform)

if needs_alignment:
    reproject(
        source=dea_data,
        destination=aligned_dea,
        src_transform=dea_transform,
        src_crs=dea_crs,
        src_nodata=dea_nodata,
        dst_transform=target_transform,
        dst_crs=target_crs,
        dst_nodata=dea_nodata,
        resampling=Resampling.mode,
    )
else:
    aligned_dea = dea_data.copy()

# %%  Build mask for valid pixels

# Conditions:
#   - Not NoData in either raster
#   - Not zero in target raster
#   - Target raster code exists in mapping dictionary

pixel_map = pd.read_csv(PIXEL_MAP_CSV)
code_to_label = dict(zip(pixel_map["code"], pixel_map["state_class"]))
code_to_dea = dict(zip(pixel_map["code"], pixel_map["DEA_L3"]))
code_to_dea_label = dict(zip(pixel_map["DEA_L3"], pixel_map["labels"]))

mask = (
    (target_data != target_nodata) &
    (aligned_dea != dea_nodata) &
    (target_data != 0) &
    (np.isin(target_data, list(code_to_dea.keys())))
)

# --- Apply mask and flatten arrays ---
target_flat = target_data[mask]       # Original 90 m codes
dea_flat = aligned_dea[mask]          # DEA codes aligned to target grid

# --- Map target codes to DEA-compatible categories ---
mapped_target = np.array([code_to_dea.get(c, -999) for c in target_flat])
mapped_dea = dea_flat  # DEA codes already categorical

# --- Filter out unmapped (-999) values ---
valid_mask = mapped_target != -999
mapped_target = mapped_target[valid_mask]
mapped_dea = mapped_dea[valid_mask]
target_flat = target_flat[valid_mask]  # Keep original codes for reference

# --- Get unique class codes present in both datasets ---
unique_target = np.unique(mapped_target)
unique_dea = np.unique(mapped_dea)
common_classes = sorted(set(unique_target) & set(unique_dea))

print(f"Using class codes (intersection of both rasters): {common_classes}")

# %% Confusion matrix

# --- Prepare labels & ensure 1-D vectors ---
labels = list(common_classes)  # consistent ordering across metrics & visuals
class_names = [
    code_to_dea_label.get(
        int(code),
        f"Unknown_{int(code)}",
    )
    for code in labels
]

y_ref = np.asarray(mapped_dea).ravel()     # DEA reference
y_pred = np.asarray(mapped_target).ravel() # target (your 90 m classification mapped to DEA categories)

# --- Confusion matrix (counts) ---
conf_mat = confusion_matrix(y_ref, y_pred, labels=labels)

conf_mat_normalised = np.divide(
    conf_mat,
    conf_mat.sum(axis=1, keepdims=True),
    out=np.zeros_like(conf_mat, dtype=float),
    where=conf_mat.sum(axis=1, keepdims=True) != 0,
)

# --- Overall accuracy ---
oa = np.trace(conf_mat) / conf_mat.sum() if conf_mat.sum() > 0 else np.nan
print(f"Overall Accuracy: {oa:.2%}" if not np.isnan(oa) else "Overall Accuracy: n/a")

# --- Producer's & User's accuracy with zero-division protection ---
row_sums = conf_mat.sum(axis=1)  # actual (reference) totals
col_sums = conf_mat.sum(axis=0)  # predicted totals

producer_accuracy = np.where(row_sums > 0, np.diag(conf_mat) / row_sums, np.nan)  # recall
user_accuracy     = np.where(col_sums > 0, np.diag(conf_mat) / col_sums, np.nan)  # precision

print("\nPer-class accuracy:")
for cname, pa, ua in zip(class_names, producer_accuracy, user_accuracy):
    pa_str = f"{pa:.2%}" if not np.isnan(pa) else "n/a"
    ua_str = f"{ua:.2%}" if not np.isnan(ua) else "n/a"
    print(f"{cname}: Producer's (Recall) = {pa_str}, User's (Precision) = {ua_str}")

# --- Kappa statistic ---
kappa = cohen_kappa_score(y_ref, y_pred, labels=labels)
print(f"\nCohen’s Kappa: {kappa:.3f}")


# %% Binary disagreement (1 = disagree, 0 = agree)

error_mask = mapped_target != mapped_dea

valid_pixel_mask = np.zeros(target_data.shape, dtype=bool)
valid_pixel_mask[mask] = valid_mask

disagreement_binary = np.zeros(target_data.shape, dtype=np.uint8)
disagreement_binary[valid_pixel_mask] = error_mask.astype(np.uint8)

# Save binary disagreement
bin_meta = target_meta.copy()
bin_meta.update({
    "driver": "GTiff",
    "count": 1,
    "dtype": "uint8",
    "nodata": 0,
    "compress": "lzw",
    "tiled": True
})
if DISAGREEMENT_BINARY_TIF.exists():
    DISAGREEMENT_BINARY_TIF.unlink()
with rasterio.open(DISAGREEMENT_BINARY_TIF, "w", **bin_meta) as dst:
    dst.write(disagreement_binary, 1)
    
if not DISAGREEMENT_BINARY_TIF.exists():
    raise FileNotFoundError(
        "The binary disagreement raster was not written."
    )

print(
    "Binary disagreement raster written to:",
    DISAGREEMENT_BINARY_TIF,
)    

# Quick plot: grey = agreement, red = disagreement
if MAKE_PLOTS:
    plt.figure(figsize=(8, 6))
    plt.imshow(disagreement_binary, cmap=ListedColormap(["lightgrey", "red"]), interpolation="none")
    plt.colorbar(label="Disagreement (1 = disagree, 0 = agree)")
    plt.title("Spatial Disagreement (Binary)")
    plt.axis("off")
    plt.tight_layout()
    plt.show()

# ------------------------------------------------------------
# Interpretation notes (keep for documentation):
# High Producer's Accuracy → good correspondence between datasets
# Low User's Accuracy → your map labelled many non-X pixels as X
# Example:
#   CTV: correctly mapped most of the time, but over-labelled
#   NTV: pixels labelled NTV were mostly correct, but missed others
#   Water: poor mapping and labelling accuracy
# ------------------------------------------------------------

# --- Per-Class Accuracy Bar Plot ---
if MAKE_PLOTS:
    plt.figure(figsize=(10, 5))
    x = np.arange(len(class_names))
    width = 0.35

    plt.bar(x - width/2, producer_accuracy, width, label="Producer's (Recall)")
    plt.bar(x + width/2, user_accuracy, width, label="User's (Precision)")
    plt.xticks(x, class_names, rotation=45, ha="right")
    plt.ylabel("Accuracy")
    plt.title("Per-Class Accuracy")
    plt.ylim(0, 1)
    plt.legend()
    plt.tight_layout()
    plt.show()

# --- Confusion Matrix (Normalised) ---
if MAKE_PLOTS:
    fig, ax = plt.subplots(figsize=(10, 10))
    disp = ConfusionMatrixDisplay(confusion_matrix=conf_mat_normalised, display_labels=class_names)
    disp.plot(ax=ax, xticks_rotation='vertical', cmap="Blues", colorbar=False)
    ax.set_title("Confusion Matrix (Row-normalised)")
    plt.tight_layout()
    plt.show()
    
