"""
Load the QuPath cell table, apply core quality control and add patient numbers.

The cell table is the file written by qupath_scripts/Exporting.groovy in QuPath:
one row per cell, with its core, centroid (µm) and mean marker intensities
in the nucleus, membrane and whole cell.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from .config import resolve

# Short names used everywhere in the pipeline -> column names in the QuPath export
ID_COLUMNS = {
    "image": "Image",
    "core": "Core",
    "x": "Centroid X µm",
    "y": "Centroid Y µm",
}

# Measurements for cell-level QC (debris filter)
QC_COLUMNS = ["Nucleus: Area µm^2", "Nucleus: DAPI: Mean"]

# Measurements the cell calls need (always loaded)
CALL_COLUMNS = [
    "Membrane: CD8: Mean",
    "Nucleus: CD8: Mean",
    "Membrane: CD3e: Mean",
    "Nucleus: CD3e: Mean",
    "Membrane: Pan-Cytokeratin: Mean",
    "Membrane: NECTIN-4: Mean",
]


def load_cells(cfg: dict, segmentation: str, extra_columns: list[str] | None = None) -> pd.DataFrame:
    """
    Read the cell table for one segmentation (e.g. "cellpose_sam" or "stardist").

    Returns one row per cell with short ID columns (core, x, y) plus the
    measurement columns needed for the cell calls and the control markers.
    """
    path = resolve(cfg, cfg["segmentations"][segmentation]["cell_export"])
    if not path.exists():
        raise FileNotFoundError(
            f"Cell table not found:\n  {path}\n"
            "Export it from QuPath with qupath_scripts/Exporting.groovy, or fix the path in "
            "config/analysis_config.yaml (section 'segmentations')."
        )

    # Safety check: two segmentations must not point to the same (or a copied) cell table
    for other, spec in cfg["segmentations"].items():
        other_path = resolve(cfg, spec["cell_export"])
        if other != segmentation and other_path.exists() and other_path.stat().st_size == path.stat().st_size:
            raise ValueError(
                f"The {segmentation} cell table is identical in size to the {other} one:\n  {path}\n  {other_path}\n"
                "It is probably a copy. Re-export the cells from the right QuPath project "
                "(qupath_scripts/Exporting.groovy) before running."
            )

    markers = list(cfg["statistics"]["control_markers"].values())
    markers += [m["column"] for m in cfg["statistics"].get("immune_readouts", {}).values()]
    wanted = list(ID_COLUMNS.values()) + QC_COLUMNS + CALL_COLUMNS + markers + (extra_columns or [])
    wanted = list(dict.fromkeys(wanted))                         # keep order, drop duplicates

    header = pd.read_csv(path, sep="\t", nrows=0).columns
    missing = [c for c in wanted if c not in header]
    if missing:
        raise KeyError(f"These columns are missing from {path.name}: {missing}")

    cells = pd.read_csv(path, sep="\t", usecols=wanted)
    cells = cells.rename(columns={v: k for k, v in ID_COLUMNS.items()})
    cells = cells[cells["core"].notna() & (cells["core"] != "None")].reset_index(drop=True)
    measurement_cols = [c for c in cells.columns if ": " in c]
    cells[measurement_cols] = cells[measurement_cols].astype("float32")
    return cells


def apply_cell_qc(cells: pd.DataFrame, cfg: dict) -> tuple[pd.DataFrame, int]:
    """Remove debris: nuclei that are too small, too large, or too dim in DAPI."""
    q = cfg["cell_qc"]
    area = cells["Nucleus: Area µm^2"]
    ok = (area >= q["nucleus_area_min_um2"]) & (area <= q["nucleus_area_max_um2"]) & (
        cells["Nucleus: DAPI: Mean"] >= q["nucleus_dapi_min"]
    )
    return cells[ok].reset_index(drop=True), int((~ok).sum())


def apply_core_qc(cells: pd.DataFrame, cfg: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Remove orientation cores and artefact cores (see data/core_qc.csv).

    Returns (kept cells, one-row-per-core log of what was removed and why).
    """
    qc = cfg["core_qc"]
    drop = set(qc["orientation_cores"]) | set(qc["artefact_cores"])
    if qc["exclude_possible_artefacts"]:
        drop |= set(qc["possible_artefact_cores"])
    if qc.get("exclude_flagged_after_results", False):
        drop |= set(qc.get("flagged_after_results", []))

    log = []
    for core in sorted(drop & set(cells["core"])):
        log.append({"core": core, "cells_removed": int((cells["core"] == core).sum()), "action": "core removed"})
    kept = cells[~cells["core"].isin(drop)]

    if qc["m9_keep_left_half_only"] and (kept["core"] == "M-9").any():
        m9 = kept["core"] == "M-9"
        right = m9 & (kept["x"] > kept.loc[m9, "x"].median())
        log.append({"core": "M-9", "cells_removed": int(right.sum()), "action": "right half removed"})
        kept = kept[~right]

    return kept.reset_index(drop=True), pd.DataFrame(log)


def add_patients(cells: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    """Add the patient number ('patient') of every cell from data/core_to_patient_map.csv."""
    cmap = pd.read_csv(resolve(cfg, cfg["paths"]["patient_map"]))
    lookup = dict(zip(cmap["qupath_core"], cmap["nr"]))
    cells = cells.copy()
    cells["patient"] = cells["core"].map(lookup)
    unmapped = sorted(cells.loc[cells["patient"].isna(), "core"].unique())
    if unmapped:
        print(f"  Note: {len(unmapped)} core(s) have no patient in the map and are dropped: {unmapped}")
        cells = cells[cells["patient"].notna()]
    cells["patient"] = cells["patient"].astype(int)
    return cells.reset_index(drop=True)


def save_table(df: pd.DataFrame, path: Path) -> None:
    """Save a table as CSV (rounded for readability)."""
    df.round(6).to_csv(path, index=False)
