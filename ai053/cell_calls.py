"""
Cell calls: which cells are CD8 T cells, tumour cells, in tumour regions,
and in strong-NECTIN-4 areas. All rules and cutoffs come from the config.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from skimage.filters import threshold_otsu

XY = ["x", "y"]


# -----------------------------------------------------------------------------
# CD8 T cells
# -----------------------------------------------------------------------------
def call_cd8_t_cells(cells: pd.DataFrame, cfg: dict) -> pd.Series:
    """CD8 T cell = membrane rule OR nuclear rule (see config, section cell_calls.cd8_t_cell)."""
    r = cfg["cell_calls"]["cd8_t_cell"]
    membrane_rule = (
        (cells["Membrane: CD8: Mean"] > r["membrane_cd8_min"])
        & (cells["Membrane: CD3e: Mean"] > r["membrane_cd3e_min"])
        & (cells["Membrane: Pan-Cytokeratin: Mean"] < r["membrane_panck_max"])
    )
    nuclear_rule = (
        (cells["Nucleus: CD8: Mean"] > r["nuclear_cd8_min"])
        & (cells["Nucleus: CD3e: Mean"] > r["nuclear_cd3e_min"])
    )
    return membrane_rule | nuclear_rule


def merge_duplicate_cd8(cells: pd.DataFrame, is_cd8: pd.Series, cfg: dict) -> tuple[pd.Series, int]:
    """
    Merge CD8 calls that sit closer together than the merge distance.

    Within each core, CD8 calls are visited from strongest to weakest CD8
    signal; each kept call removes the weaker calls around it.
    Returns (updated CD8 calls, number of calls removed).
    """
    m = cfg["cell_calls"]["cd8_duplicate_merge"]
    if not m["enabled"]:
        return is_cd8, 0

    keep = is_cd8.copy()
    strength = cells[["Membrane: CD8: Mean", "Nucleus: CD8: Mean"]].max(axis=1)
    removed = 0
    for _, idx in cells[is_cd8].groupby("core").groups.items():
        idx = np.asarray(idx)
        if len(idx) < 2:
            continue
        order = idx[np.argsort(-strength.loc[idx].to_numpy())]
        tree = cKDTree(cells.loc[order, XY].to_numpy())
        neighbours = tree.query_ball_point(cells.loc[order, XY].to_numpy(), r=m["distance_um"])
        dropped = np.zeros(len(order), dtype=bool)
        for i, nb in enumerate(neighbours):
            if dropped[i]:
                continue
            for j in nb:
                if j > i:                      # j is weaker than i (sorted strongest first)
                    dropped[j] = True
        keep.loc[order[dropped]] = False
        removed += int(dropped.sum())
    return keep, removed


# -----------------------------------------------------------------------------
# Tumour cells
# -----------------------------------------------------------------------------
def panck_cutoffs(cells: pd.DataFrame, cfg: dict) -> pd.Series:
    """Per-core membrane pan-CK cutoff: Otsu on log(1 + pan-CK), never below the floor."""
    t = cfg["cell_calls"]["tumour_cell"]
    if t["panck_cutoff_method"] != "otsu_log1p_per_core":
        raise ValueError(f"Unknown pan-CK cutoff method: {t['panck_cutoff_method']}")
    out = {}
    for core, x in cells.groupby("core")["Membrane: Pan-Cytokeratin: Mean"]:
        v = np.log1p(np.clip(x.dropna().to_numpy(), 0, None))
        cut = np.expm1(threshold_otsu(v, nbins=256)) if np.ptp(v) > 0 else np.inf
        out[core] = max(float(cut), t["panck_cutoff_floor"])
    return pd.Series(out, name="panck_cutoff")


def call_tumour_cells(cells: pd.DataFrame, is_cd8: pd.Series, cutoffs: pd.Series, cfg: dict) -> pd.Series:
    """Tumour cell = pan-CK above its core's cutoff, not a CD8 T cell, low nuclear CD3e."""
    t = cfg["cell_calls"]["tumour_cell"]
    tumour = cells["Membrane: Pan-Cytokeratin: Mean"] > cells["core"].map(cutoffs)
    tumour &= cells["Nucleus: CD3e: Mean"] < t["nuclear_cd3e_max"]
    if t["exclude_cd8_t_cells"]:
        tumour &= ~is_cd8
    return tumour


# -----------------------------------------------------------------------------
# Neighbourhoods: tumour region and strong-NECTIN-4 areas
# -----------------------------------------------------------------------------
def _fraction_of_neighbours(xy_all: np.ndarray, xy_subset: np.ndarray, xy_hit: np.ndarray, radius: float) -> np.ndarray:
    """For every point in xy_all: (# 'hit' points within radius) / (# 'subset' points within radius)."""
    n_sub = cKDTree(xy_subset).query_ball_point(xy_all, r=radius, return_length=True) if len(xy_subset) else np.zeros(len(xy_all))
    n_hit = cKDTree(xy_hit).query_ball_point(xy_all, r=radius, return_length=True) if len(xy_hit) else np.zeros(len(xy_all))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(n_sub > 0, n_hit / np.maximum(n_sub, 1), 0.0)


def call_regions(cells: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    """
    Add per-cell neighbourhood calls (needs columns tumour_cell and n4_positive):
      tumour_region  : at least half of all cells within the radius are tumour cells
      n4_strong_area : tumour cell with at least half of nearby tumour cells NECTIN-4+
    """
    reg = cfg["cell_calls"]["tumour_region"]
    n4 = cfg["cell_calls"]["nectin4"]
    tumour_region = np.zeros(len(cells), dtype=bool)
    strong_area = np.zeros(len(cells), dtype=bool)

    for _, idx in cells.groupby("core").groups.items():
        idx = np.asarray(idx)
        g = cells.loc[idx]
        xy = g[XY].to_numpy()
        tum = g["tumour_cell"].to_numpy()
        pos = tum & g["n4_positive"].to_numpy()

        frac_tumour = _fraction_of_neighbours(xy, xy, xy[tum], reg["radius_um"])
        tumour_region[idx] = frac_tumour >= reg["min_tumour_fraction"]

        frac_pos = _fraction_of_neighbours(xy, xy[tum], xy[pos], n4["strong_area_radius_um"])
        strong_area[idx] = tum & (frac_pos >= n4["strong_area_min_fraction"])

    out = cells.copy()
    out["tumour_region"] = tumour_region
    out["n4_strong_area"] = strong_area
    return out


# -----------------------------------------------------------------------------
# Everything together
# -----------------------------------------------------------------------------
def call_all(cells: pd.DataFrame, cfg: dict) -> tuple[pd.DataFrame, dict]:
    """
    Run every cell call in order. Returns (cells with call columns, summary numbers).

    New columns: cd8_t_cell, cd8_before_merge, tumour_cell, n4_positive,
                 tumour_region, n4_strong_area, panck_cutoff
    """
    out = cells.copy()
    cd8_raw = call_cd8_t_cells(out, cfg)
    cd8, n_merged = merge_duplicate_cd8(out, cd8_raw, cfg)
    cutoffs = panck_cutoffs(out, cfg)

    out["cd8_before_merge"] = cd8_raw
    out["cd8_t_cell"] = cd8
    out["panck_cutoff"] = out["core"].map(cutoffs).astype("float32")
    # Tumour calls use the CD8 calls BEFORE merging, so a merged duplicate
    # (which really was T-cell signal) is never re-labelled as tumour.
    out["tumour_cell"] = call_tumour_cells(out, cd8_raw, cutoffs, cfg)
    out["n4_positive"] = out["tumour_cell"] & (
        out["Membrane: NECTIN-4: Mean"] > cfg["cell_calls"]["nectin4"]["membrane_positive_min"]
    )
    out = call_regions(out, cfg)

    summary = {
        "cells": len(out),
        "cores": out["core"].nunique(),
        "patients": out["patient"].nunique(),
        "cd8_calls_before_merge": int(cd8_raw.sum()),
        "cd8_duplicates_merged": n_merged,
        "cd8_t_cells": int(cd8.sum()),
        "tumour_cells": int(out["tumour_cell"].sum()),
        "nectin4_positive_tumour_cells": int(out["n4_positive"].sum()),
    }
    return out, summary


def usable_cores(cells: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    """One row per core: tumour content and whether the core is usable (see config, core_usability)."""
    u = cfg["core_usability"]
    g = cells.groupby("core")
    t = pd.DataFrame({
        "patient": g["patient"].first(),
        "cells": g.size(),
        "tumour_cells": g["tumour_cell"].sum().astype(int),
        "tumour_region_fraction": g["tumour_region"].mean(),
    })
    t["usable"] = (t["tumour_cells"] >= u["min_tumour_cells"]) & (
        t["tumour_region_fraction"] >= u["min_tumour_region_fraction"]
    )
    return t.reset_index()


def core_nectin4(cells: pd.DataFrame, cfg: dict) -> pd.Series:
    """Core-level NECTIN-4: median (per config) membrane NECTIN-4 of the core's tumour cells."""
    how = cfg["cell_calls"]["nectin4"]["core_summary"]
    tum = cells[cells["tumour_cell"]]
    return tum.groupby("core")["Membrane: NECTIN-4: Mean"].agg(how).rename("nectin4")
