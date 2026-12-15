"""
Tumour-edge analysis: how many CD8 T cells sit just outside versus just
inside the tumour edge, per core.

Crossing ratio (per core) = CD8 density 0-60 µm inside the edge
                            / CD8 density 0-30 µm outside the edge
where density = CD8 T cells / all cells in the band.
1 means no barrier; values below 1 mean T cells are kept out.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

XY = ["x", "y"]


def signed_distances(cells: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    """
    Distance of every cell to the tumour edge (µm), for cores with enough cells.

      inside tumour region : + distance to the nearest stroma-region cell
      outside              : - distance to the nearest tumour cell

    Also records whether the nearest tumour cell lies in a strong-NECTIN-4 area.
    """
    min_n = cfg["edges"]["min_cells_per_compartment"]
    parts = []
    for core, g in cells.groupby("core"):
        tum = g["tumour_cell"].to_numpy()
        region = g["tumour_region"].to_numpy()
        if tum.sum() < min_n or region.sum() < min_n or (~region).sum() < min_n:
            continue
        xy = g[XY].to_numpy()
        d_tumour, i_tumour = cKDTree(xy[tum]).query(xy)
        d_stroma, _ = cKDTree(xy[~region]).query(xy)
        parts.append(pd.DataFrame({
            "core": core,
            "patient": g["patient"].to_numpy(),
            "signed_um": np.where(region, d_stroma, -d_tumour),
            "cd8": g["cd8_t_cell"].to_numpy(),
            "near_strong_n4": g["n4_strong_area"].to_numpy()[tum][i_tumour],
        }, index=g.index))
    return pd.concat(parts)


def core_crossing(edges: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    """One row per core: CD8 counts and cell counts in the two bands, and the crossing ratio."""
    e = cfg["edges"]
    outside = (edges["signed_um"] > -e["outside_band_um"]) & (edges["signed_um"] <= 0)
    inside = (edges["signed_um"] > 0) & (edges["signed_um"] <= e["inside_band_um"])
    band = np.where(outside, "out", np.where(inside, "in", None))
    b = edges.assign(band=band).dropna(subset=["band"])

    t = b.groupby(["core", "patient", "band"])["cd8"].agg(cd8="sum", cells="size").unstack("band")
    t.columns = [f"{a}_{c}" for a, c in t.columns]                  # cd8_in, cd8_out, cells_in, cells_out
    t = t.fillna(0).reset_index()
    t = t[(t["cd8_in"] + t["cd8_out"]) >= e["min_cd8_at_edge"]]
    t = t[(t["cells_in"] > 0) & (t["cells_out"] > 0)]
    with np.errstate(divide="ignore"):
        t["crossing"] = (t["cd8_in"] / t["cells_in"]) / (t["cd8_out"] / t["cells_out"])
    for c in ["cd8_in", "cd8_out", "cells_in", "cells_out"]:
        t[c] = t[c].astype(int)
    return t.reset_index(drop=True)


def edge_profile(edges: pd.DataFrame, cores: list[str], cfg: dict) -> pd.DataFrame:
    """
    CD8 density (per 1,000 cells) in each distance band, per core, scaled to the
    core's own density 0-30 µm outside the edge (for the depletion figure).
    """
    bands = [tuple(b) for b in cfg["edges"]["profile_bands"]]
    min_cells = cfg["edges"]["profile_min_cells_per_band"]
    rows = []
    for core, g in edges[edges["core"].isin(cores)].groupby("core"):
        for i, (lo, hi) in enumerate(bands):
            s = g[(g["signed_um"] > lo) & (g["signed_um"] <= hi)]
            dens = 1000 * s["cd8"].mean() if len(s) >= min_cells else np.nan
            rows.append({"core": core, "patient": g["patient"].iat[0], "band": i, "density": dens})
    p = pd.DataFrame(rows)
    reference = p[p["band"] == 1].set_index("core")["density"]          # band 1 = 0-30 µm outside
    p["relative"] = p["density"] / p["core"].map(reference)
    return p.replace([np.inf, -np.inf], np.nan)
