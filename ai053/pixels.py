"""
Segmentation-free check: the same tumour-edge question asked with image pixels
instead of cells. Uses the 5-channel core images (DAPI, pan-CK, NECTIN-4, CD8,
CD3e; ~1 µm per pixel) exported by qupath_scripts/Export_core_images.groovy.

Because no cell outlines are involved, this result cannot be caused by cell
segmentation or by the cell-calling rules. It does not depend on which
segmentation (StarDist or Cellpose-SAM) is used.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi
from skimage.filters import threshold_otsu

CHANNELS = ["DAPI", "Pan-Cytokeratin", "NECTIN-4", "CD8", "CD3e"]
PIXEL_BANDS = [("out 30-60", -60, -30), ("out 0-30", -30, 0), ("in 0-30", 0, 30), ("in 30-60", 30, 60), ("in >60", 60, np.inf)]


def read_core_image(core_images: Path, core: str) -> np.ndarray | None:
    """Return the (5, H, W) image of one core, or None if it was not exported."""
    path = core_images / f"{core}.ome.tif"
    return tifffile.imread(path).astype(np.float32) if path.exists() else None


def core_pixel_bands(img: np.ndarray, cfg: dict) -> pd.DataFrame | None:
    """
    For one core image: count tissue pixels and CD8+CD3+ pixels in distance bands
    around the tumour-mask edge, split by whether the nearest tumour is strong
    NECTIN-4. Returns None if the core has too little tumour.
    """
    p = cfg["pixels"]
    dapi, panck, nectin4, cd8, cd3 = img

    tissue = ndi.gaussian_filter(dapi, p["tissue_dapi_sigma"]) > p["tissue_dapi_min"]
    smooth_ck = ndi.gaussian_filter(np.log1p(np.clip(panck, 0, None)), p["tumour_panck_sigma"])
    if tissue.sum() == 0:
        return None
    tumour = (smooth_ck > threshold_otsu(smooth_ck[tissue], nbins=256)) & tissue
    labels, n = ndi.label(tumour)
    sizes = ndi.sum(tumour, labels, range(1, n + 1))
    tumour = np.isin(labels, np.flatnonzero(sizes >= p["tumour_min_object_px"]) + 1)
    if tumour.sum() < p["tumour_min_total_px"]:
        return None

    # Local NECTIN-4 = average over nearby tumour pixels only
    m = tumour.astype(np.float32)
    local_n4 = ndi.gaussian_filter(nectin4 * m, p["nectin4_sigma"]) / np.maximum(ndi.gaussian_filter(m, p["nectin4_sigma"]), 1e-3)
    strong = tumour & (local_n4 > p["nectin4_strong_min"])

    d_inside = ndi.distance_transform_edt(tumour)
    d_outside, (iy, ix) = ndi.distance_transform_edt(~tumour, return_indices=True)
    signed = np.where(tumour, d_inside, -d_outside)
    near_strong = np.where(tumour, strong, strong[iy, ix])          # outside pixels: class of nearest tumour pixel
    t8 = (cd8 > p["cd8_pixel_min"]) & (cd3 > p["cd3e_pixel_min"])

    rows = []
    for band, lo, hi in PIXEL_BANDS:
        in_band = (signed > lo) & (signed <= hi) & tissue
        for area, mask in (("strong", near_strong), ("weak", ~near_strong)):
            sel = in_band & mask
            if sel.any():
                rows.append({"band": band, "area": area, "cd8_px": int((t8 & sel).sum()), "px": int(sel.sum())})
    out = pd.DataFrame(rows)
    out.attrs["median_local_n4"] = float(np.median(local_n4[tumour]))
    return out


def run_all_cores(cores: list[str], cfg: dict, core_images: Path) -> tuple[pd.DataFrame, list[str]]:
    """Pixel band counts for every core. Returns (table, cores skipped)."""
    parts, skipped = [], []
    for i, core in enumerate(sorted(cores), 1):
        img = read_core_image(core_images, core)
        res = core_pixel_bands(img, cfg) if img is not None else None
        if res is None:
            skipped.append(core)
            continue
        parts.append(res.assign(core=core, median_local_n4=res.attrs["median_local_n4"]))
        if i % 20 == 0:
            print(f"    {i}/{len(cores)} cores")
    return pd.concat(parts, ignore_index=True), skipped


def core_pixel_crossing(bands: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    """Per core: CD8 pixel density 0-60 µm inside / 0-30 µm outside the tumour-mask edge."""
    inside = bands["band"].isin(["in 0-30", "in 30-60"])
    outside = bands["band"] == "out 0-30"
    b = bands[inside | outside].assign(side=np.where(inside[inside | outside], "in", "out"))
    t = b.groupby(["core", "side"])[["cd8_px", "px"]].sum().unstack("side")
    t.columns = [f"{a}_{s}" for a, s in t.columns]
    t = t.reset_index()
    t = t[(t["cd8_px_in"] + t["cd8_px_out"]) >= cfg["pixels"]["min_cd8_pixels_at_edge"]]
    # +1 avoids dividing by zero; negligible at pixel counts
    t["crossing_px"] = ((t["cd8_px_in"] + 1) / t["px_in"]) / ((t["cd8_px_out"] + 1) / t["px_out"])
    return t
