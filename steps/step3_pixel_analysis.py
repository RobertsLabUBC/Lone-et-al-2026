"""
STEP 3 - Segmentation-free pixel analysis
The same question asked with image pixels instead of cells, for the cores
analysed in step 2. Takes about half a minute.

Writes:
  tables/3_pixel_bands.csv       pixel counts per distance band, per core
  tables/2_core_results.csv      (updated) adds the pixel crossing ratio
  tables/3_pixel_profile.csv     CD8 pixel density per band, per core
"""

import numpy as np
import pandas as pd

from ai053 import config, io, pixels

BAND_INDEX = {"out 30-60": 0, "out 0-30": 1, "in 0-30": 2, "in 30-60": 3}


def run(cfg: dict, segmentation: str, out) -> dict:
    cores = pd.read_csv(out / "tables" / "2_core_results.csv")
    images = config.resolve(cfg, cfg["paths"]["core_images"])
    if not images.exists():
        raise FileNotFoundError(f"Core images folder not found: {images}")

    print(f"  Analysing {len(cores)} core images ...")
    bands, skipped = pixels.run_all_cores(list(cores["core"]), cfg, images)
    if skipped:
        print(f"  Skipped (no image or too little tumour): {skipped}")
    crossing = pixels.core_pixel_crossing(bands, cfg)

    cores = cores.drop(columns=[c for c in cores.columns if c.endswith("_px")], errors="ignore")
    cores = cores.merge(crossing[["core", "cd8_px_in", "cd8_px_out", "px_in", "px_out", "crossing_px"]], on="core", how="left")

    # Relative pixel density per band (same scaling as the cell profile)
    b = bands[bands["band"].isin(BAND_INDEX)].groupby(["core", "band"])[["cd8_px", "px"]].sum().reset_index()
    b = b[b["px"] >= cfg["pixels"]["profile_min_pixels_per_band"]]
    b["band"] = b["band"].map(BAND_INDEX)
    b["density"] = 1000 * b["cd8_px"] / b["px"]
    ref = b[b["band"] == 1].set_index("core")["density"]
    b["relative"] = (b["density"] / b["core"].map(ref)).replace([np.inf, -np.inf], np.nan)
    b["patient"] = b["core"].map(cores.set_index("core")["patient"])

    io.save_table(bands, out / "tables" / "3_pixel_bands.csv")
    io.save_table(cores, out / "tables" / "2_core_results.csv")
    io.save_table(b, out / "tables" / "3_pixel_profile.csv")
    return {"pixel_cores": int(cores["crossing_px"].notna().sum())}
