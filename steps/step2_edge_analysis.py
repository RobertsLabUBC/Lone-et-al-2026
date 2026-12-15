"""
STEP 2 - Tumour-edge analysis (cells)
Distance of every cell to the tumour edge, then the CD8 T cell crossing ratio
and the tumour NECTIN-4 level of every core.

Writes:
  intermediate/edges.parquet     signed distance of every cell to the tumour edge
  tables/2_core_results.csv      one row per analysed core: counts, crossing, NECTIN-4, quarter
  tables/2_edge_profile.csv      CD8 density per distance band, per core
"""

import pandas as pd

from ai053 import cell_calls, edges, io, stats


def run(cfg: dict, segmentation: str, out) -> dict:
    cells = pd.read_parquet(out / "intermediate" / "cells.parquet")

    print("  Measuring distances to the tumour edge ...")
    e = edges.signed_distances(cells, cfg)
    cores = edges.core_crossing(e, cfg)
    cores["nectin4"] = cores["core"].map(cell_calls.core_nectin4(cells, cfg))
    cores["quartile"] = stats.quartiles(cores)
    profile = edges.edge_profile(e, list(cores["core"]), cfg)

    e.to_parquet(out / "intermediate" / "edges.parquet")
    io.save_table(cores, out / "tables" / "2_core_results.csv")
    io.save_table(profile, out / "tables" / "2_edge_profile.csv")
    print(f"  {len(cores)} cores from {cores['patient'].nunique()} patients have >= "
          f"{cfg['edges']['min_cd8_at_edge']} CD8 T cells at tumour edges")
    return {"analysed_cores": len(cores), "analysed_patients": cores["patient"].nunique()}
