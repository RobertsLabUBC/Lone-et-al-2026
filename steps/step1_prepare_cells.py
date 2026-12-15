"""
STEP 1 - Prepare cells
Load the QuPath cell table, remove debris and excluded cores, add patients,
make every cell call, and decide which cores have enough tumour to analyse.

Writes:
  intermediate/cells.parquet        every cell with its calls
  tables/1_core_qc_log.csv          cores (or half-cores) removed, and why
  tables/1_cell_call_summary.csv    how many cells, CD8 T cells, tumour cells ...
  tables/1_core_usability.csv       tumour content of every core, usable yes/no
"""

import pandas as pd

from ai053 import cell_calls, io


def run(cfg: dict, segmentation: str, out) -> dict:
    print("  Loading cell table ...")
    cells = io.load_cells(cfg, segmentation)
    n_loaded = len(cells)

    cells, n_debris = io.apply_cell_qc(cells, cfg)
    cells, qc_log = io.apply_core_qc(cells, cfg)
    cells = io.add_patients(cells, cfg)
    print(f"  {n_loaded:,} cells loaded, {n_debris:,} debris removed, {cells['core'].nunique()} cores kept")

    print("  Calling CD8 T cells, tumour cells, tumour regions, NECTIN-4 areas ...")
    cells, summary = cell_calls.call_all(cells, cfg)
    usability = cell_calls.usable_cores(cells, cfg)
    usable = set(usability.loc[usability["usable"], "core"])
    cells = cells[cells["core"].isin(usable)].reset_index(drop=True)

    summary = {"cells_loaded": n_loaded, "debris_removed": n_debris, **summary,
               "usable_cores": len(usable), "usable_patients": cells["patient"].nunique()}
    print(f"  {summary['cd8_t_cells']:,} CD8 T cells ({summary['cd8_duplicates_merged']:,} duplicate calls merged), "
          f"{summary['tumour_cells']:,} tumour cells; {len(usable)} usable cores")

    cells.to_parquet(out / "intermediate" / "cells.parquet")
    io.save_table(qc_log, out / "tables" / "1_core_qc_log.csv")
    io.save_table(pd.DataFrame([summary]).T.reset_index().set_axis(["measure", "value"], axis=1),
                  out / "tables" / "1_cell_call_summary.csv")
    io.save_table(usability, out / "tables" / "1_core_usability.csv")
    return summary
