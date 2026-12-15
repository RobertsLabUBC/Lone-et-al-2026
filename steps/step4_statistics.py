"""
STEP 4 - Statistics
All tests of the main question, plus the staining and specificity controls.

Writes:
  tables/4_statistics_summary.csv   one row per test (estimate, 95% CI, p, n)
  tables/4_marker_controls.csv      Spearman of NECTIN-4 and housekeeping markers with crossing
  tables/4_all_marker_correlations.csv  Spearman of every control marker with crossing (FigS_marker_ranking)
  tables/4_within_patient.csv       per patient: crossing next to weak vs strong NECTIN-4 areas
  tables/4_immune_readouts.csv      exploratory: STAT1-linked tumour readouts vs NECTIN-4 and crossing
"""

import pandas as pd

from ai053 import io, stats


def run(cfg: dict, segmentation: str, out) -> dict:
    cells = pd.read_parquet(out / "intermediate" / "cells.parquet")
    e = pd.read_parquet(out / "intermediate" / "edges.parquet")
    cores = pd.read_csv(out / "tables" / "2_core_results.csv")

    print("  Running the tests ...")
    results = [
        stats.core_spearman(cores, label="MAIN: Spearman, core NECTIN-4 vs T cell crossing"),
        stats.patient_spearman(cores, cells),
        stats.mixed_model(cores),
        stats.count_model(e, cores, cfg),
        stats.within_patient_areas(e, cores, cfg),
        stats.core_spearman(cores, y="crossing_px", label="Pixel analysis: Spearman, core NECTIN-4 vs pixel crossing"),
    ]
    summary = pd.DataFrame(results)
    controls = stats.marker_controls(cells, cores, cfg)
    readouts = stats.immune_readouts(cells, cores, cfg)

    io.save_table(controls, out / "tables" / "4_all_marker_correlations.csv")
    keep = ["NECTIN-4"] + cfg["statistics"]["housekeeping_markers"]
    controls = controls[controls["marker"].isin(keep)]

    io.save_table(summary, out / "tables" / "4_statistics_summary.csv")
    io.save_table(controls, out / "tables" / "4_marker_controls.csv")
    io.save_table(readouts, out / "tables" / "4_immune_readouts.csv")
    io.save_table(stats.within_patient_table(e, cores, cfg), out / "tables" / "4_within_patient.csv")

    for _, r in summary.iterrows():
        ci = f" [{r['ci_low']:.2f}-{r['ci_high']:.2f}]" if pd.notna(r["ci_low"]) else ""
        print(f"    {r['test'][:62]:62s} {r['estimate']:+.2f}{ci}  p = {r['p']:.2g}  ({r['n']})")
    return {"main_rho": summary.loc[0, "estimate"], "main_p": summary.loc[0, "p"]}
