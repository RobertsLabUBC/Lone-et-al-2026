"""
STEP 5 - Figures
Paper figures and the control-marker supplement. Each is saved as PNG (to view)
and PDF (vector, for the paper).

Writes:
  figures/Fig_depletion.png/.pdf          CD8 density across the tumour edge + per-core scatter
  figures/Fig_representative.png/.pdf     CODEX images next to the cell calls (4 cores)
  figures/Fig_representative_pair.png/.pdf  the same for one low and one high core (main figure)
  figures/FigS_marker_controls.png/.pdf   staining controls + STAT1-linked readouts
  figures/FigS_within_patient.png/.pdf    each patient: weak vs strong NECTIN-4 areas
  figures/Fig_main.png/.pdf               main figure: a images, b edge profile, c quartiles, d within patient
  figures/FigS_quartiles.png/.pdf         T cell entry by NECTIN-4 quartile
  tables/5_image_alignment.csv            how the cell positions were matched to the images
"""

import copy

import pandas as pd

from ai053 import config, figures, io


def run(cfg: dict, segmentation: str, out) -> dict:
    label = cfg["segmentations"][segmentation]["label"]
    cells = pd.read_parquet(out / "intermediate" / "cells.parquet")
    cores = pd.read_csv(out / "tables" / "2_core_results.csv")
    prof_cells = pd.read_csv(out / "tables" / "2_edge_profile.csv")
    prof_px = pd.read_csv(out / "tables" / "3_pixel_profile.csv")
    summary = pd.read_csv(out / "tables" / "4_statistics_summary.csv")
    controls = pd.read_csv(out / "tables" / "4_marker_controls.csv")
    readouts = pd.read_csv(out / "tables" / "4_immune_readouts.csv")
    fig_dir = out / "figures"

    print("  Depletion figure ...")
    figures.figure_depletion(cores, prof_cells, prof_px, cfg, fig_dir / "Fig_depletion", label)

    missing = [c for c in cfg["figures"]["representative_cores"] if c not in set(cores["core"])]
    if missing:
        print(f"  Skipping representative figure: core(s) {missing} not in the analysed set")
    else:
        print("  Representative-core figure ...")
        align = figures.figure_representative(cells, cores, cfg, config.resolve(cfg, cfg["paths"]["core_images"]),
                                              fig_dir / "Fig_representative", label)
        io.save_table(align, out / "tables" / "5_image_alignment.csv")
        pair = cfg["figures"].get("representative_pair")
        if pair:
            print("  Representative pair (main-figure version) ...")
            cfg_pair = copy.deepcopy(cfg)
            cfg_pair["figures"]["representative_cores"] = {c: cfg["figures"]["representative_cores"][c] for c in pair}
            figures.figure_representative(cells, cores, cfg_pair, config.resolve(cfg, cfg["paths"]["core_images"]),
                                          fig_dir / "Fig_representative_pair", label, clean=True)
        if (align["alignment_r"] < 0.3).any():
            print("  WARNING: a core image aligned poorly to its cells; check tables/5_image_alignment.csv")

    print("  Controls and STAT1-readout figure ...")
    figures.figure_controls(controls, readouts, cfg, fig_dir / "FigS_marker_controls", label)

    print("  Quartile figure ...")
    figures.figure_quartiles(cores, cfg, fig_dir / "FigS_quartiles", label)

    print("  Within-patient figure ...")
    within = pd.read_csv(out / "tables" / "4_within_patient.csv")
    test = summary[summary["test"].str.startswith("Within patient")].iloc[0]
    figures.figure_within_patient(within, test, cfg, fig_dir / "FigS_within_patient", label)

    if cfg["figures"].get("representative_pair"):
        print("  Main figure (all panels, minimal labels) ...")
        figures.figure_main(cells, cores, prof_cells, within, test, cfg,
                            config.resolve(cfg, cfg["paths"]["core_images"]), fig_dir / "Fig_main")
    return {}
