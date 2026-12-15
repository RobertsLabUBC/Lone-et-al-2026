"""
STEP 6 - Sensitivity analysis
Rerun the main test with ONE setting changed at a time (settings listed in the
config, section 'sensitivity'). Shows whether the result depends on any single
choice. Takes a few minutes.

Writes:
  tables/6_sensitivity.csv
  figures/FigS_sensitivity.png/.pdf
"""

import pandas as pd
from scipy.stats import spearmanr

from ai053 import cell_calls, config, edges, figures, io


FRIENDLY = {
    "cell_calls.cd8_t_cell.membrane_cd8_min": "CD8 call, membrane CD8 cutoff",
    "cell_calls.cd8_t_cell.nuclear_cd8_min": "CD8 call, nuclear CD8 cutoff",
    "cell_calls.cd8_t_cell.membrane_cd3e_min": "CD8 call, membrane CD3e cutoff",
    "cell_calls.cd8_t_cell.nuclear_cd3e_min": "CD8 call, nuclear CD3e cutoff",
    "cell_calls.tumour_region.radius_um": "Tumour region radius (µm)",
    "cell_calls.cd8_duplicate_merge.enabled": "Merge duplicate CD8 calls",
    "edges.inside_band_um": "Inside band (µm)",
    "edges.outside_band_um": "Outside band (µm)",
    "edges.min_cd8_at_edge": "Min. CD8 T cells at edge",
    "core_qc.exclude_possible_artefacts": "Exclude possible-artefact cores",
    "core_qc.exclude_flagged_after_results": "Exclude D-10, B-8, Q-5 (artefacts)",
}


def main_test(cells_loaded: pd.DataFrame, cfg: dict) -> tuple[float, float, int, int]:
    """Cell calls -> usable cores -> edges -> Spearman. Same chain as steps 1-2, without saving."""
    cells, _ = io.apply_core_qc(cells_loaded, cfg)
    cells, _ = cell_calls.call_all(cells, cfg)
    use = cell_calls.usable_cores(cells, cfg)
    cells = cells[cells["core"].isin(use.loc[use["usable"], "core"])]
    cores = edges.core_crossing(edges.signed_distances(cells, cfg), cfg)
    cores["nectin4"] = cores["core"].map(cell_calls.core_nectin4(cells, cfg))
    rho, p = spearmanr(cores["nectin4"], cores["crossing"])
    return rho, p, len(cores), cores["patient"].nunique()


def run(cfg: dict, segmentation: str, out) -> dict:
    print("  Loading cells once ...")
    cells = io.load_cells(cfg, segmentation)
    cells, _ = io.apply_cell_qc(cells, cfg)
    # Core QC is re-applied inside main_test, because one sensitivity setting changes it
    cells = io.add_patients(cells[~cells["core"].isin(cfg["core_qc"]["orientation_cores"])], cfg)

    runs = [("main analysis (frozen settings)", cfg)]
    for key, values in cfg["sensitivity"].items():
        current = eval_key(cfg, key)
        name = FRIENDLY.get(key, key)
        for v in values:
            shown = {True: "yes", False: "no"}.get(v, v)
            was = {True: "yes", False: "no"}.get(current, current)
            runs.append((f"{name}: {shown}  (frozen: {was})", config.with_override(cfg, key, v)))

    rows = []
    for i, (name, c) in enumerate(runs, 1):
        rho, p, n_cores, n_pat = main_test(cells, c)
        rows.append({"setting": name, "rho": rho, "p": p, "cores": n_cores, "patients": n_pat})
        print(f"    [{i:2d}/{len(runs)}] {name:55s} rho = {rho:+.2f}  p = {p:.2g}  ({n_cores} cores)")

    sens = pd.DataFrame(rows)
    io.save_table(sens, out / "tables" / "6_sensitivity.csv")
    figures.figure_sensitivity(sens, cfg, out / "figures" / "FigS_sensitivity", cfg["segmentations"][segmentation]["label"])
    return {"sensitivity_all_negative": bool((sens["rho"] < 0).all()),
            "sensitivity_all_significant": bool((sens["p"] < 0.05).all())}


def eval_key(cfg: dict, dotted: str):
    node = cfg
    for k in dotted.split("."):
        node = node[k]
    return node
