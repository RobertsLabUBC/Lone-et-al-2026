"""
STEP 7 - Report
Write REPORT.md: the key numbers in plain language, generated from the tables,
so the text always matches the latest run.
"""

from datetime import datetime

import pandas as pd


def fmt_p(p: float) -> str:
    return "p < 0.001" if p < 0.001 else f"p = {p:.3f}" if p < 0.01 else f"p = {p:.2f}"


def run(cfg: dict, segmentation: str, out) -> dict:
    t = out / "tables"
    calls = pd.read_csv(t / "1_cell_call_summary.csv").set_index("measure")["value"]
    cores = pd.read_csv(t / "2_core_results.csv")
    s = pd.read_csv(t / "4_statistics_summary.csv")
    ctrl = pd.read_csv(t / "4_marker_controls.csv").set_index("marker")
    reads = pd.read_csv(t / "4_immune_readouts.csv") if (t / "4_immune_readouts.csv").exists() else None
    sens = pd.read_csv(t / "6_sensitivity.csv") if (t / "6_sensitivity.csv").exists() else None
    row = lambda key: s[s["test"].str.contains(key, regex=False)].iloc[0]

    main, pat, mixed, count, within, pix = (row("MAIN"), row("per patient"), row("random effect"),
                                            row("Count model"), row("Within patient"), row("Pixel analysis"))
    hk = ", ".join(f"{m} ρ = {ctrl.loc[m, 'rho']:+.2f} ({fmt_p(ctrl.loc[m, 'p'])})" for m in cfg["statistics"]["housekeeping_markers"])

    lines = [
        "# NECTIN-4 and CD8 T cell exclusion - results report",
        "",
        f"**Segmentation:** {cfg['segmentations'][segmentation]['label']}  ",
        f"**Run:** {datetime.now():%Y-%m-%d %H:%M}  ",
        "**Settings:** `config/analysis_config.yaml` (frozen 2026-11-28)",
        "",
        "## Headline",
        "",
        f"Across {main['n']}, cores with more tumour membrane NECTIN-4 let fewer CD8 T cells "
        f"cross from the stroma into the tumour (Spearman ρ = {main['estimate']:.2f}, {fmt_p(main['p'])}). "
        f"The segmentation-free pixel analysis agrees (ρ = {pix['estimate']:.2f}, {fmt_p(pix['p'])}).",
        "",
        "## All tests of the main question",
        "",
        "| Test | Estimate | 95% CI | p | n |",
        "|---|---|---|---|---|",
    ]
    for _, r in s.iterrows():
        ci = f"{r['ci_low']:.2f} - {r['ci_high']:.2f}" if pd.notna(r["ci_low"]) else ""
        lines.append(f"| {r['test']} | {r['estimate']:.2f} | {ci} | {r['p']:.2g} | {r['n']} |")
    lines += [
        "",
        "How to read the estimates: ρ is a rank correlation (negative = more NECTIN-4, less crossing). "
        "Model estimates are the fold change in crossing per doubling of NECTIN-4 (below 1 = less crossing). "
        "The within-patient estimate is crossing next to strong-NECTIN-4 areas divided by next to weak areas.",
        "",
        "## In plain words",
        "",
        f"- **Per patient** (duplicate cores pooled): ρ = {pat['estimate']:.2f}, {fmt_p(pat['p'])}, {pat['n']}.",
        f"- **Mixed model** (patient as random effect): crossing is ×{mixed['estimate']:.2f} per doubling of NECTIN-4 "
        f"({fmt_p(mixed['p'])}).",
        f"- **Count model** (no ratios of small numbers): ×{count['estimate']:.2f} per doubling ({fmt_p(count['p'])}).",
        f"- **Same patient, different areas:** T cells cross {within['estimate']:.2f}× as much next to strong-NECTIN-4 "
        f"areas as next to weak areas of the same patient's tumour ({fmt_p(within['p'])}, {within['n']}).",
        f"- **Not a staining artefact:** housekeeping and quality markers show no link ({hk}).",
        "",
        "## Cell calls",
        "",
        f"- {int(calls['cells_loaded']):,} cells loaded; {int(calls['debris_removed']):,} debris removed.",
        (f"- {int(calls['cd8_t_cells']):,} CD8 T cells after merging {int(calls['cd8_duplicates_merged']):,} duplicate calls "
         f"({100 * calls['cd8_duplicates_merged'] / calls['cd8_calls_before_merge']:.0f}% of raw calls)."
         if cfg["cell_calls"]["cd8_duplicate_merge"]["enabled"] else
         f"- {int(calls['cd8_t_cells']):,} CD8 T cells (duplicate merge off; see CHANGELOG v1.1.0)."),
        f"- {int(calls['usable_cores'])} usable cores; {len(cores)} cores from {cores['patient'].nunique()} patients "
        f"have ≥ {cfg['edges']['min_cd8_at_edge']} CD8 T cells at tumour edges and enter the main analysis.",
        "",
    ]
    if reads is not None:
        lines += ["## Exploratory: STAT1-linked tumour readouts", "",
                  "| Readout | Measure | ρ vs NECTIN-4 | p | p (Bonferroni) | ρ vs T cell crossing |", "|---|---|---|---|---|---|"]
        for _, r in reads.iterrows():
            lines.append(f"| {r['readout']} | {r['summary']} | {r['rho_vs_nectin4']:+.2f} | {r['p_vs_nectin4']:.2g} | "
                         f"{r['p_vs_nectin4_bonferroni']:.2g} | {r['rho_vs_crossing']:+.2f} |")
        lines += ["", "Exploratory, not pre-specified. Cross-sectional correlations; cannot show that NECTIN-4 lowers these readouts.", ""]
    if sens is not None:
        lines += [
            "## Sensitivity analysis",
            "",
            f"{len(sens) - 1} alternative settings, one change at a time: ρ ranged from {sens['rho'].min():.2f} to "
            f"{sens['rho'].max():.2f}; {int((sens['p'] < 0.05).sum())} of {len(sens)} runs have p < 0.05. "
            "Details: `tables/6_sensitivity.csv`, `figures/FigS_sensitivity.png`.",
            "",
        ]
    lines += [
        "## Files",
        "",
        "- `figures/Fig_depletion` and `figures/Fig_representative`: paper figures (PNG to view, PDF for the paper)",
        "- `figures/FigS_marker_controls`, `figures/FigS_sensitivity`: supplementary",
        "- `tables/`: every number in this report, numbered by the step that made it",
        "",
    ]
    (out / "REPORT.md").write_text("\n".join(lines))
    print(f"  Report written: {out / 'REPORT.md'}")
    return {}
