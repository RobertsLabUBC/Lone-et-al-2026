"""
Figures. All plotting style lives at the top of this file, so every figure
looks the same.

    figure_depletion       paper figure: CD8 density across the tumour edge + per-core scatter
    figure_representative  paper figure: real CODEX images next to the cell calls
    figure_controls        supplement: which tumour markers track T cell crossing
    figure_sensitivity     supplement: main result under alternative settings
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from scipy import ndimage as ndi
from scipy.signal import fftconvolve
from scipy.stats import spearmanr

from . import pixels, stats

# -----------------------------------------------------------------------------
# Style
# -----------------------------------------------------------------------------
# NECTIN-4 colours use a quartile palette (light peach = low,
# dark red = high). Blue/tan alternative: HIGH = "#8BABD6", LOW = "#D9BD9B".
HIGH = "#B8383B"        # highest NECTIN-4 / NECTIN-4 itself
LOW = "#E0A08A"         # lowest NECTIN-4 (reference)
QUARTILE_COLOURS = ["#FBE9E0", "#F2C6B2", "#E8957F", "#C7585B"]   # Q1 lowest ... Q4 highest
BLUE = HIGH             # old name, kept so older code still works
GREY = "#7a7a7a"        # neutral grey (pixel points, other settings)
ORANGE = "#b8651a"      # luminal / epithelial markers
LIGHT_GREY = "#b9b9b9"  # other markers
INK = "#333333"
MUTED = "#666666"
EDGE_SHADE = "#f1f1f1"   # neutral grey shading for the inside-the-tumour bands

DOT_COLOURS = {          # representative-figure cell calls
    "NECTIN-4+ tumour cell": "#ff3b3b",
    "NECTIN-4\u2013 tumour cell": "#d9d9d9",
    "CD8 T cell": "#39ff6a",
    "Other non-tumour cell": "#3a3f66",
}

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#aaaaaa", "axes.linewidth": 0.8,
    "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.titlesize": 10.5, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "legend.frameon": False, "savefig.bbox": "tight",
})

BAND_LABELS = ["30-60 µm\noutside", "0-30 µm\noutside", "0-30 µm\ninside", "30-60 µm\ninside", ">60 µm\ninside"]


def save(fig, path: Path, dpi: int) -> None:
    """Save as PNG (for viewing) and PDF (vector, for the paper)."""
    fig.savefig(path.with_suffix(".png"), dpi=dpi)
    fig.savefig(path.with_suffix(".pdf"))
    plt.close(fig)


# -----------------------------------------------------------------------------
# Paper figure: depletion across the tumour edge
# -----------------------------------------------------------------------------
def _profile_panel(ax, profile: pd.DataFrame, quart: pd.Series, n_bands: int, title: str, ylabel: str, cfg: dict,
                   stats_text: str = "") -> None:
    s = cfg["statistics"]
    for q, colour, name in (("Q1 lowest", LOW, "Lowest NECTIN-4 quarter"), ("Q4 highest", HIGH, "Highest NECTIN-4 quarter")):
        d = profile[profile["core"].map(quart) == q]
        b = stats.bootstrap_band_means(d, "relative", s["bootstrap_repeats"], s["random_seed"]).reindex(range(n_bands))
        ax.fill_between(b.index, b["low"], b["high"], color=colour, alpha=0.15, lw=0)
        ax.plot(b.index, b["mean"], "o-", color=colour, lw=2, ms=6, label=f"{name} ({d['core'].nunique()} cores)")
    ax.axvspan(1.5, n_bands - 0.6, color=EDGE_SHADE, zorder=-2)
    ax.axvline(1.5, color="#999999", ls="--", lw=1)
    ax.axhline(1, color="#dddddd", lw=1, zorder=-1)
    ax.text(1.58, 0.98, "inside tumour", transform=ax.get_xaxis_transform(), color=MUTED, fontsize=8.5, va="top")
    ax.text(1.42, 0.98, "stroma", transform=ax.get_xaxis_transform(), color=MUTED, fontsize=8.5, va="top", ha="right")
    ax.set_xlim(-0.4, n_bands - 0.6)
    ax.set_xticks(range(n_bands))
    ax.set_xticklabels(BAND_LABELS[:n_bands], fontsize=8)
    ax.set_ylim(0, 1.5)
    ax.set_ylabel(ylabel)
    ax.set_title(title, pad=16 if stats_text else 6)
    if stats_text:
        ax.text(0, 1.015, stats_text, transform=ax.transAxes, fontsize=8.5, color=INK, va="bottom")


def figure_depletion(cores: pd.DataFrame, profile_cells: pd.DataFrame, profile_pixels: pd.DataFrame,
                     cfg: dict, out: Path, seg_label: str) -> None:
    quart = cores.set_index("core")["quartile"]
    fig = plt.figure(figsize=(16, 5.4))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1, 1], wspace=0.32)
    # The quarters are for display; the statistic uses ALL cores (Spearman), shown on every panel.
    r, p = spearmanr(cores["nectin4"], cores["crossing"])
    pxc = cores.dropna(subset=["crossing_px"])
    rp, pp = spearmanr(pxc["nectin4"], pxc["crossing_px"])

    ax = fig.add_subplot(gs[0])
    _profile_panel(ax, profile_cells, quart, 5, "A. CD8 T cells (cell segmentation)",
                   "CD8 T cell density\n(relative to 0-30 µm outside the edge)", cfg,
                   f"All {len(cores)} cores: Spearman ρ = {r:.2f}, p = {p:.2g}")
    ax.legend(fontsize=8, loc="lower left")

    ax = fig.add_subplot(gs[1])
    _profile_panel(ax, profile_pixels, quart, 4, "B. Same analysis without segmentation",
                   "CD8+CD3+ pixel density\n(relative to 0-30 µm outside the edge)", cfg,
                   f"All {len(pxc)} cores: Spearman ρ = {rp:.2f}, p = {pp:.2g}")

    ax = fig.add_subplot(gs[2])
    c = cores.assign(cross_plot=np.exp(stats.adjusted_log_crossing(cores)))
    px = c.dropna(subset=["crossing_px"])
    ax.scatter(c["nectin4"], c["cross_plot"], s=30, color=BLUE, alpha=0.8, edgecolor="white", lw=0.6,
               label=f"cells: ρ = {r:.2f}, p = {p:.1g}", zorder=3)
    ax.scatter(px["nectin4"], px["crossing_px"], s=20, marker="s", facecolor="none", edgecolor=GREY, lw=1,
               label=f"pixels: ρ = {rp:.2f}, p = {pp:.1g}", zorder=2)
    ax.set_xscale("log"); ax.set_yscale("log")
    plain = matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}")
    ax.xaxis.set_major_formatter(plain); ax.yaxis.set_major_formatter(plain)
    ax.axhline(1, color="#dddddd", lw=1, zorder=-1)
    ax.set_xlabel("Tumour membrane NECTIN-4 (median per core)")
    ax.set_ylabel("CD8 inside ÷ outside tumour edge\n(1 = no barrier)")
    ax.set_title(f"C. Per core ({len(c)} cores, {c['patient'].nunique()} patients)")
    ax.legend(fontsize=8, loc="lower left", frameon=True, facecolor="white", edgecolor="#dddddd", framealpha=0.95)

    fig.text(0.01, -0.06,
             f"TURBT TMA, {seg_label}. Cores with ≥{cfg['edges']['min_cd8_at_edge']} CD8 T cells within the edge bands. "
             "A-B: each core scaled to its own density 0-30 µm outside the edge, then averaged; shading = 95% CI from resampling patients.\n"
             "Quarters by tumour membrane NECTIN-4. B stops at 60 µm (too little deep-tumour area per core). "
             "C: 0.5 added to CD8 counts for plotting so cores with zero T cells on one side can be shown.",
             fontsize=8, color=MUTED)
    save(fig, out, cfg["figures"]["dpi"])


# -----------------------------------------------------------------------------
# Paper figure: representative cores
# -----------------------------------------------------------------------------
def align_cells_to_image(img: np.ndarray, core_cells: pd.DataFrame) -> tuple[float, float, float]:
    """
    Find where the core image sits in slide coordinates by sliding the DAPI image
    over a map of cell positions (cross-correlation). Returns (x0, y0, correlation):
    image pixel (0, 0) = slide position (x0, y0) µm.
    """
    dapi = np.log1p(np.clip(img[0], 0, None))
    h, w = dapi.shape
    x, y = core_cells["x"].to_numpy(), core_cells["y"].to_numpy()
    gx, gy, pad = x.min() - 60, y.min() - 60, 200
    density = np.zeros((h + 2 * pad, w + 2 * pad))
    np.add.at(density, (np.clip((y - gy + pad).astype(int), 0, h + 2 * pad - 1),
                        np.clip((x - gx + pad).astype(int), 0, w + 2 * pad - 1)), 1)
    density = ndi.gaussian_filter(density, 3)
    d = ndi.gaussian_filter(dapi, 3)
    d = (d - d.mean()) / d.std()
    density = (density - density.mean()) / density.std()
    cc = fftconvolve(density, d[::-1, ::-1], mode="valid")
    dy, dx = np.unravel_index(np.argmax(cc), cc.shape)
    r = np.corrcoef(density[dy:dy + h, dx:dx + w].ravel(), d.ravel())[0, 1]
    return gx - pad + dx, gy - pad + dy, r


def composite(img: np.ndarray, cfg: dict) -> np.ndarray:
    """RGB image with the fixed display ranges from the config (same for every core)."""
    disp = cfg["figures"]["display"]
    scale = lambda ch, name: np.clip((ch - disp[name][0]) / (disp[name][1] - disp[name][0]), 0, 1) * disp[name][2]
    dapi, panck, n4, cd8, _ = img
    white, red, green, blue = scale(panck, "Pan-Cytokeratin"), scale(n4, "NECTIN-4"), scale(cd8, "CD8"), scale(dapi, "DAPI")
    return np.clip(np.stack([white + red, white + green, white + blue], -1), 0, 1)


def figure_representative(cells: pd.DataFrame, cores: pd.DataFrame, cfg: dict, core_images: Path,
                          out: Path, seg_label: str, clean: bool = False) -> pd.DataFrame:
    """
    Representative cores: whole core, zoom, and cell calls in the zoom.
    clean=True gives the paper version: short column titles on the top row, a row
    label per core (NECTIN-4 low/high), no caption (the details go in the figure legend instead).
    """
    rep = cfg["figures"]["representative_cores"]
    S = cfg["figures"]["zoom_box_um"]
    info = cores.set_index("core")
    order = sorted(rep, key=lambda k: info.loc[k, "nectin4"] if k in info.index else 0)
    fig, axs = plt.subplots(len(order), 3, figsize=(13.5, 4.6 * len(order)))
    align_log = []

    for row, core in enumerate(order):
        img = pixels.read_core_image(core_images, core)
        g = cells[cells["core"] == core]
        ox, oy, r = align_cells_to_image(img, g)
        align_log.append({"core": core, "x0_um": ox, "y0_um": oy, "alignment_r": r})
        x0, y0 = rep[core]
        rgb = composite(img, cfg)
        h, w = img.shape[1:]
        level = "high" if info.loc[core, "quartile"] in ("Q3", "Q4 highest") else "low"

        ax = axs[row, 0]
        ax.imshow(rgb); ax.axis("off")
        ax.add_patch(Rectangle((x0, y0), S, S, fill=False, ec="yellow", lw=2))
        ax.plot([60, 260], [h - 50, h - 50], color="white", lw=3)
        ax.text(160, h - 70, "200 µm", color="white", ha="center", fontsize=9)
        if clean:
            if row == 0:
                ax.set_title("Whole core", fontsize=12, fontweight="normal")
            ax.text(-0.03, 0.5, f"NECTIN-4 {level}", transform=ax.transAxes, rotation=90,
                    ha="right", va="center", fontsize=13, fontweight="bold")
        else:
            ax.set_title(f"{core}: {level} NECTIN-4\nCD8 inside/outside edge: {info.loc[core, 'crossing']:.2f} (cells), "
                         f"{info.loc[core, 'crossing_px']:.2f} (pixels)", fontsize=10.5)

        ax = axs[row, 1]
        ax.imshow(rgb[y0:y0 + S, x0:x0 + S]); ax.axis("off")
        ax.plot([20, 120], [S - 20, S - 20], color="white", lw=3)
        ax.text(70, S - 32, "100 µm", color="white", ha="center", fontsize=8)
        if not clean:
            ax.set_title("CODEX image (zoom of yellow box)", fontsize=10, fontweight="normal")
        elif row == 0:
            ax.set_title("Zoom", fontsize=12, fontweight="normal")

        ax = axs[row, 2]
        gx, gy = g["x"].to_numpy() - ox - x0, g["y"].to_numpy() - oy - y0
        inbox = (gx >= 0) & (gx < S) & (gy >= 0) & (gy < S)
        gg, gx, gy = g[inbox], gx[inbox], gy[inbox]
        groups = [
            ("Other non-tumour cell", ~gg["tumour_cell"] & ~gg["cd8_t_cell"], 6),
            ("NECTIN-4\u2013 tumour cell", gg["tumour_cell"] & ~gg["n4_positive"], 9),
            ("NECTIN-4+ tumour cell", gg["n4_positive"], 9),
            ("CD8 T cell", gg["cd8_t_cell"], 22),
        ]
        ax.set_facecolor("black")
        for name, mask, size in groups:
            m = mask.to_numpy()
            ax.scatter(gx[m], gy[m], s=size, c=DOT_COLOURS[name], linewidths=0)
        ax.set_xlim(0, S); ax.set_ylim(S, 0); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        if not clean:
            ax.set_title("Same area: cell calls used in the analysis", fontsize=10, fontweight="normal")
        elif row == 0:
            ax.set_title("Cell classification", fontsize=12, fontweight="normal")

    handles = [Line2D([], [], marker="o", ls="", color=c, label=n, markersize=8) for n, c in DOT_COLOURS.items()]
    fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=10.5, bbox_to_anchor=(0.5, 0.012))
    if not clean:
        d = cfg["figures"]["display"]
        fig.text(0.01, 0.0,
                 f"{seg_label}. Images: red = NECTIN-4 (display {d['NECTIN-4'][0]}-{d['NECTIN-4'][1]}), green = CD8 ({d['CD8'][0]}-{d['CD8'][1]}), "
                 f"white = pan-cytokeratin ({d['Pan-Cytokeratin'][0]}-{d['Pan-Cytokeratin'][1]}, {int(100*d['Pan-Cytokeratin'][2])}%), "
                 f"blue = DAPI ({d['DAPI'][0]}-{d['DAPI'][1]}, {int(100*d['DAPI'][2])}%); identical linear display settings for all cores.\n"
                 "Inside/outside = CD8 density 0-60 µm inside tumour edges ÷ 0-30 µm outside (1 = no barrier). "
                 "NECTIN-4 positivity uses membrane signal only (nuclear signal is nonspecific).",
                 fontsize=8.5, color=MUTED)
    fig.tight_layout(rect=(0.04 if clean else 0, 0.04, 1, 1))
    save(fig, out, cfg["figures"]["dpi"])
    return pd.DataFrame(align_log)


# -----------------------------------------------------------------------------
# Supplementary figures
# -----------------------------------------------------------------------------
def figure_controls(controls: pd.DataFrame, readouts: pd.DataFrame, cfg: dict, out: Path, seg_label: str) -> None:
    """
    Supplement, two panels:
      A  NECTIN-4 vs housekeeping/quality markers: correlation with T cell crossing
      B  NECTIN-4 vs STAT1/interferon-linked tumour readouts (exploratory)
    """
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.2), gridspec_kw={"wspace": 0.55})

    keep = ["NECTIN-4"] + cfg["statistics"]["housekeeping_markers"]
    m = controls.set_index("marker").loc[keep].reset_index()
    y = np.arange(len(m))[::-1]
    a.barh(y, m["rho"], color=[HIGH if k == "NECTIN-4" else LIGHT_GREY for k in m["marker"]], height=0.6)
    a.axvline(0, color="#999999", lw=1)
    for yi, (r, p) in zip(y, zip(m["rho"], m["p"])):
        a.text(max(r, 0) + 0.03, yi, f"ρ = {r:+.2f}, p = {p:.2g}", va="center", ha="left", fontsize=8.5, color=INK)
    a.set_yticks(y); a.set_yticklabels(m["marker"])
    a.set_xlim(-0.75, 0.75)
    a.set_xlabel(f"Spearman ρ with CD8 T cell crossing ({int(m['cores'].iat[0])} cores)")
    a.set_title("A. Not a staining artefact")

    r = readouts.iloc[::-1].reset_index(drop=True)
    y = np.arange(len(r))
    b.barh(y, r["rho_vs_nectin4"], color=[BLUE if p < 0.05 else LIGHT_GREY for p in r["p_vs_nectin4_bonferroni"]], height=0.6)
    b.axvline(0, color="#999999", lw=1)
    for yi, (rho, p) in enumerate(zip(r["rho_vs_nectin4"], r["p_vs_nectin4"])):
        b.text(max(rho, 0) + 0.03, yi, f"ρ = {rho:+.2f}, p = {p:.2g}", va="center", ha="left", fontsize=8.5, color=INK)
    labels = [f"{n}\n({'median' if 'median' in s else '% positive'})" for n, s in zip(r["readout"], r["summary"])]
    b.set_yticks(y); b.set_yticklabels(labels, fontsize=8.5)
    b.set_xlim(-0.75, 0.75)
    b.set_xlabel(f"Spearman ρ with tumour NECTIN-4 ({int(r['cores'].max())} cores)")
    b.set_title("B. STAT1-linked tumour readouts (exploratory)")

    fig.text(0.01, -0.08,
             f"{seg_label}. Marker levels per core over tumour cells. A: housekeeping and quality markers show no link with T cell "
             "crossing, unlike NECTIN-4.\nB: blue = significant after Bonferroni correction for the readouts tested. "
             "% positive = tumour cells above the 99th percentile of stromal cells.",
             fontsize=8, color=MUTED)
    save(fig, out, cfg["figures"]["dpi"])


def figure_within_patient(within: pd.DataFrame, test: pd.Series, cfg: dict, out: Path, seg_label: str) -> None:
    """
    Supplement: one line per patient joining T cell crossing next to weak (left)
    and strong (right) NECTIN-4 areas of that same patient. Lines going down =
    fewer T cells get in next to strong NECTIN-4 in that patient.
    """
    fig, ax = plt.subplots(figsize=(4.6, 5.2))
    for _, r in within.iterrows():
        down = r["strong_crossing"] < r["weak_crossing"]
        ax.plot([0, 1], [r["weak_crossing"], r["strong_crossing"]], "-", color=HIGH if down else LIGHT_GREY,
                lw=1, alpha=0.7, zorder=2)
    ax.scatter(np.zeros(len(within)), within["weak_crossing"], s=22, color=LOW, zorder=3)
    ax.scatter(np.ones(len(within)), within["strong_crossing"], s=22, color=HIGH, zorder=3)
    med = within[["weak_crossing", "strong_crossing"]].median()
    ax.plot([0, 1], med.values, "-", color=INK, lw=2.5, zorder=4)
    ax.plot([0, 1], med.values, "o", color=INK, ms=7, zorder=4)
    ax.set_yscale("log")
    plain = matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}")
    ax.yaxis.set_major_formatter(plain)
    ax.axhline(1, color="#dddddd", lw=1, zorder=-1)
    ax.set_xlim(-0.35, 1.35)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["next to weak\nNECTIN-4", "next to strong\nNECTIN-4"])
    ax.set_ylabel("CD8 inside ÷ outside tumour edge\n(1 = no barrier)")
    n_down = int(within["strong_lower"].sum())
    ax.set_title(f"Same patient, two kinds of tumour area ({len(within)} patients)\n"
                 f"strong / weak = {test['estimate']:.2f} [{test['ci_low']:.2f}-{test['ci_high']:.2f}], "
                 f"p = {test['p']:.2g}; lower in {n_down} of {len(within)}", fontsize=9.5)
    fig.text(0.01, -0.09, f"{seg_label}.\nEach line is one patient (red = lower next to strong NECTIN-4). "
             "Black = median.\nRatio and p: Poisson model on the raw counts. 0.5 added to CD8 counts for display only.",
             fontsize=7, color=MUTED)
    fig.tight_layout()
    save(fig, out, cfg["figures"]["dpi"])


def figure_quartiles(cores: pd.DataFrame, cfg: dict, out: Path, seg_label: str) -> None:
    """
    T cell entry per core, grouped by NECTIN-4 quartile (same layout and colours as the
    quartile figure format). Quartiles are for display only: the statistic is
    the planned Spearman across all cores, not a test between groups.
    """
    order = ["Q1 lowest", "Q2", "Q3", "Q4 highest"]
    c = cores.assign(cross_plot=np.exp(stats.adjusted_log_crossing(cores)))
    r, p = spearmanr(cores["nectin4"], cores["crossing"])
    rng = np.random.default_rng(cfg["statistics"]["random_seed"])
    fig, ax = plt.subplots(figsize=(5, 5.6))
    data = [np.log10(c.loc[c["quartile"] == q, "cross_plot"]) for q in order]
    bp = ax.boxplot(data, positions=range(4), widths=0.6, patch_artist=True, showfliers=False,
                    medianprops={"color": "#444444", "lw": 1.6}, whiskerprops={"color": "#555555"},
                    capprops={"color": "#555555"}, boxprops={"edgecolor": "#555555", "lw": 0.8})
    for patch, colour in zip(bp["boxes"], QUARTILE_COLOURS):
        patch.set_facecolor(colour)
    for i, d in enumerate(data):
        ax.scatter(i + rng.uniform(-0.12, 0.12, len(d)), d, s=18, facecolor="white", edgecolor="#555555", lw=0.6, zorder=3)
    ax.axhline(0, color="#dddddd", lw=1, zorder=-1)
    ticks = [-2, -1, 0]
    ax.set_yticks(ticks); ax.set_yticklabels([f"{10**t:g}" for t in ticks])
    n = [int((c["quartile"] == q).sum()) for q in order]
    ax.set_xticks(range(4))
    ax.set_xticklabels([f"Q1\n(lowest)\nn = {n[0]}", f"Q2\nn = {n[1]}", f"Q3\nn = {n[2]}", f"Q4\n(highest)\nn = {n[3]}"], fontsize=8.5)
    ax.set_xlabel("Tumour NECTIN-4 quartile (cores)")
    ax.set_ylabel("CD8 inside ÷ outside tumour edge\n(1 = no barrier)")
    ax.set_title("CD8 T cell entry by tumour NECTIN-4 quartile", pad=16)
    ax.text(0, 1.015, f"Spearman across all {len(cores)} cores: ρ = {r:.2f}, p = {p:.2g}", transform=ax.transAxes,
            fontsize=8.5, color=INK, va="bottom")
    fig.text(0.01, -0.07, f"{seg_label}. Boxes: median and interquartile range; dots: cores.\n"
             "The statistic uses every core's NECTIN-4 value; quartiles are for display.\n"
             "0.5 added to CD8 counts for display only.", fontsize=7.5, color=MUTED)
    fig.tight_layout()
    save(fig, out, cfg["figures"]["dpi"])


def figure_sensitivity(sens: pd.DataFrame, cfg: dict, out: Path, seg_label: str) -> None:
    s = sens.iloc[::-1].reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(7.4, 0.32 * len(s) + 1.6))
    main = s["setting"] == "main analysis (frozen settings)"
    ax.axvline(0, color="#999999", lw=1)
    ax.axvline(s.loc[main, "rho"].iat[0], color=BLUE, lw=1, ls=":")
    ax.scatter(s["rho"], s.index, s=[60 if m else 34 for m in main], color=[BLUE if m else GREY for m in main], zorder=3)
    for i, (r, p, n) in enumerate(zip(s["rho"], s["p"], s["cores"])):
        ax.text(0.02, i, f"ρ = {r:+.2f}   p = {p:.1g}   {n} cores", va="center", fontsize=8, color=INK)
    ax.set_yticks(s.index); ax.set_yticklabels(s["setting"], fontsize=8.5)
    ax.set_xlim(-0.7, 0.45)
    ax.set_xlabel("Spearman ρ, core NECTIN-4 vs T cell crossing")
    ax.set_title("Main result under alternative settings (one change at a time)")
    fig.text(0.01, -0.03, f"{seg_label}. Each row changes one setting from config/analysis_config.yaml and reruns the full analysis.",
             fontsize=8, color=MUTED)
    save(fig, out, cfg["figures"]["dpi"])


# -----------------------------------------------------------------------------
# Paper figure: everything on one page, minimal labels (details go in the legend)
# -----------------------------------------------------------------------------
def figure_main(cells: pd.DataFrame, cores: pd.DataFrame, profile_cells: pd.DataFrame, within: pd.DataFrame,
                within_test: pd.Series, cfg: dict, core_images: Path, out: Path) -> None:
    """
    Main figure, least busy version:
      a  representative NECTIN-4-low and -high cores (whole core, zoom, cell classification)
      b  CD8 T cell density across the tumour edge, lowest vs highest NECTIN-4 quartile
      c  T cell entry by NECTIN-4 quartile
      d  T cell entry next to weak vs strong NECTIN-4 areas, within patients
    Only short titles, one stats line per panel and axis labels; everything else
    belongs in the written figure legend.
    """
    st = cfg["statistics"]
    S = cfg["figures"]["zoom_box_um"]
    boxes = cfg["figures"]["representative_cores"]
    info = cores.set_index("core")
    pair = sorted(cfg["figures"]["representative_pair"], key=lambda k: info.loc[k, "nectin4"])
    r, p = spearmanr(cores["nectin4"], cores["crossing"])
    stat_line = f"$\\rho$ = {r:.2f}, $P$ = {p:.2g} ({len(cores)} cores)"

    fig = plt.figure(figsize=(14, 14.8))
    outer = fig.add_gridspec(2, 1, height_ratios=[2.05, 1], hspace=0.26)
    top = outer[0].subgridspec(2, 3, wspace=0.04, hspace=0.06)
    bottom = outer[1].subgridspec(1, 3, wspace=0.42, width_ratios=[1.25, 1, 0.85])

    # ---- a: images --------------------------------------------------------
    for row, core in enumerate(pair):
        img = pixels.read_core_image(core_images, core)
        g = cells[cells["core"] == core]
        ox, oy, _ = align_cells_to_image(img, g)
        x0, y0 = boxes[core]
        rgb = composite(img, cfg)
        h = img.shape[1]
        level = "high" if info.loc[core, "quartile"] in ("Q3", "Q4 highest") else "low"

        ax = fig.add_subplot(top[row, 0])
        ax.imshow(rgb); ax.axis("off")
        ax.add_patch(Rectangle((x0, y0), S, S, fill=False, ec="yellow", lw=1.8))
        ax.plot([60, 260], [h - 50, h - 50], color="white", lw=3)
        ax.text(-0.03, 0.5, f"NECTIN-4 {level}", transform=ax.transAxes, rotation=90,
                ha="right", va="center", fontsize=13, fontweight="bold")
        if row == 0:
            ax.set_title("Whole core", fontsize=12, fontweight="normal")
            ax.text(-0.13, 1.06, "a", transform=ax.transAxes, fontsize=18, fontweight="bold", va="bottom")

        ax = fig.add_subplot(top[row, 1])
        ax.imshow(rgb[y0:y0 + S, x0:x0 + S]); ax.axis("off")
        ax.plot([20, 120], [S - 20, S - 20], color="white", lw=3)
        if row == 0:
            ax.set_title("Zoom", fontsize=12, fontweight="normal")

        ax = fig.add_subplot(top[row, 2])
        gx, gy = g["x"].to_numpy() - ox - x0, g["y"].to_numpy() - oy - y0
        m = (gx >= 0) & (gx < S) & (gy >= 0) & (gy < S)
        gg, gx, gy = g[m], gx[m], gy[m]
        ax.set_facecolor("black")
        for name, mask, size in [
            ("Other non-tumour cell", ~gg["tumour_cell"] & ~gg["cd8_t_cell"], 5),
            ("NECTIN-4– tumour cell", gg["tumour_cell"] & ~gg["n4_positive"], 8),
            ("NECTIN-4+ tumour cell", gg["n4_positive"], 8),
            ("CD8 T cell", gg["cd8_t_cell"], 20),
        ]:
            mm = mask.to_numpy()
            ax.scatter(gx[mm], gy[mm], s=size, c=DOT_COLOURS[name], linewidths=0)
        ax.set_xlim(0, S); ax.set_ylim(S, 0); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        if row == 0:
            ax.set_title("Cell classification", fontsize=12, fontweight="normal")
        else:
            handles = [Line2D([], [], marker="o", ls="", color=c, label=n, markersize=7) for n, c in DOT_COLOURS.items()]
            ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(-0.55, -0.02), ncol=4,
                      fontsize=10, frameon=False, handletextpad=0.2, columnspacing=1.4)

    def letter(ax, txt):
        ax.text(-0.2, 1.1, txt, transform=ax.transAxes, fontsize=18, fontweight="bold", va="bottom")

    def stats_line(ax, txt):
        ax.text(0, 1.02, txt, transform=ax.transAxes, fontsize=9.5, color=INK, va="bottom")

    # ---- b: edge profile --------------------------------------------------
    ax = fig.add_subplot(bottom[0])
    quart = info["quartile"]
    for q, colour, name in (("Q1 lowest", LOW, "NECTIN-4 low (Q1)"), ("Q4 highest", HIGH, "NECTIN-4 high (Q4)")):
        d = profile_cells[profile_cells["core"].map(quart) == q]
        b = stats.bootstrap_band_means(d, "relative", st["bootstrap_repeats"], st["random_seed"]).reindex(range(5))
        ax.fill_between(b.index, b["low"], b["high"], color=colour, alpha=0.18, lw=0)
        ax.plot(b.index, b["mean"], "o-", color=colour, lw=2, ms=5.5, label=name)
    ax.axvspan(1.5, 4.4, color=EDGE_SHADE, zorder=-2)
    ax.axvline(1.5, color="#999999", ls="--", lw=1)
    ax.axhline(1, color="#dddddd", lw=1, zorder=-1)
    ax.text(1.42, 0.97, "Stroma", transform=ax.get_xaxis_transform(), color=MUTED, fontsize=9, va="top", ha="right")
    ax.text(1.58, 0.97, "Tumour", transform=ax.get_xaxis_transform(), color=MUTED, fontsize=9, va="top")
    ax.set_xlim(-0.4, 4.4); ax.set_ylim(0, 1.5)
    ax.set_xticks(range(5)); ax.set_xticklabels(["30–60", "0–30", "0–30", "30–60", ">60"])
    ax.set_xlabel("Distance from tumour edge (µm)")
    ax.set_ylabel("Relative CD8 T cell density")
    ax.set_title("CD8 T cells across the tumour edge", pad=18)
    stats_line(ax, stat_line)
    ax.legend(fontsize=9, loc="lower left", frameon=False)
    letter(ax, "b")

    # ---- c: quartiles -----------------------------------------------------
    ax = fig.add_subplot(bottom[1])
    order = ["Q1 lowest", "Q2", "Q3", "Q4 highest"]
    c = cores.assign(cross_plot=np.exp(stats.adjusted_log_crossing(cores)))
    data = [np.log10(c.loc[c["quartile"] == q, "cross_plot"]) for q in order]
    bp = ax.boxplot(data, positions=range(4), widths=0.62, patch_artist=True, showfliers=False,
                    medianprops={"color": "#444444", "lw": 1.6}, whiskerprops={"color": "#555555"},
                    capprops={"color": "#555555"}, boxprops={"edgecolor": "#555555", "lw": 0.8})
    for patch, colour in zip(bp["boxes"], QUARTILE_COLOURS):
        patch.set_facecolor(colour)
    rng = np.random.default_rng(st["random_seed"])
    for i, d in enumerate(data):
        ax.scatter(i + rng.uniform(-0.12, 0.12, len(d)), d, s=14, facecolor="white", edgecolor="#555555", lw=0.6, zorder=3)
    ax.axhline(0, color="#dddddd", lw=1, zorder=-1)
    ax.set_yticks([-2, -1, 0]); ax.set_yticklabels(["0.01", "0.1", "1"])
    ax.set_xticks(range(4)); ax.set_xticklabels(["Q1", "Q2", "Q3", "Q4"])
    ax.set_xlabel("NECTIN-4 quartile")
    ax.set_ylabel("CD8 T cell entry (inside/outside)")
    ax.set_title("T cell entry by NECTIN-4 quartile", pad=18)
    stats_line(ax, stat_line)
    letter(ax, "c")
    ylim = ax.get_ylim()

    # ---- d: within patient ------------------------------------------------
    ax = fig.add_subplot(bottom[2])
    for _, row in within.iterrows():
        down = row["strong_crossing"] < row["weak_crossing"]
        ax.plot([0, 1], np.log10([row["weak_crossing"], row["strong_crossing"]]), "-",
                color=HIGH if down else LIGHT_GREY, lw=0.9, alpha=0.75, zorder=2)
    ax.scatter(np.zeros(len(within)), np.log10(within["weak_crossing"]), s=14, color=LOW, zorder=3)
    ax.scatter(np.ones(len(within)), np.log10(within["strong_crossing"]), s=14, color=HIGH, zorder=3)
    med = np.log10(within[["weak_crossing", "strong_crossing"]].median().values)
    ax.plot([0, 1], med, "-o", color=INK, lw=2.4, ms=6, zorder=4)
    ax.axhline(0, color="#dddddd", lw=1, zorder=-1)
    ax.set_ylim(ylim)
    ax.set_yticks([-2, -1, 0]); ax.set_yticklabels(["0.01", "0.1", "1"])
    ax.set_xlim(-0.4, 1.4); ax.set_xticks([0, 1]); ax.set_xticklabels(["Weak", "Strong"])
    ax.set_xlabel("NECTIN-4 area")
    ax.set_title("Within patients", pad=18)
    stats_line(ax, f"{within_test['estimate']:.2f}-fold, $P$ = {within_test['p']:.2g} ({len(within)} patients)")
    letter(ax, "d")

    save(fig, out, cfg["figures"]["dpi"])
