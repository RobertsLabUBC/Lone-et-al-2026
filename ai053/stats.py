"""
Statistics. Every test answers the same question in a different way:
do cores (or patients, or areas) with more NECTIN-4 let fewer CD8 T cells
cross into the tumour?

Main test        : Spearman correlation, core NECTIN-4 vs crossing ratio
Patient level    : same, with each patient's cores pooled (cores are not independent)
Mixed model      : log crossing ~ log NECTIN-4, random intercept per patient
Count model      : CD8 counts with a cell-count offset (no ratios of small numbers),
                   errors clustered by patient
Within patient   : strong- vs weak-NECTIN-4 areas of the same patient's tumour
"""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy.stats import spearmanr

warnings.filterwarnings("ignore", category=RuntimeWarning)
warnings.filterwarnings("ignore", module="statsmodels")

LOG2 = np.log(2)


def result(test: str, estimate: float, p: float, n: str, low: float = np.nan, high: float = np.nan, note: str = "") -> dict:
    """One row of the statistics summary table."""
    return {"test": test, "estimate": estimate, "ci_low": low, "ci_high": high, "p": p, "n": n, "note": note}


def adjusted_log_crossing(t: pd.DataFrame) -> pd.Series:
    """log crossing with 0.5 added to the CD8 counts, so cores with 0 T cells on one side stay usable."""
    return np.log(((t["cd8_in"] + 0.5) / t["cells_in"]) / ((t["cd8_out"] + 0.5) / t["cells_out"]))


# -----------------------------------------------------------------------------
# Main correlations
# -----------------------------------------------------------------------------
def core_spearman(cores: pd.DataFrame, x: str = "nectin4", y: str = "crossing", label: str = "") -> dict:
    d = cores[[x, y, "patient"]].dropna()
    rho, p = spearmanr(d[x], d[y])
    return result(label or f"Spearman, {x} vs {y} (per core)", rho, p, f"{len(d)} cores, {d['patient'].nunique()} patients")


def patient_spearman(cores: pd.DataFrame, cells: pd.DataFrame) -> dict:
    """Pool each patient's cores: summed counts for crossing, median over all tumour cells for NECTIN-4."""
    sums = cores.groupby("patient")[["cd8_in", "cd8_out", "cells_in", "cells_out"]].sum()
    with np.errstate(divide="ignore"):
        crossing = (sums["cd8_in"] / sums["cells_in"]) / (sums["cd8_out"] / sums["cells_out"])
    tum = cells[cells["tumour_cell"] & cells["core"].isin(cores["core"])]
    n4 = tum.groupby("patient")["Membrane: NECTIN-4: Mean"].median()
    d = pd.DataFrame({"crossing": crossing, "nectin4": n4}).dropna()
    rho, p = spearmanr(d["nectin4"], d["crossing"])
    return result("Spearman, NECTIN-4 vs crossing (per patient, cores pooled)", rho, p, f"{len(d)} patients")


def mixed_model(cores: pd.DataFrame) -> dict:
    """log crossing ~ log NECTIN-4, random intercept per patient."""
    d = cores.assign(log_cross=adjusted_log_crossing(cores), log_n4=np.log(cores["nectin4"].clip(lower=0.01)))
    d = d.replace([np.inf, -np.inf], np.nan).dropna(subset=["log_cross", "log_n4"])
    fit = smf.mixedlm("log_cross ~ log_n4", d, groups=d["patient"]).fit(reml=True)
    b, (lo, hi) = fit.params["log_n4"], fit.conf_int().loc["log_n4"]
    label = "Mixed model, log crossing ~ log NECTIN-4 (random effect: patient)"
    return result(label, np.exp(b * LOG2), fit.pvalues["log_n4"], f"{len(d)} cores, {d['patient'].nunique()} patients",
                  np.exp(lo * LOG2), np.exp(hi * LOG2), "estimate = fold change in crossing per doubling of NECTIN-4")


def count_model(edges: pd.DataFrame, cores: pd.DataFrame, cfg: dict) -> dict:
    """
    Poisson model of CD8 counts in the inside/outside bands with log(cells) offset and a
    fixed effect per core; the inside x log NECTIN-4 interaction is the crossing effect.
    Errors are clustered by patient (GEE).
    """
    e = cfg["edges"]
    side = np.where((edges["signed_um"] > -e["outside_band_um"]) & (edges["signed_um"] <= 0), 0,
                    np.where((edges["signed_um"] > 0) & (edges["signed_um"] <= e["inside_band_um"]), 1, -1))
    d = edges.assign(inside=side)
    d = d[(d["inside"] >= 0) & d["core"].isin(cores["core"])]
    d = d.groupby(["core", "patient", "inside"])["cd8"].agg(cd8="sum", cells="size").reset_index()
    d["log_n4"] = np.log(d["core"].map(cores.set_index("core")["nectin4"]).clip(lower=0.01))
    fit = smf.gee("cd8 ~ inside + inside:log_n4 + C(core)", groups="patient", data=d,
                  family=sm.families.Poisson(), offset=np.log(d["cells"])).fit()
    k = "inside:log_n4"
    lo, hi = fit.conf_int().loc[k]
    return result("Count model (Poisson GEE, clustered by patient)", np.exp(fit.params[k] * LOG2), fit.pvalues[k],
                  f"{d['core'].nunique()} cores, {d['patient'].nunique()} patients",
                  np.exp(lo * LOG2), np.exp(hi * LOG2), "estimate = fold change in crossing per doubling of NECTIN-4")


def _within_patient_counts(edges: pd.DataFrame, cores: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    """
    CD8 T cells and all cells per patient, split by side of the edge (inside/outside)
    and by area type (next to strong vs weak NECTIN-4). Keeps only patients that
    have both area types, both sides of the edge, and at least one CD8 T cell.
    """
    e = cfg["edges"]
    z = edges[edges["core"].isin(cores["core"])]
    z = z[(z["signed_um"] > -e["outside_band_um"]) & (z["signed_um"] <= e["inside_band_um"])].copy()
    z["inside"] = (z["signed_um"] > 0).astype(int)
    z["strong"] = z["near_strong_n4"].astype(int)
    a = z.groupby(["patient", "strong", "inside"])["cd8"].agg(cd8="sum", cells="size").reset_index()
    a = a[a.groupby(["patient", "strong"])["cells"].transform("size") == 2]
    a = a[a.groupby("patient")["strong"].transform("nunique") == 2]
    return a[a.groupby("patient")["cd8"].transform("sum") > 0]


def within_patient_table(edges: pd.DataFrame, cores: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    """
    One row per patient: T cell crossing next to weak and next to strong NECTIN-4 areas.
    For display only (0.5 is added to the CD8 counts so a side with 0 T cells still
    gives a number). The test itself is within_patient_areas, run on the raw counts.
    """
    a = _within_patient_counts(edges, cores, cfg)
    w = a.pivot_table(index="patient", columns=["strong", "inside"], values=["cd8", "cells"])
    rows = []
    for patient, r in w.iterrows():
        row = {"patient": patient}
        for strong, name in [(0, "weak"), (1, "strong")]:
            cd8_in, cd8_out = r[("cd8", strong, 1)], r[("cd8", strong, 0)]
            cells_in, cells_out = r[("cells", strong, 1)], r[("cells", strong, 0)]
            row.update({f"{name}_cd8_in": int(cd8_in), f"{name}_cd8_out": int(cd8_out),
                        f"{name}_cells_in": int(cells_in), f"{name}_cells_out": int(cells_out),
                        f"{name}_crossing": ((cd8_in + 0.5) / cells_in) / ((cd8_out + 0.5) / cells_out)})
        rows.append(row)
    t = pd.DataFrame(rows)
    t["strong_lower"] = t["strong_crossing"] < t["weak_crossing"]
    return t


def within_patient_areas(edges: pd.DataFrame, cores: pd.DataFrame, cfg: dict) -> dict:
    """Within the same patient: crossing next to strong- vs weak-NECTIN-4 tumour areas (Poisson GEE)."""
    a = _within_patient_counts(edges, cores, cfg)
    fit = smf.gee("cd8 ~ inside*strong + C(patient)", groups="patient", data=a,
                  family=sm.families.Poisson(), offset=np.log(a["cells"])).fit()
    k = "inside:strong"
    lo, hi = fit.conf_int().loc[k]
    return result("Within patient: strong vs weak NECTIN-4 areas", np.exp(fit.params[k]), fit.pvalues[k],
                  f"{a['patient'].nunique()} patients", np.exp(lo), np.exp(hi),
                  "estimate = crossing next to strong areas / next to weak areas")


def quartiles(cores: pd.DataFrame) -> pd.Series:
    """Label each core by its quarter of NECTIN-4 (Q1 lowest ... Q4 highest)."""
    return pd.qcut(cores["nectin4"], 4, labels=["Q1 lowest", "Q2", "Q3", "Q4 highest"])


# -----------------------------------------------------------------------------
# Controls: is it a staining artefact, and is it specific to NECTIN-4?
# -----------------------------------------------------------------------------
def marker_controls(cells: pd.DataFrame, cores: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    """Spearman of each control marker (median over tumour cells, per core) with crossing."""
    tum = cells[cells["tumour_cell"] & cells["core"].isin(cores["core"])]
    rows = []
    for name, col in cfg["statistics"]["control_markers"].items():
        level = tum.groupby("core")[col].median()
        d = pd.DataFrame({"m": cores["core"].map(level), "c": cores["crossing"]}).dropna()
        rho, p = spearmanr(d["m"], d["c"])
        group = ("NECTIN-4" if name == "NECTIN-4" else
                 "housekeeping / quality" if name in cfg["statistics"]["housekeeping_markers"] else
                 "luminal / epithelial" if name in cfg["statistics"]["luminal_markers"] else "other tumour")
        rows.append({"marker": name, "group": group, "rho": rho, "p": p, "cores": len(d)})
    return pd.DataFrame(rows)


def immune_readouts(cells: pd.DataFrame, cores: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    """
    Exploratory: per core, each STAT1/interferon readout (see config) on tumour cells,
    correlated with core NECTIN-4 and with T cell crossing.
    """
    st = cfg["statistics"]
    analysed = cells[cells["core"].isin(cores["core"])]
    tum = analysed[analysed["tumour_cell"]]
    stroma = analysed[~analysed["tumour_cell"] & ~analysed["cd8_t_cell"]
                      & (analysed["Membrane: Pan-Cytokeratin: Mean"] < st["readout_stroma_panck_max"])]
    n4 = cores.set_index("core")["nectin4"]
    crossing = cores.set_index("core")["crossing"]
    rows = []
    for name, spec in st["immune_readouts"].items():
        col = spec["column"]
        if spec["summary"] == "median":
            level = tum.groupby("core")[col].median()
            unit = "median intensity"
        else:
            cut = stroma[col].quantile(st["readout_positive_stroma_quantile"])
            level = 100 * (tum[col] > cut).groupby(tum["core"]).mean()
            unit = f"% positive (> {cut:.1f})"
        r_n4, p_n4 = spearmanr(n4, level.reindex(n4.index), nan_policy="omit")
        r_cx, p_cx = spearmanr(crossing, level.reindex(crossing.index), nan_policy="omit")
        rows.append({"readout": name, "summary": unit, "rho_vs_nectin4": r_n4, "p_vs_nectin4": p_n4,
                     "rho_vs_crossing": r_cx, "p_vs_crossing": p_cx, "cores": int(level.reindex(n4.index).notna().sum())})
    out = pd.DataFrame(rows)
    out["p_vs_nectin4_bonferroni"] = (out["p_vs_nectin4"] * len(out)).clip(upper=1)
    return out


def bootstrap_band_means(profile: pd.DataFrame, value: str, repeats: int, seed: int) -> pd.DataFrame:
    """Mean per band with 95% CI, resampling patients (not cores) with replacement."""
    rng = np.random.default_rng(seed)
    d = profile.dropna(subset=[value])
    patients = d["patient"].unique()
    by_patient = {p: g for p, g in d.groupby("patient")}
    boots = []
    for _ in range(repeats):
        pick = rng.choice(patients, len(patients))
        boots.append(pd.concat([by_patient[p] for p in pick]).groupby("band")[value].mean())
    b = pd.DataFrame(boots)
    return pd.DataFrame({"mean": d.groupby("band")[value].mean(), "low": b.quantile(0.025), "high": b.quantile(0.975)})
