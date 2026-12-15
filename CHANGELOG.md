# Changelog

Changes to the analysis settings and code, with the reason for each.
Settings were frozen in `config/analysis_config.yaml` on 2026-11-28, before the
Cellpose-SAM results were analysed.

## v1.3.0 (2026-12-15): code release

- Code released with the paper. Input data are not included (restricted access on Borealis).
- Input paths in the config point to `data/` (file locations only; no settings changed).

## v1.2.0 to v1.2.4 (2026-11-29): reporting and figures

Display and reporting changes only; no reported number changed.

- Report and summary tables limited to the reported analyses: NECTIN-4 and CD8 T cell
  entry, housekeeping controls (beta-actin, DAPI, Ki67), and exploratory STAT1-linked
  tumour readouts (HLA-A median; PD-L1, IDO1 and HLA-DR as % positive tumour cells,
  positive = above the 99th percentile of stromal cells). The readouts were not pre-specified.
- Within-patient table and figure added (`4_within_patient.csv`, `FigS_within_patient`).
  The within-patient test is unchanged.
- NECTIN-4 display minimum set to 5, the membrane positivity cutoff (figures only).
  Nonspecific nuclear NECTIN-4 signal in low cores is about 3-5 intensity units;
  membrane signal in high cores is about 13-32.
- Figure styling: quartile colour palette, `FigS_quartiles` (Spearman only; a
  Kruskal-Wallis test across quartiles, p = 0.11, was not used because it ignores group order),
  representative pair figure.

## v1.1.2 (2026-11-28): sensitivity run without D-10, B-8 and Q-5

After the first Cellpose-SAM results, cores with a much lower cell yield than with
StarDist were checked by eye. Three analysed cores (D-10, B-8, Q-5) show partial
artefacts (tears, folds, debris). Because this check happened after results were seen,
these cores stay in the main analysis and are excluded only in a labelled sensitivity
run. Cellpose-SAM: rho = -0.30 (p = 0.01) with and without them; StarDist: rho = -0.38
with and -0.37 without (p = 0.001).

## v1.1.1 (2026-11-28): two cores recorded as excluded

M-5 (folded tissue) and F-3 (DAPI too dim) were excluded on image quality. Neither core
was in the analysed set of either segmentation, so no result changed.

## v1.1.0 (2026-11-28): CD8 duplicate merge switched off

Decided after Cellpose-SAM segmentation and before any NECTIN-4 or T cell entry result
was computed; only distances between cells were examined.

| | StarDist | Cellpose-SAM |
|---|---|---|
| CD8 calls removed by a 6 µm merge | 15.1% | 9.3% |
| CD8 calls with another CD8 call < 5 µm away | 10.6% | 4.2% |
| Nearest-neighbour distance, any cell: 5th percentile / median | 4.3 / 6.8 µm | 4.9 / 7.6 µm |

Cellpose-SAM roughly halved the very close CD8 pairs (fewer split nuclei). Neighbouring
cells routinely sit 5-7 µm apart and the CD8-to-CD8 distance distribution has no
separate short-distance peak, so a 6 µm merge would mainly remove real T cells in
contact. The merge is off for both segmentations and is tested in the sensitivity analysis.

## v1.0.0 (2026-11-28): first frozen version

Earlier analysis scripts were consolidated into this pipeline. With the same 73 cores
it reproduces the earlier per-core result exactly (Spearman rho = -0.395), and the pixel
analysis matches core for core. Changes from the earlier scripts, decided before
the Cellpose-SAM results were seen:

1. Usable cores are selected with the current per-core tumour definition (≥ 200 tumour
   cells, ≥ 10% tumour area). The earlier single pan-CK cutoff of 20 missed real tumour.
   StarDist: 77 instead of 73 cores, rho = -0.38 instead of -0.39.
2. Duplicate CD8 calls merged at 6 µm (switched off in v1.1.0).
3. Debris filter recorded (nucleus area 8-400 µm², nuclear DAPI ≥ 5); previously applied but not written down.
4. Core-level NECTIN-4 defined as the median tumour-cell membrane NECTIN-4.
5. Added tests: patient-level correlation, count model with patient-clustered errors, sensitivity analysis.
