# NECTIN-4 and CD8 T cell exclusion in bladder cancer (CODEX)

Analysis code for the multiplexed immunofluorescence (CODEX / PhenoCycler) analysis of
NECTIN-4 and CD8 T cell entry in Lone et al., 2026.

The pipeline tests whether CD8 T cells enter tumour regions less where tumour cells
express more membrane NECTIN-4, using a TURBT bladder cancer tissue microarray. For each
core, T cell entry is the CD8 T cell density 0-60 µm inside the tumour edge divided by
the density 0-30 µm outside it. The main test is a Spearman correlation between
core-level NECTIN-4 and T cell entry, supported by patient-level and count models, a
within-patient comparison, a segmentation-free pixel analysis, and a sensitivity analysis.

Author: Asana Imanpour (Roberts Lab, University of British Columbia)

## Data availability

Input data are not included in the repository code. For peer review, they are
provided as a password-protected zip attached to the
[v1.0 release](https://github.com/RobertsLabUBC/Lone-et-al-2026/releases/tag/v1.0);
the password is available from the journal editor. Place the files in `data/` as
described in [`data/README.md`](data/README.md).

## Repository contents

```
├── run_pipeline.py          runs the full analysis
├── config/
│   └── analysis_config.yaml all definitions and cutoffs
├── ai053/                   analysis modules
│   ├── io.py                load cell table, core QC, patient map
│   ├── cell_calls.py        CD8 T cells, tumour cells, tumour regions, NECTIN-4 areas
│   ├── edges.py             distance to tumour edge, T cell entry per core
│   ├── pixels.py            segmentation-free pixel analysis
│   ├── stats.py             statistical tests and controls
│   ├── figures.py           figures
│   └── config.py            settings loader
├── steps/                   the seven pipeline steps
├── qupath_scripts/          QuPath scripts used to generate the inputs
├── data/                    input data (not included)
├── environment.yml          Python environment
└── CHANGELOG.md             changes to settings and code
```

## Installation

Requires conda (or Miniconda). Tested with Python 3.11 on macOS (Apple Silicon).

```
conda env create -f environment.yml
conda activate ai053-analysis
```

## Usage

From the repository folder:

```
python run_pipeline.py                            # primary analysis (Cellpose-SAM)
python run_pipeline.py --segmentation stardist    # robustness check (StarDist)
```

A full run takes about 5-10 minutes. Results are written to `results/<segmentation>/`
(`REPORT.md`, `tables/`, `figures/`, `log.txt`).

| Option | Effect |
|---|---|
| `--from N` | run from step N onwards |
| `--only N` | run step N only |
| `--skip N` | skip step N (e.g. `--skip 6` to omit the sensitivity analysis) |

## Pipeline steps

| Step | Description | Main output |
|---|---|---|
| 1 | Load cells, remove debris and excluded cores, call cell types and NECTIN-4 areas | `1_cell_call_summary.csv` |
| 2 | Distance of each cell to the tumour edge; T cell entry and median tumour NECTIN-4 per core | `2_core_results.csv` |
| 3 | Pixel analysis (no segmentation) | `crossing_px` in `2_core_results.csv` |
| 4 | Statistics: core- and patient-level correlations, mixed and count models, within-patient comparison, controls | `4_statistics_summary.csv` |
| 5 | Figures | `figures/` |
| 6 | Sensitivity analysis (one setting changed at a time) | `6_sensitivity.csv` |
| 7 | Summary report | `REPORT.md` |

## Definitions

Exact values are in `config/analysis_config.yaml`.

- **CD8 T cell:** membrane CD8 > 10, CD3e > 20 and pan-CK < 20, or nuclear CD8 > 10 and nuclear CD3e > 20.
- **Tumour cell:** membrane pan-CK above a per-core cutoff (Otsu on log pan-CK, minimum 5), not a T cell.
- **Tumour region:** at least half of cells within 30 µm are tumour cells.
- **NECTIN-4:** membrane signal only (nuclear signal is nonspecific); core level = median over tumour cells.
- **T cell entry:** CD8 density 0-60 µm inside the tumour edge / 0-30 µm outside (1 = no difference). Called the *crossing ratio* in the code.
- **Analysed cores:** ≥ 200 tumour cells, ≥ 10% tumour area, no artefact exclusion, ≥ 10 CD8 T cells at the edge.

Analysis settings were fixed before the primary (Cellpose-SAM) results were analysed.
Later changes and their reasons are listed in `CHANGELOG.md`.

## Methods notes

- Segmentation: Cellpose-SAM (`cpsam`, cellpose 4.2.1) on DAPI at 0.5 µm/pixel, nuclei
  expanded by 4 µm, in QuPath 0.6.0 with the BIOP Cellpose extension v0.11.3.
  Robustness check: StarDist `dsb2018_heavy_augment`, 0.4 µm/pixel, threshold 0.5, 4 µm expansion.

## License

MIT (see `LICENSE`).
