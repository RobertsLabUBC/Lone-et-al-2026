"""
ai053: analysis code for the CODEX bladder cancer tissue microarray.

Question: are CD8 T cells kept out of NECTIN-4-high bladder tumour regions?

Modules (in the order the pipeline uses them):
    config      read the frozen analysis settings
    io          load the QuPath cell table, apply core QC, add patient numbers
    cell_calls  call CD8 T cells, tumour cells, tumour regions, NECTIN-4 areas
    edges       distance of every cell to the tumour edge, T cell crossing per core
    pixels      the same question without cell segmentation (pixel analysis)
    stats       correlations, patient-level and mixed models, controls, sensitivity
    figures     paper and supplementary figures
"""

__version__ = "1.3.0"
