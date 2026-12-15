# Data (not included in this repository)

The input data are deposited on Borealis (UBC Dataverse) with restricted access and
are available to reviewers on request. Place the files here so this folder contains:

```
data/
├── core_to_patient_map.csv     TMA core -> anonymised patient ID
├── core_qc.csv                 excluded cores and the reason for each
├── cells_cellpose_sam.tsv.gz   QuPath cell measurements, Cellpose-SAM (primary)
├── cells_stardist.tsv.gz       QuPath cell measurements, StarDist (robustness check)
└── core_images/                5-channel core images (pixel analysis and figures)
```

Then run `python run_pipeline.py` from the repository folder (see the main README).
