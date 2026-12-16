# Data (not included in this repository)

For peer review, the input data are provided as a password-protected zip
(`Lone-et-al-2026_data_encrypted.zip`) attached to the
[v1.0 release](https://github.com/RobertsLabUBC/Lone-et-al-2026/releases/tag/v1.0)
of this repository; the password is available from the journal editor. Open it with
7-Zip (Windows) or The Unarchiver / Keka (Mac).

Place the files here so this folder contains:

```
data/
├── core_to_patient_map.csv     TMA core -> anonymised patient ID
├── core_qc.csv                 excluded cores and the reason for each
├── cells_cellpose_sam.tsv.gz   QuPath cell measurements, Cellpose-SAM (primary)
├── cells_stardist.tsv.gz       QuPath cell measurements, StarDist (robustness check)
└── core_images/                5-channel core images (pixel analysis and figures)
```

Then run `python run_pipeline.py` from the repository folder (see the main README).
