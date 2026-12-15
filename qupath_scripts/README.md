# QuPath scripts

Scripts used to generate the pipeline inputs (QuPath 0.6.0, Automate > Script editor).
Project and image names in the scripts refer to the original QuPath project.

| Script | Output |
|---|---|
| `Cellpose_SAM_full_TMA.groovy` | Cellpose-SAM segmentation of every core (nuclei on DAPI, 4 µm expansion). Resumable: finished cores are skipped. |
| `Exporting.groovy` | Cell measurement table (`*_cells.tsv.gz`) read by the pipeline |
| `Export_core_images.groovy` | 5-channel core images used for the pixel analysis and figures |

Segmentation used cellpose 4.2.1 (`cpsam` model) with the BIOP QuPath Cellpose extension v0.11.3.
