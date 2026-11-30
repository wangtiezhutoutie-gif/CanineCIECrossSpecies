# Figure 1 V3 reproduction

## Level 1: plot from archived coordinates

Set `FIGURE1_SOURCE_DATA_DIR` to the extracted Figure 1 source-data directory and optionally set `FIGURE1_OUTPUT_DIR`, then run:

```powershell
python plot_figure1_v3_from_archived_data.py
```

This reproduces Figure 1 from the frozen coordinates and descriptive cell counts without recalculating either embedding.

## Level 2: rebuild coordinates from original H5AD inputs

`prepare_figure1_source_data.py` documents and implements the exact V1 coordinate-generation path. The canine coordinates are extracted from the frozen `X_umap`; the human visualization-only embedding is rebuilt from the existing log-normalized matrix using the verified fixed parameters. Large H5AD inputs are not redistributed. The human Level-2 run is computationally substantial and was not rerun during packaging; the archived coordinates are authoritative for the submitted figure.

`compute_recovered_cell_composition.py` reconstructs donor/participant lineage counts and proportions from the coordinate tables. All paths are command-line or environment configurable.
