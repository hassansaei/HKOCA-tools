# Annotation

Scripts and configs from QC-filtered singlets through the production
annotation object `annotated_leiden_res2.0.h5ad`.

This folder is **not** Snapseed-only. Production Level_1 / Level_2 labels are
manual on Leiden **2.0** (after scPoli #1), with Snapseed used for Level_3 only
at that step. Snapseed Level_1/2/3 on Leiden **1.0** is the earlier automatic
pass that feeds scPoli #1.


## Layout

```text
annotation/
├── README.md
├── rds_to_h5ad/
│   ├── scripts/rds_to_h5ad.r
│   └── config/rds_to_h5ad_parameters.yaml
├── concatenate/
│   ├── scripts/concatenate_filtered_singlets.py
│   └── config/concatenation_parameters.yaml
├── snapseed_leiden1.0/
│   ├── scripts/annotate_snapseed_v5.py
│   ├── scripts/drop_cluster_10.py
│   ├── config/snapseed_annotation_parameters.yaml
│   ├── config/drop_cluster_parameters.yaml
│   └── markers/snapseed_markers_v5.yaml
├── scpoli1_for_manual_annotation/
│   └── scripts/run_scpoli1_for_manual_annotation.py
├── leiden_on_scpoli1/
│   └── scripts/leiden_on_scpoli1_embedding.py
└── build_annotated_leiden_res2.0/
    ├── scripts/build_annotation_leiden_res2.py
    ├── config/leiden_res2.0_manual_L1_L2.yaml
    └── markers/snapseed_markers_v5.yaml   # Level_3 only
```


## Run order (what was done)

| Step | Folder | Script | Role / resolution | Output |
|---|---|---|---|---|
| 1 | `rds_to_h5ad/` | `rds_to_h5ad.r` | QC RDS → h5ad | per-dataset h5ads |
| 2 | `concatenate/` | `concatenate_filtered_singlets.py` | join filtered singlets | concatenated counts |
| 3 | `snapseed_leiden1.0/` | `annotate_snapseed_v5.py` (`--cluster-only`) | Leiden **1.0** | clustered checkpoint |
| 4 | `snapseed_leiden1.0/` | `drop_cluster_10.py` | optional QC drop | cleaned clustered object |
| 5 | `snapseed_leiden1.0/` | `annotate_snapseed_v5.py` | Snapseed L1/L2/L3 on Leiden 1.0 | `annotated_snapseed_v5_leiden_res1.0.h5ad` |
| 6 | `scpoli1_for_manual_annotation/` | `run_scpoli1_for_manual_annotation.py` | scPoli #1 (Snapseed L2 prototypes) | embedding for Leiden 2.0 |
| 7 | `leiden_on_scpoli1/` | `leiden_on_scpoli1_embedding.py` (`--resolution 2.0`) | Leiden on `X_emb` | `leiden_scpoli_res2.0` |
| 8 | `build_annotated_leiden_res2.0/` | `build_annotation_leiden_res2.py` | manual L1/L2 + Snapseed L3; barcode join onto counts | `annotated_leiden_res2.0.h5ad` |

Manual map: `build_annotated_leiden_res2.0/config/leiden_res2.0_manual_L1_L2.yaml`.

## Hand-off to Integration

`annotated_leiden_res2.0.h5ad` is an **annotated counts** object (labels on
expression), not the final scPoli latent atlas. Cleaning, benchmarking, final
scPoli #2, and Leiden **1.5** reannotation live under `../integration/`.

See `../README.md` for the full workflow and how Leiden 1.0 / 2.0 / 1.5 fit together.

