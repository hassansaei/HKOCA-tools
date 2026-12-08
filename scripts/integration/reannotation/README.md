# Post-integration reannotation

Self-contained pipeline for correcting residual mislabels on the
**scPoli-integrated res2.0** atlas, without retraining the model.

## Why reannotation is needed

Initial Level_1 / Level_2 / Level_3 labels come from the res2.0 annotation
lineage (manual L1/L2 on atlas-wide scPoli Leiden 2.0, plus Snapseed Level_3).
That is largely correct at atlas scale, but some **within-lineage pockets**
remain mixed (for example stromal-looking cells inside Nephron, or
proliferative nephron cells labeled off-target).

After integration, those pockets are clearer in the scPoli latent space
(`X_emb`). We therefore:

1. Cluster **within each Level_1** at Leiden **1.5** on `X_emb` (audit
   clustering only).
2. Remap the accepted bad pockets back onto a **new copy** of the same
   integrated object.

Leiden 1.5 does **not** become the atlas main clustering and does **not**
change `X_emb`. It only defines which barcodes to reannotate.

## Input

| File | Role |
|---|---|
| `…/scpoli_integrated_leiden_res2.0_clean.h5ad` | Post-integration atlas (res2.0 annotation lineage). **Never overwritten.** |

## Scripts (run in order)

```bash
cd …/integration/reannotation

# 1) Per-Level_1 Leiden 1.5 + Nephron c2 subclustering (audit)
python audit/01_cluster_lineages_leiden1.5.py

# 2) Apply accepted remaps → new reannotated h5ad
python 02_apply_reannotation.py
```

| Script | Role |
|---|---|
| `audit/01_cluster_lineages_leiden1.5.py` | Per-lineage Leiden 1.5 audit clusters (+ Nephron c2) |
| `02_apply_reannotation.py` | Apply `cluster_remaps.yaml` and write the reannotated object |
| `cluster_remaps.yaml` | Accepted remaps (cluster → new Level_1/2/3 + rationale) |
| `paths.py` | Shared input/output paths and Leiden parameters |

### Leiden parameters (step 01)

| Parameter | Value |
|---|---|
| Representation | `X_emb` (scPoli latent) |
| Scope | each `Level_1` subset separately |
| `n_neighbors` | 15 |
| Leiden resolution | **1.5** |
| `random_state` | 103 |
| Nephron c2 | additional subclustering on `X_emb` → `2_sub0/1/2` |

## Accepted remaps

| Lineage (before) | Cluster | Expected n | To (L1 / L2 / L3) | Why |
|---|---|---:|---|---|
| Stromal_cells | 13 | 14,413 | Nephron / NPC / NPC | Strong Nephron markers (PAX2/8, EPCAM, LYPD1); low stromal |
| Off_target_cells | 10 | 8,252 | Nephron / Proliferative_nephron | PAX2/8 + high cycle markers; not off-target |
| Nephron | 2_sub0 | 7,439 | Stromal_cells / S2 | Stromal signature (PDGFRA, COL14A1); negative Nephron score |
| Nephron | 14 | 6,143 | Nephron / Proliferative_nephron | Highest proliferation in Nephron + PAX2/8 |
| Nephron | 2_sub1 | 5,581 | Nephron / Proliferative_nephron | PAX2/8 + cycle markers; no stromal/segmental signal |
| Nephron | 2_sub2 | 5,237 | Nephron / NPC | Retained as NPC (PAX2/8, EPCAM, LYPD1) |
| Stromal_cells | 20 | 4,305 | Nephron / NPC | Strong Nephron score; kept NPC (not prolif.) due to CDH6/LYPD1 |
| Nephron | 19 | 3,969 | Nephron / Proliferative_nephron | Clean PAX2/8 + cycle markers; segmental ~0 |
| Nephron | 25 | 2,006 | Off_target_cells | Negative Nephron score; mixed neural/off-target |
| Off_target_cells | 29 | 1,448 | Stromal_cells / S2 | Strong PDGFRA / COL14A1 / PRRX1 |
| Stromal_cells | 26 | 110 | Ureteric_Epithelium / Collecting_duct | AQP2 / GATA3 / EPCAM |
| undifferentiated_pluripotent_cells | 32 | 93 | Endothelial_cells | KDR / PECAM1; no pluripotency markers |
| Off_target_cells | 34 | 37 | Nephron / Proximal_tubule / Dev_PT | CUBN / LRP2 / PAX2/8 |
| Off_target_cells | 35 | 27 | Endothelial_cells | KDR / PECAM1 |

Nephron Leiden cluster 2 was split because stromal and proliferative programs
were segregated inside that cluster.

## Outputs

All written under `outputs/` (created on first run):

```text
outputs/
├── objects/
│   └── scpoli_integrated_leiden_res2.0_clean_reannotated.h5ad
├── tables/
│   ├── barcode_leiden1.5_assignments.tsv.gz
│   ├── leiden1.5_per_lineage_cluster_counts.csv
│   ├── step01_clustering_metadata.json
│   ├── reannotation_per_barcode.tsv.gz
│   └── reannotation_per_cluster_summary.csv
└── cache/
    └── nephron_c2_subclusters.csv
```

Step 02 refuses to overwrite an existing reannotated object.

## Layout

```text
reannotation/
├── README.md
├── paths.py
├── cluster_remaps.yaml
├── 02_apply_reannotation.py
├── build_annotated_reannotated.py
├── outputs/
└── audit/
    ├── 01_cluster_lineages_leiden1.5.py
    ├── run_level1_lineage_audit.py
    ├── subcluster_nephron_c2.py
    ├── promote_reannotation.py
    └── run_reannotation_from_precomputed_audit_tables.py
```

## Audit

`audit/` holds Leiden **1.5** within-lineage clustering and related scripts:

| Script | Role |
|---|---|
| `01_cluster_lineages_leiden1.5.py` | Per-lineage Leiden 1.5 audit (+ Nephron c2); pipeline step 1 |
| `run_level1_lineage_audit.py` | Per-lineage Leiden 1.5 audit (exploratory tables/figures) |
| `subcluster_nephron_c2.py` | Nephron c2 subclustering |
| `promote_reannotation.py` | Apply remaps and write reannotated object (full promote path) |
| `run_reannotation_from_precomputed_audit_tables.py` | Apply remaps from precomputed AFTER tables |

Pipeline order: `audit/01_…` then `02_apply_reannotation.py`.
