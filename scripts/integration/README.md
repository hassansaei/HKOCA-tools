# Annotation and integration package

HKOCA organoid atlas workflow as two folders: `annotation/` and `integration/`.
Scripts are copies. Nothing here overwrites production objects. Absolute paths
inside scripts and YAML may still point at lab locations.

```text
scripts/
├── annotation/
│   ├── rds_to_h5ad/
│   ├── concatenate/
│   ├── snapseed_leiden1.0/
│   ├── scpoli1_for_manual_annotation/
│   ├── leiden_on_scpoli1/
│   └── build_annotated_leiden_res2.0/
└── integration/
    ├── clean_annotated/
    ├── benchmark/
    ├── scpoli/
    └── reannotation/
```

| Folder | Starts | Ends |
|---|---|---|
| `annotation/` | QC-filtered singlets | `annotated_leiden_res2.0.h5ad` |
| `integration/clean_annotated/` | that annotated object | `annotated_leiden_res2.0_clean.h5ad` |
| `integration/benchmark/` | clean Level_2 labels | scIB metric tables |
| `integration/scpoli/` | clean annotated object | `scpoli_integrated_leiden_res2.0_clean.h5ad` |
| `integration/reannotation/` | that integrated object | new `…_clean_reannotated.h5ad` |

---

## Flowchart

GitHub renders the Mermaid diagram below.

```mermaid
flowchart TD

    subgraph ANN["Annotation"]
        direction TB

        A1["Concatenate filtered singlets"]
        A2["Unintegrated counts AnnData"]
        A3["Leiden resolution 1.0 on unintegrated data"]
        A4["Optional: drop Leiden cluster 10"]
        A5["Snapseed automatic Level_1 / Level_2 / Level_3"]
        A6[("annotated_snapseed_v5_leiden_res1.0.h5ad")]

        A1 --> A2 --> A3 --> A4 --> A5 --> A6

        B1["scPoli #1 training<br/>prototypes = Snapseed Level_2"]
        B2[("scPoli #1 integrated object<br/>X_emb")]
        B3["Leiden on X_emb<br/>resolution 2.0 selected"]
        B4["Manual Level_1 and Level_2<br/>on Leiden 2.0 clusters"]
        B5["Barcode join only:<br/>cluster IDs → unintegrated counts"]
        B6["Snapseed Level_3 only<br/>within each Level_2"]
        B7[("annotated_leiden_res2.0.h5ad<br/>counts + labels")]

        A6 --> B1 --> B2 --> B3 --> B4 --> B5 --> B6 --> B7

        B_NOTE["Do not continue on the integrated object<br/>as the annotation product"]
        B5 -.-> B_NOTE
    end

    subgraph INT["Integration"]
        direction TB

        C1["Clean annotated reference"]
        C2["Drop one study<br/>remap c18_upper to NPC"]
        C3[("annotated_leiden_res2.0_clean.h5ad")]

        B7 --> C1 --> C2 --> C3

        D1["scIB benchmark<br/>label_key = Level_2"]
        D2["scPoli #2 from scratch<br/>same clean Level_2 labels"]
        D3[("scpoli_integrated_leiden_res2.0_clean.h5ad")]

        C3 --> D1
        C3 --> D2 --> D3

        E1["Per-Level_1 Leiden 1.5 audit on X_emb<br/>all lineages + Nephron c2 split"]
        E2["Apply cluster_remaps.yaml<br/>new copy only"]
        E3[("…_clean_reannotated.h5ad")]

        D3 --> E1 --> E2 --> E3
    end
```

```text
Leiden 1.0  → automatic Snapseed (annotation/snapseed_leiden1.0)
Leiden 2.0  → manual production L1/L2; barcode join onto counts (annotation/)
Leiden 1.5  → within-lineage audit after final scPoli (integration/reannotation/)
```

---

## Workflow in detail

### 1. Annotation: from singlets to `annotated_leiden_res2.0`

**RDS to h5ad** (`annotation/rds_to_h5ad/`): convert QC-filtered Seurat RDS
objects to AnnData.

**Concatenate** (`annotation/concatenate/`): merge filtered singlet h5ads into
one counts object (22 datasets; 934,235 cells; 24,100 genes; inner join;
standardized `sample_id` / `study` / `sc_protocol`).

**Snapseed on Leiden 1.0** (`annotation/snapseed_leiden1.0/`):
normalize (`target_sum=1e4`), log1p, 3,000 HVGs (`seurat`, batched), PCA
(`n_comps=50`), neighbors (`n_neighbors=20`, `n_pcs=30`), Leiden resolution
**1.0** (`random_state=42`), UMAP (`random_state=42`). Optionally drop Leiden
cluster 10 (67,633 cells; 934,235 → 866,602). Then Snapseed
(`annotate_hierarchy`, `score_flag_threshold=0.6`) assigns automatic Level_1 /
Level_2 / Level_3. Output: `annotated_snapseed_v5_leiden_res1.0.h5ad`. These
automatic labels feed scPoli #1; they are **not** the final production L1/L2.

**scPoli #1** (`annotation/scpoli1_for_manual_annotation/`):
train scPoli on raw counts using Snapseed Level_2 as prototypes
(`condition_keys=study, sample_id`; 4,000 HVGs `seurat_v3` by study;
`hidden_layer_sizes=[128,128,128]`; `latent_dim=30`; `embedding_dims=20`;
`recon_loss=nb`; 80 pretrain + 20 prototype epochs; `batch_size=2048`) to obtain
`X_emb`.

**Leiden 2.0 on that embedding** (`annotation/leiden_on_scpoli1/`):
neighbors on `X_emb` (`n_neighbors=15`, `random_state=42`), Leiden resolution
**2.0** (`random_state=42`) → `leiden_scpoli_res2.0`.

**Build production annotated object** (`annotation/build_annotated_leiden_res2.0/`):
we do **not** keep the integrated object as the annotation product. Only the
**barcode → Leiden 2.0 cluster** mapping is taken from scPoli #1 and joined back
onto the **unintegrated counts** AnnData (original expression preserved):
1. Read `barcode → leiden_scpoli_res2.0` from the scPoli #1 integrated object.
2. Join those cluster IDs onto the counts AnnData by barcode.
3. Apply the manual Level_1 / Level_2 map in
   `config/leiden_res2.0_manual_L1_L2.yaml`.
4. Run Snapseed for **Level_3 only** under each Level_2 (constrained subtypes,
   e.g. precursor vs mature within podocytes).
5. Write `annotated_leiden_res2.0.h5ad`.

Previous Snapseed labels are kept as `*_snapseed_v5_prev`. Production Level_1 /
Level_2 are **manual on Leiden 2.0**, with Snapseed L3 on top.

### 2. Integration: clean labels

(`integration/clean_annotated/`)

Starting from `annotated_leiden_res2.0.h5ad`, drop study
`d10_1016_j_stem_2021_12_010` (19,203 cells; ~98% off-target/muscle; leaving
847,399 cells) and remap `c18_upper` → NPC (7,542 cells), with an optional
remnant fix. Output: `annotated_leiden_res2.0_clean.h5ad`. No Snapseed
reannotation and no scPoli training at this step.

### 3. Integration: benchmark and final scPoli

Both consume the **same** clean Level_2 labels.

**Benchmark** (`integration/benchmark/`): scIB comparison of integration
methods against clean Level_2 (`label_key=Level_2`, `batch_key=sample_id`;
10 non-overlapping sample windows; `subsample_seed=42`; 3,000 HVGs per
iteration, `seurat_v3` by `sample_id`).

**Final scPoli #2** (`integration/scpoli/`): train scPoli from scratch on the
clean annotated object (`run_scpoli_integration.py`; same architecture and
two-phase training as above; UMAP `random_state=99`, `min_dist=0.8`,
`spread=1.0`). scPoli #2 embeds cells using those labels; it does **not**
redefine production L1/L2. Output: `scpoli_integrated_leiden_res2.0_clean.h5ad`.
The `res2.0` in the name refers to the **annotation lineage**, not a new Leiden
run at this step.

### 4. Integration: post-integration reannotation

(`integration/reannotation/`)

After the final embedding, some within-lineage pockets remain mixed. The
reannotation pipeline corrects those labels **without** retraining scPoli.

1. `audit/01_cluster_lineages_leiden1.5.py`  
   Split cells by existing Level_1. Within **every** Level_1, run Leiden at
   resolution **1.5** on final `X_emb` (`n_neighbors=15`, `random_state=103`).
   Additionally split Nephron Leiden-1.5 cluster 2 into `2_sub0` / `2_sub1` /
   `2_sub2`. This is an **audit clustering** only: it selects barcodes to
   re-label; it does not replace atlas-wide Leiden 2.0 or change `X_emb`.

2. `02_apply_reannotation.py`  
   Apply accepted remaps from `cluster_remaps.yaml` onto a **new** copy of the
   integrated object (`…_clean_reannotated.h5ad`). The source integrated file is
   never overwritten.

Shared paths and Leiden 1.5 parameters live in `paths.py`. Related audit and
promote scripts live under `integration/reannotation/audit/`.

---

## Script ownership by Leiden resolution

| Resolution | Where | Script |
|---:|---|---|
| 1.0 | `annotation/snapseed_leiden1.0/` | `annotate_snapseed_v5.py` |
| 2.0 | `annotation/leiden_on_scpoli1/` + `build_annotated_leiden_res2.0/` | `leiden_on_scpoli1_embedding.py`, `build_annotation_leiden_res2.py` |
| 1.5 | `integration/reannotation/audit/` | `01_cluster_lineages_leiden1.5.py` then `../02_apply_reannotation.py` |
