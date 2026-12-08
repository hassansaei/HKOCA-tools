# Integration

Everything after `annotated_leiden_res2.0.h5ad`: clean the annotated object,
benchmark methods against clean Level_2, train the final scPoli model, then
correct residual labels with a post-integration Leiden **1.5** audit.

Scripts are copies. Nothing here overwrites production objects. Absolute paths
inside scripts and YAML may still point at lab locations.

```text
integration/
├── clean_annotated/   # annotated_leiden_res2.0 → *_clean
├── benchmark/         # scIB vs clean Level_2
├── scpoli/            # final scPoli #2 → scpoli_integrated_leiden_res2.0_clean
└── reannotation/      # per-Level_1 Leiden 1.5 remaps → new reannotated h5ad
```

| Folder | Starts | Ends |
|---|---|---|
| `clean_annotated/` | `annotated_leiden_res2.0.h5ad` | `annotated_leiden_res2.0_clean.h5ad` |
| `benchmark/` | clean Level_2 labels | scIB metric tables |
| `scpoli/` | clean annotated object | `scpoli_integrated_leiden_res2.0_clean.h5ad` |
| `reannotation/` | that integrated object | new `…_clean_reannotated.h5ad` |

## Order

| Step | Folder | Script(s) | Output |
|---|---|---|---|
| 1 | `clean_annotated/` | `build_clean_annotated.py` (+ optional remnant remap) | `annotated_leiden_res2.0_clean.h5ad` |
| 2a | `benchmark/` | `run_integrations.py`, `run_metrics.py`, … | scIB tables under `results/` |
| 2b | `scpoli/` | `run_scpoli_integration.py` + `config.yaml` | `scpoli_integrated_leiden_res2.0_clean.h5ad` |
| 3 | `reannotation/` | `audit/01_cluster_lineages_leiden1.5.py` then `02_apply_reannotation.py` | `…_clean_reannotated.h5ad` |

---

## Upstream hand-off (from Annotation)

Production Level_1 / Level_2 were **not** taken from Snapseed Leiden 1.0 alone.
After Snapseed on unintegrated Leiden **1.0**, an initial **scPoli #1** was
trained using Snapseed Level_2 as prototypes. That embedding was clustered at
Leiden **2.0**, and Level_1 / Level_2 were curated **manually** on those
clusters.

We did **not** keep the integrated object as the annotation product. Only the
**barcode → Leiden 2.0 cluster** mapping was taken from scPoli #1 and joined
back onto the **unintegrated counts** AnnData. The manual Level_1 / Level_2 map
was applied there, and Snapseed assigned **Level_3 only** within each Level_2.
Output of Annotation: `annotated_leiden_res2.0.h5ad` (counts + labels).

```text
Leiden 1.0  → automatic Snapseed (annotation/snapseed_leiden1.0)
Leiden 2.0  → manual production L1/L2 (annotation/; barcode join onto counts)
Leiden 1.5  → within-lineage audit after final scPoli (reannotation/audit/)
```

---

## Workflow in detail

### 1. Clean labels (`clean_annotated/`)

Starting from `annotated_leiden_res2.0.h5ad`, drop one study and remap
`c18_upper` → NPC (`build_clean_annotated.py`), with an optional remnant fix.
Output: `annotated_leiden_res2.0_clean.h5ad`. No Snapseed reannotation and no
scPoli training at this step.

### 2. Benchmark and final scPoli

Both consume the **same** clean Level_2 labels.

**Benchmark** (`benchmark/`): scIB comparison of integration methods against
clean Level_2 (`label_key=Level_2`, `batch_key=sample_id`).

**Final scPoli #2** (`scpoli/`): train scPoli from scratch on the clean
annotated object (`run_scpoli_integration.py`). scPoli #2 embeds cells using
those labels; it does **not** redefine production L1/L2.
Output: `scpoli_integrated_leiden_res2.0_clean.h5ad`. The `res2.0` in the name
refers to the **annotation lineage**, not a new Leiden run at this step.

### 3. Post-integration reannotation (`reannotation/`)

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
promote scripts live under `reannotation/audit/`.

---

## Leiden resolutions in this package

| Resolution | Where | Script | Role |
|---:|---|---|---|
| 2.0 | Annotation (upstream) | `leiden_on_scpoli1_embedding.py`, `build_annotation_leiden_res2.py` | Atlas-wide clusters for **manual** L1/L2; labels joined onto counts |
| (none new) | `scpoli/` | final integration | Keeps res2.0 **annotation lineage** name; does not re-run Leiden 2.0 for labels |
| **1.5** | `reannotation/audit/` | **`01_cluster_lineages_leiden1.5.py`** | Audit clustering **inside each Level_1** on `X_emb` only |

The Leiden **1.5** step never replaces the res2.0 object lineage. Full package
context: `../README.md`.
