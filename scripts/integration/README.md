# Integration

Everything after `annotated_leiden_res2.0.h5ad`: clean the annotated object,
benchmark methods against clean Level_2, train the final scPoli model, then
correct residual labels with a post-integration Leiden **1.5** audit.

```text
integration/
├── clean_annotated/   # annotated_leiden_res2.0 → *_clean
├── benchmark/         # scIB vs clean Level_2
├── scpoli/            # final scPoli #2 → scpoli_integrated_leiden_res2.0_clean
└── reannotation/      # per-Level_1 Leiden 1.5 remaps → new reannotated h5ad
```

No production overwrite: reannotation writes a **new** object; configs/scripts
here are copies.

## Order

| Step | Folder | Script(s) | Output |
|---|---|---|---|
| 1 | `clean_annotated/` | `build_clean_annotated.py` (+ optional remnant remap) | `annotated_leiden_res2.0_clean.h5ad` |
| 2a | `benchmark/` | `run_integrations.py`, `run_metrics.py`, … | scIB tables under `results/` |
| 2b | `scpoli/` | `run_scpoli_integration.py` + `config.yaml` | `scpoli_integrated_leiden_res2.0_clean.h5ad` |
| 3 | `reannotation/` | `audit/01_cluster_lineages_leiden1.5.py` then `02_apply_reannotation.py` | `…_clean_reannotated.h5ad` |

Benchmark and final scPoli both consume the **same** clean Level_2 labels.
scPoli #2 does not redefine production L1/L2; it embeds cells using those labels.

## Leiden resolutions in this package

| Resolution | Where | Script | Role |
|---:|---|---|---|
| 2.0 | Annotation (upstream) | `build_annotated_leiden_res2.0/.../build_annotation_leiden_res2.py` | Atlas-wide clusters for **manual** L1/L2 |
| (none new) | `scpoli/` | final integration | Keeps res2.0 **annotation lineage** name; does not re-run Leiden 2.0 for labels |
| **1.5** | `reannotation/audit/` | **`01_cluster_lineages_leiden1.5.py`** | Audit clustering **inside each Level_1** on `X_emb` only |

The Leiden **1.5** step never replaces the res2.0 object lineage. See the
workflow section in `../README.md`.
