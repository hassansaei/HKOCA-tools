# Clean atlas rebuild report: scPoli Leiden res2.0 clean

- Folder: `/data-master/pure-workspace/labss/hmami/atlas_shortcut/integration_scpoli_leiden_res2.0_clean`

## What was done

1. Built cleaned annotated concatenated object `annotated_leiden_res2.0_clean.h5ad` from `annotation_leiden_res2.0/objects/annotated_leiden_res2.0.h5ad`.
2. Dropped study `d10_1016_j_stem_2021_12_010` entirely (~98% off-target / muscle).
3. Remapped Leiden-c18 upper spatial part to `Level_1=Nephron`, `Level_2=Level_3=Nephron_progenitor_cells` (barcode list from seed99 c18 two-part KMeans split). c18_lower kept as S2.
4. Retrained scPoli from scratch on the cleaned annotated object (HVG 4000, pretrain 80, train 100, latent, neighbors, UMAP).
5. UMAP layout: `random_state=99`, `min_dist=0.8`, `spread=1.0` (same preferred layout family as seed99).
6. Exploratory Leiden `leiden_clean_explore_res1.0` / `leiden_clean_explore_res2.0` computed for exploration only, not used to redefine biology labels.
7. Visualisations via `plot_scpoli_umap_comparisons.py` (Comparison_* + stacked bars) into `figures/`.

## What was NOT done

- No re-concatenation of per-study singlets.
- No full SnapSeed re-annotation.
- Old `leiden_scpoli_res2.0` cluster-to-label map was not reapplied (clusters would shift after retrain).
- Prior folders (`integration_scpoli*`, `annotation_leiden_res2.0`) were not overwritten.

## Key numbers

- Source cells: 866,602
- Dropped (`d10_1016_j_stem_2021_12_010`): 19,203
- Clean / integrated cells: 847,399
- c18_upper remapped to NPC: 7,542
- c18_lower kept S2: 3,219
- c18_upper barcodes missing after drop (expected if in dropped study): 3

- Integrated object: `/data-master/pure-workspace/labss/hmami/atlas_shortcut/integration_scpoli_leiden_res2.0_clean/objects/scpoli_integrated_leiden_res2.0_clean.h5ad`
- Clean annotated object: `/data-master/pure-workspace/labss/hmami/atlas_shortcut/integration_scpoli_leiden_res2.0_clean/objects/annotated_leiden_res2.0_clean.h5ad`
- Model dir: `/data-master/pure-workspace/labss/hmami/atlas_shortcut/integration_scpoli_leiden_res2.0_clean/models/scPoli_Reference_Model_leiden_res2.0_clean`

## Outputs

- `objects/annotated_leiden_res2.0_clean.h5ad`
- `objects/scpoli_integrated_leiden_res2.0_clean.h5ad`
- figures and tables under the clean integration folder
- this report
