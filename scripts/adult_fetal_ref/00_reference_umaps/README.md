# 00 — Reference atlases and UMAPs

## Methods

We start from two primary kidney references that later stages use as the ground truth for presence, DE, and similarity.

**Adult.** The adult map comes from the Human Kidney Cell Atlas (HCKA). We keep only cells labelled `disease == normal` with `sampled_site_condition` in `{healthy, adjacent}` and drop diseased tissue. That leaves roughly 599k cells. Broad annotations (`broad_annotation`) are taken as provided by the atlas. scVI → scANVI is **trained locally** (see `projection/`); organoids are mapped with scArches onto that reference.

**Fetal.** The fetal map merges three public datasets (Stewart, Hochane, Tran) restricted to **numeric** post-fertilization weeks **9–17**. Embryonic stage, Carnegie stage, and other cells without a week number in that range are excluded. Author labels are mapped to a shared `harmonized_celltype` vocabulary. Integration is Harmony on 50 PCs from 3,000 HVGs (batch = dataset), followed by neighbors, UMAP, and Leiden clustering (~48k cells). A separate fetal scVI/scANVI model is trained on shared-gene counts for organoid mapping.

**Organoid soft landing.** After scANVI mapping, organoid cells are placed in each reference UMAP via weighted kNN (k = 100, Jaccard-square weights) for label transfer, then soft-averaged UMAP coordinates. Figures may use a sharpened landing (top-10 neighbors, weight power 2); full-k soft coordinates are kept for analysis.

Presence scores (blue→red UMAPs) are **not** computed here — that lives in section 01.

## Scripts

```bash
# Upstream processing (adult filter audit; fetal Harmony from local inputs)
python scripts/00_reference_umaps/upstream/process_adult.py
# requires 00_reference_umaps/inputs/fetal/{stewart,hochane,tran}.h5ad
# (or falls back to fetal_new_3_datasets/ for prepare)
python scripts/00_reference_umaps/upstream/process_fetal.py

# Local scANVI train + organoid projection (see projection/README.md)
sbatch scripts/00_reference_umaps/run_prepare_references.sbatch
sbatch scripts/00_reference_umaps/run_train_adult.sbatch      # after prepare
sbatch scripts/00_reference_umaps/run_train_fetal.sbatch
sbatch scripts/00_reference_umaps/run_projection_post.sbatch  # after both trains
# equivalent: 01_prepare_references.py → 02_train_map.py → 03_land_query.py

# Annotation UMAPs (uses local projection objects)
python scripts/00_reference_umaps/plot_broad_umaps.py

# Organoid-on-reference overlays (Level_2, confidence, transferred labels)
python scripts/00_reference_umaps/plot_mapping_umaps.py

# Rebuild wkNN / soft landing tables only if needed (slow)
# python scripts/00_reference_umaps/compute_mapping.py
```

Outputs:

- `00_reference_umaps/figures/`, `00_reference_umaps/tables/`
- `00_reference_umaps/full_projection/{adult,fetal}/`
- `00_reference_umaps/projection/` — counts, models, mapped queries, UMAP landings

Primary datasets are listed in `00_reference_umaps/tables/reference_datasets.csv`.
