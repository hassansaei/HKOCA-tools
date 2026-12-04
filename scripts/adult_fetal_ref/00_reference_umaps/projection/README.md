# Local scVI / scANVI / scArches projection

Organoid → adult / fetal mapping for this project. Computed counts, models, latents,
and UMAP landings land under `00_reference_umaps/projection/`.

## Scripts

| Script | Role |
|--------|------|
| `lib_projection.py` | Paths, hyperparams, small helpers |
| `01_prepare_references.py` | Shared-gene adult / fetal / organoid counts |
| `02_train_map.py` | Train scVI→scANVI; scArches-map organoids (`--atlas adult\|fetal\|both`) |
| `03_land_query.py` | wkNN labels + snap onto reference UMAP (`--atlas`, `--step wknn\|umap\|both`) |

## Outputs

```
00_reference_umaps/projection/
  01_reference/   *_counts_shared.h5ad, *_scANVI_latent*.h5ad
  02_query/       organoid_counts_shared.h5ad
  03_models/      adult_scVI, adult_scANVI, fetal_scVI, fetal_scANVI
  04_projection/  organoid_mapped_*.h5ad, organoid_on_*_umap.h5ad
  05_results/     wkNN crosstabs
  06_figures/     adult/, fetal/
  logs/
```

`scripts/lib_config.py` points section 00–03 at these files.

## Run

```bash
cd organoid_vs_primary_atlas

sbatch scripts/00_reference_umaps/run_prepare_references.sbatch
sbatch scripts/00_reference_umaps/run_train_adult.sbatch   # after prepare
sbatch scripts/00_reference_umaps/run_train_fetal.sbatch
sbatch scripts/00_reference_umaps/run_projection_post.sbatch  # after both trains
```

Or locally:

```bash
python -u scripts/00_reference_umaps/projection/01_prepare_references.py
python -u scripts/00_reference_umaps/projection/02_train_map.py --atlas adult   # GPU
python -u scripts/00_reference_umaps/projection/02_train_map.py --atlas fetal
python -u scripts/00_reference_umaps/projection/03_land_query.py
```

Raw HCKA / fetal / organoid AnnData stay in the workspace; gene space is local
(`00_reference_umaps/inputs/gene_space.tsv`). Prefer `inputs/fetal/*.h5ad` when present.
