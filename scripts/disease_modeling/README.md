# Alport podocyte double difference and kidney GSEA

Main analysis for Alport-associated gene calling in projected disease
podocytes, using HNOCA-style weighted kNN metacells and a cell-level paired
F-test.

**Scope:** podocytes only · `k = 100` · age window day 20–25 ·
`|logFC| > 0.1` · FDR `< 0.05` · detection `> 50%`

---

## Idea

Disease vs atlas can mix true disease effects with organoid-line or protocol
differences relative to a broad reference. The isogenic contrast (disease vs
2G9) is the within-study disease call; the double difference asks whether that
signal remains after correcting both disease and 2G9 against the same atlas
pool.

```text
double_diff = (disease − atlas_D) − (2G9 − atlas_C)
```

- `atlas_D`: matched atlas metacells for each disease podocyte (atlas excl 2G9)
- `atlas_C`: matched atlas metacells for each 2G9 podocyte (same atlas pool)

Genes called Alport-associated must be significant in the isogenic contrast,
detected in disease podocytes, agree in sign with `double_diff`, and not be
Y-linked / XIST.

---

## Scripts

### `scripts/project_alport.py`

Projects Moderate (`1C3_B1`) and Severe (`2F10_B1`) onto the reannotated atlas.
This is the projection used for the DEG / double-diff analysis below.

1. Load preprocessed query counts
   (`alport_projection/data/query/sct_prepared_rna_counts.h5ad`).
2. Align genes to the local scPoli reference panel.
3. Run scPoli query surgery (50 epochs, 40 pretrain, `eta=10`).
4. Transfer Level_2 labels and snap-NN place cells on atlas UMAP (`k=30`).
5. Write `alport_projection/projections/alport_projected.h5ad`.

Helpers: `scripts/scpoli_helpers.py`.

**Query preprocessing (upstream of this script):** the counts object comes from
the HKOCA-tools pipeline on GSE281081 samples (CellBender → QC → per-sample
SCTransform prep → export of **RNA assay raw counts**, not SCT residuals).
That HKOCA run also produced an earlier projection onto the Master Atlas; this
package re-projects the same counts onto the **local reannotated** atlas /
`scPoli_Reference_Model_leiden_res2.0_clean` model.

### `scripts/run_pipeline.py`

Main analysis entry point (assumes `alport_projected.h5ad` already exists):

1. Load atlas obs + latent embedding, and the disease projection object.
2. Select day 20–25 anchors: 2G9 podocytes, and atlas podocytes excluding 2G9
   (samples need ≥20 podocytes in the window).
3. Run three paired-F contrasts and write DEG tables under `contrasts/`:
   - **disease vs 2G9** (isogenic)
   - **disease vs atlas excl 2G9** (`atlas_D`)
   - **2G9 vs atlas excl 2G9** (`atlas_C`)
4. Merge the three gene tables, compute `double_diff`, apply Alport filters,
   write summary and gene tables under `tables/`.
5. Plot the isogenic vs double-diff scatter (`figures/02_…png`).
6. Prerank GSEA on `double_diff` and plot kidney-related terms (`figures/04c_…png`).

### `scripts/lib.py`

Shared helpers for `run_pipeline.py`:

- Default paths to the three h5ad objects (overridable via env vars)
- Constants: `k`, age window, LFC / FDR / detection cuts, disease and 2G9
  sample IDs, Y/XIST gene exclusion list, forced label genes for fig02
- Count extraction from the atlas h5ad (`layers/counts`), log-normalization
- Paired F-test (`f_nonzero`) with BH FDR; drops `MT-*` genes only
- Anchor / query row selection for day 20–25
- wkNN match wrapper (calls `metacell_matching`)
- GSEA over local GMT collections (GO BP/CC, KEGG, Reactome)
- Figure code for fig02 and GSEA bar plots (PNG only, dpi 300)

### `scripts/metacell_matching.py`

HNOCA-style weighted kNN. Builds a query×reference weight matrix with
`jaccard_square` weighting (sklearn `NearestNeighbors` on the latent space),
then row-normalizes weights so each query cell gets a soft metacell as a
weighted mean of reference expression.

### `scripts/scpoli_helpers.py`

scArches / scPoli helpers used by `project_alport.py` (gene alignment, model
load, latent extraction, prototype classification).

---

## Input objects

Defaults resolve under `alport_projection/`:

| Role | Default path |
|---|---|
| Atlas counts and cell metadata | `data/atlas/annotated_reannotated.h5ad` |
| Atlas latent (`X_emb`) | `data/atlas/scpoli_integrated_reannotated_final.h5ad` |
| scPoli reference model | `data/model/scPoli_Reference_Model_leiden_res2.0_clean/` |
| Query counts (pre-projection) | `data/query/sct_prepared_rna_counts.h5ad` |
| Disease projection | `projections/alport_projected.h5ad` |

Override analysis paths if needed:

```bash
export ALPORT_ANNOTATED=/path/to/annotated.h5ad
export ALPORT_INTEGRATED=/path/to/integrated.h5ad
export ALPORT_PROJ=/path/to/alport_projected.h5ad
```

Gene-set GMT files are local copies in `gene_sets/` (no network download).

---

## Analysis steps in more detail

### Matching and DE

For each contrast, every query podocyte is paired with a metacell from the
reference pool in latent space (`k = 100`, `jaccard_square`). The residual
`query − matched` is tested gene-wise with the HNOCA / sc2heoca nonzero
intercept F-test; FDR is Benjamini–Hochberg.

| Contrast | Query | Reference anchors |
|---|---|---|
| disease vs 2G9 | Disease podocytes (1C3, 2F10) | Atlas 2G9_R1/R2, day 20–25 |
| disease vs atlas excl 2G9 | Same disease podocytes | Atlas podocytes day 20–25, 2G9 removed |
| 2G9 vs atlas excl 2G9 | Atlas 2G9 (prefer day 20–25) | Same atlas excl 2G9 pool |

### Double difference and Alport call

After merging on gene symbol:

- `logFC_isogenic` = disease vs 2G9
- `logFC_disease_vs_atlas` = disease vs atlas excl 2G9
- `logFC_2g9_vs_atlas` = 2G9 vs atlas excl 2G9
- `double_diff` = `logFC_disease_vs_atlas − logFC_2g9_vs_atlas`

**Alport-associated** if all of:

- `|logFC_isogenic| > 0.1`
- `FDR_isogenic < 0.05`
- detection in disease podocytes `> 50%`
- `sign(double_diff) == sign(logFC_isogenic)`
- gene not in the Y / XIST exclusion set

### GSEA

Genes are ranked by `double_diff` (tiny isogenic tie-break). Enrichment is
gseapy prerank (500 permutations) on GO BP, GO CC, KEGG, and Reactome.
Kidney-related terms are selected by keyword for the main GSEA figure.

---

## How to run

Projection (only needed if `projections/alport_projected.h5ad` is missing or
should be refreshed):

```bash
cd repro_double_diff_gsea_fdr05
/data-master/pure-workspace/hmami/conda_envs/atlas/bin/python -u scripts/project_alport.py
```

Double-diff + GSEA:

```bash
cd repro_double_diff_gsea_fdr05
/data-master/pure-workspace/hmami/conda_envs/atlas/bin/python -u scripts/run_pipeline.py
```

Runtime is long: object load, three wkNN matches, and GSEA permutations
(plus scPoli surgery if you re-run projection). Progress is printed to stdout.

---

## Outputs

| Path | Content |
|---|---|
| `../../../../projections/alport_projected.h5ad` | Disease projection (from `project_alport.py`) |
| `contrasts/*/tables/01_pairedF_deg.tsv` | Per-contrast DEG table from this run |
| `contrasts/*/tables/00_matching_diagnostics.tsv` | Per-query matching weights |
| `tables/00_summary.csv` | Counts, Spearman ρ, concordance |
| `tables/02_double_diff_all_genes.csv` | Full merge with flags |
| `tables/03_isogenic_DEGs_double_diff.csv` | Isogenic calls that pass detection |
| `tables/04_alport_associated_genes.csv` | Final Alport gene list |
| `tables/10_GSEA_full.tsv` | Full GSEA table |
| `figures/02_isogenic_vs_double_diff.png` | Isogenic logFC vs double difference |
| `figures/04a_gsea_up.png` / `04b_…` / `04c_…` / `04d_…` | GSEA bar plots (04c = kidney) |
| `gsea/` | GSEA TSV copies |
| `run_meta.json` | Run settings + Alport gene list |

Folder layout:

```text
repro_double_diff_gsea_fdr05/
  README.md
  gene_sets/          # GMT files
  scripts/
    project_alport.py
    scpoli_helpers.py
    run_pipeline.py
    lib.py
    metacell_matching.py
  contrasts/          # intermediate DE from this run
  tables/
  figures/
  gsea/
```
