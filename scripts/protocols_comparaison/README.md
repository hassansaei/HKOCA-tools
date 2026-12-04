# Protocol comparison — clean rebuild

Self-contained protocol-comparison figures. All outputs stay under
`clean/`

```
clean/
├── README.md
├── between_organoids/          organoid ↔ organoid
│   ├── scripts/
│   │   ├── run_analysis.py     tables/
│   │   ├── plot_figures.py     figures/
│   │   ├── lib_config.py
│   │   └── _lib/               helpers (not entrypoints)
│   ├── figures/{balance,composition,deg}/
│   └── tables/{balance,composition,deg}/
└── vs_primary/                 organoid protocols vs adult/fetal primary
    ├── scripts/
    │   ├── run_analysis.py
    │   ├── plot_figures.py
    │   ├── lib_config.py
    │   └── _lib/
    ├── figures/pairwise_l2/    PNG only
    └── tables/pairwise_l2/     CSV only
```

Each branch has two mains: `run_analysis.py` (tables) and `plot_figures.py` (figures).

---

## 1. Between organoids

Compares differentiation protocols **within organoids** (no primary tissue).

### Analyses

1. **Nephron vs stromal balance**  
   From `annotated_reannotated.h5ad` + metadata. One point per `dataset_id`:
   Level_1 Nephron % vs Stromal %. Protocol = mode of `diff_protocol`.
   Classical Takasato studies are labelled `Takasato` for the red domain.

2. **Level_2 composition**  
   From `organoid_counts_shared.h5ad`. Sample-level fractions for Morizane /
   Takasato / Freedman (modified merged into canonical). ANOVA + Tukey for
   types with ≥50 cells/sample.

3. **Pairwise protocol DEGs**  
   edgeR QLF on organoid pseudobulks. Contrasts: Morizane vs Takasato,
   Morizane vs Freedman, Takasato vs Freedman. Positive logFC = higher in the
   first protocol. FDR < 0.05, |logFC| > 0.25.

### Key figures

| File | Meaning |
|------|---------|
| `figures/balance/stroma_vs_nephron_by_dataset_protocol.png` | Balance scatter with Takasato / Morizane / Freedman domain ellipses |
| `figures/composition/mean_composition_stacked_by_protocol.png` | Mean Level_2 stacked bars; % labels for segments >10% |
| `figures/composition/fraction_boxplots_by_protocol.png` | Sample-level fractions + ANOVA brackets |
| `figures/deg/deg_up_down_by_contrast.png` | Up/down DEG counts per cell type × contrast |
| `figures/deg/deg_counts_by_celltype_contrast.png` | Total significant DEGs |

### Run

```bash
cd protocol_comparison_hnoca_style/clean/between_organoids/scripts
export ALLOW_LOGIN_NODE=1
/data-master/pure-workspace/hmami/conda_envs/atlas/bin/python run_analysis.py
/data-master/pure-workspace/hmami/conda_envs/atlas/bin/python plot_figures.py
```



---

## 2. Vs primary

How each organoid protocol differs from matched adult or fetal primary, then
protocol vs protocol via pathway NES.

### Analyses

For each Level_2 cell type × primary (adult / fetal):

1. Start from prerank GSEA in `vs_primary/tables/gsea/gsea_all.csv`
   (rank = edgeR logFC organoid-protocol vs primary; Hallmark + GO).

2. Keep kidney-focused pathways (transport terms only for Proximal tubule).

3. **ΔNES = NES(A) − NES(B)** for Morizane vs Takasato, Morizane vs Freedman,
   Takasato vs Freedman. A term is kept if FDR ≤ 0.25 in ≥1 of the two
   protocols; top 40 by |ΔNES|.

Red = first protocol more organoid-up (or less down) vs primary than the second.

### Outputs

| Location | Content |
|----------|---------|
| `tables/pairwise_l2/*_protocol_pairwise_kidney_heatmap.csv` | ΔNES matrices |
| `figures/pairwise_l2/*_protocol_pairwise_kidney_heatmap.png` | Heatmaps |

### Run

```bash
cd protocol_comparison_hnoca_style/clean/vs_primary/scripts
/data-master/pure-workspace/hmami/conda_envs/atlas/bin/python run_analysis.py
/data-master/pure-workspace/hmami/conda_envs/atlas/bin/python plot_figures.py
```

Upstream GSEA comes from `vs_primary/scripts/00–03`. This clean branch only
rebuilds the pairwise kidney panels from that table.

---

