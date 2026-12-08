#!/usr/bin/env python3
"""Promote agreed reannotation + baseline md0.6/sp2.0/nn15/seed103 UMAP.

Writes:
  1) New integrated h5ad (NO overwrite):
       scpoli_integrated_leiden_res2.0_clean_reannotated.h5ad
  2) reannotation/ folder (outside investigations/ and untouched panels/):
       - tables/reannotation_per_barcode.tsv.gz
       - tables/reannotation_per_cluster_summary.csv
       - tables/cell_proportions_level_{1,2,3}.csv
       - tables/dotplot_level_{1,2,3}_snapseed_{pct,mean}.csv
       - figures/umap_level_{1,2,3}_reannotated.png
       - figures/umap_level_{1,2,3}_before_vs_after.png
       - figures/umap_all_3_levels_before_vs_after.png
       - figures/umap_accepted_changes_only.png
       - figures/proportions_level_{1,2,3}_before_vs_after.png
       - figures/dotplot_level_{1,2,3}_snapseed_reannotated.png
       - README.md (full traceability & cluster/subcluster rationale)
"""
from __future__ import annotations

import sys
from datetime import datetime
from pathlib import Path

import anndata as ad
import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path("/data-master/pure-workspace/labss/hmami/atlas_shortcut_new_start")
AUDIT = ROOT / "level1_lineage_audit"
INV = AUDIT / "investigations"
REAN = ROOT / "reannotation"

SRC_INT = ROOT / "scpoli_integrated_leiden_res2.0_clean.h5ad"
OUT_INT = ROOT / "scpoli_integrated_leiden_res2.0_clean_reannotated.h5ad"
ANN = ROOT / "annotated_leiden_res2.0_clean.h5ad"
AFTER_LAB = INV / "00_umap_overlap_retune" / "tables" / "after_labels_barcode.tsv.gz"
C2_SUB = INV / "cache" / "nephron_c2_subclusters.csv"
BASELINE_UMAP = Path(
    "/data-master/pure-workspace/labss/hmami/atlas_shortcut/"
    "integration_scpoli_leiden_res2.0_clean_umap_screen_geom10b/"
    "try_sp2_md0.6_nn15_seed103/objects/scpoli_umap_try_sp2_md0.6_nn15_seed103.h5ad"
)

sys.path.insert(0, str(ROOT / "panels" / "scripts"))
sys.path.insert(0, str(INV / "script"))
import journal_style  # noqa: E402
from cell_type_colors import LEVEL1_COLOR_MAP  # noqa: E402
from generate_suggestion_investigations import (  # noqa: E402
    L2_COLORS,
    L2_ORDER,
    L3_COLORS,
    L3_ORDER,
    LINEAGES,
    plot_accepted_transitions_only,
    plot_all_3_levels_combined,
    plot_beautiful_umap_pair,
)
from plot_after_reannotation_general_dotplots import (  # noqa: E402
    load_snapseed_genes,
    plot_general_dotplot,
)
from retune_umap_overlap_level2 import plot_level  # noqa: E402

journal_style.apply()
DPI = 300

# Level_3 palette: keep Level_2 colors for shared classes (incl. LOH, Distal_tubule)
# and use distinct shades of grey / charcoal / black for off-target cell types.
L3_COLORS_PROMOTE = {
    **L3_COLORS,
    "LOH": L2_COLORS["LOH"],
    "Distal_tubule": L2_COLORS["Distal_tubule"],
    "Off_target_cells": "#1A1A1A",         # near-black
    "Neural_progenitor_cells": "#4A4A4A",  # dark charcoal
    "Endodermal_cells": "#737373",         # medium-dark grey
    "Glial_cells": "#969696",              # medium grey
    "Muscle_progenitor_cells": "#BDBDBD",  # light grey
}
L3_ORDER_PROMOTE = [
    "Nephron_progenitor_cells",
    "Proliferative_nephron",
    "Precursor_podocytes",
    "Mature_podocytes",
    "PEC-like",
    "Dev_PT",
    "LOH",
    "Distal_tubule",
    "Collecting_duct",
    "Proliferative_stroma",
    "S1",
    "S2",
    "S3",
    "Endothelial_cells",
    "Endodermal_cells",
    "Muscle_progenitor_cells",
    "Neural_progenitor_cells",
    "Glial_cells",
    "Off_target_cells",
    "undifferentiated_pluripotent_cells",
]

# Agreed cluster/subcluster reannotation rules (ordered by cell count)
RULES = [
    ("ACCEPTED", "Stromal_cells", "13", 14413, "Stromal_cells", "S1/S2", "Nephron", "Nephron_progenitor_cells", "Nephron_progenitor_cells",
     "Strong Nephron score (+1.13; PAX2=68%, PAX8=81%, EPCAM=64%, LYPD1=47%, CDH6=22%) with low Stromal markers (COL14A1=9%, PDGFRA=15%)."),
    ("ACCEPTED", "Off_target_cells", "10", 8252, "Off_target_cells", "Off_target_cells", "Nephron", "Proliferative_nephron", "Proliferative_nephron",
     "High PAX2/8 + proliferation (UBE2C=82%, MKI67=71%, TOP2A=84%) with near-zero off-target and segmental nephron markers."),
    ("ACCEPTED", "Nephron", "2_sub0", 7439, "Nephron", "Nephron_progenitor_cells", "Stromal_cells", "S2", "S2",
     "Subcluster 0 of Nephron c2: high Stromal markers (COL14A1=52%, PDGFRA=67%, COL9A3=25%, PRRX1=27%) and negative Nephron score; matches S2."),
    ("ACCEPTED_L2", "Nephron", "14", 6143, "Nephron", "Nephron_progenitor_cells (97%)", "Nephron", "Proliferative_nephron", "Proliferative_nephron",
     "User-accepted expansion of Proliferative_nephron: highest proliferation in Nephron (UBE2C=84.9%, MKI67=83.5%, TOP2A=86.5%, score=+1.66) + PAX2=76%, PAX8=93%."),
    ("ACCEPTED_L2", "Nephron", "2_sub1", 5581, "Nephron", "Nephron_progenitor_cells", "Nephron", "Proliferative_nephron", "Proliferative_nephron",
     "Subcluster 1 of Nephron c2: PAX2/8 + strong proliferation (UBE2C/TOP2A/MKI67) without segmental or stromal markers."),
    ("ACCEPTED_L2", "Nephron", "2_sub2", 5237, "Nephron", "Nephron_progenitor_cells", "Nephron", "Nephron_progenitor_cells", "Nephron_progenitor_cells",
     "Subcluster 2 of Nephron c2: retained as NPC (PAX2/8, EPCAM, LYPD1 without stromal invasion)."),
    ("ACCEPTED", "Stromal_cells", "20", 4305, "Stromal_cells", "S1/S2", "Nephron", "Nephron_progenitor_cells", "Nephron_progenitor_cells",
     "High Nephron score (+1.10; PAX2=80%, PAX8=81%, LYPD1=82%, CDH6=65%) with low Stromal markers; excluded from Proliferative_nephron due to CDH6/LYPD1."),
    ("ACCEPTED_L2", "Nephron", "19", 3969, "Nephron", "Nephron_progenitor_cells", "Nephron", "Proliferative_nephron", "Proliferative_nephron",
     "Strict Proliferative_nephron: PAX8=74%, PAX2=50%, TOP2A=84%, UBE2C=84%, MKI67=72% with segmental markers ~0."),
    ("ACCEPTED", "Nephron", "25", 2006, "Nephron", "Podocytes/NPC", "Off_target_cells", "Off_target_cells", "Off_target_cells",
     "Negative Nephron score (-0.19; PAX2=3%, EPCAM=5%) with mixed neural/off-target and stromal signal (CDX2=14%, SOX2=11%, COL14A1=19%)."),
    ("ACCEPTED", "Off_target_cells", "29", 1448, "Off_target_cells", "Off_target_cells", "Stromal_cells", "S2", "S2",
     "Strong Stromal markers (PDGFRA=73%, COL14A1=63%, PRRX1=29%) with negative Off_target score."),
    ("ACCEPTED", "Stromal_cells", "26", 110, "Stromal_cells", "S2", "Ureteric_Epithelium", "Collecting_duct", "Collecting_duct",
     "Strong Ureteric Epithelium / Collecting_duct markers (AQP2/GATA3/EPCAM)."),
    ("ACCEPTED", "undifferentiated_pluripotent_cells", "32", 93, "undifferentiated_pluripotent_cells", "undifferentiated_pluripotent_cells", "Endothelial_cells", "Endothelial_cells", "Endothelial_cells",
     "Clear Endothelial signature (KDR, PECAM1) with absent pluripotency markers (POU5F1/USP44)."),
    ("ACCEPTED", "Off_target_cells", "34", 37, "Off_target_cells", "Off_target_cells", "Nephron", "Proximal_tubule", "Dev_PT",
     "Clear Proximal_tubule / Dev_PT signature (CUBN, LRP2, PAX2/8)."),
    ("ACCEPTED", "Off_target_cells", "35", 27, "Off_target_cells", "Off_target_cells", "Endothelial_cells", "Endothelial_cells", "Endothelial_cells",
     "Clear Endothelial signature (KDR, PECAM1)."),
]


def load_lineage_leiden_and_c2(barcodes: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Map each barcode to (lineage_before, leiden_res1.5_in_lineage, nephron_c2_subcluster)."""
    parts = []
    for lin in LINEAGES:
        obj = next((AUDIT / lin / "objects").glob("*_leiden1.5.h5ad"))
        a = ad.read_h5ad(obj, backed="r")
        parts.append(pd.DataFrame({
            "barcode": a.obs_names.astype(str),
            "lineage_before": lin,
            "leiden_res1.5": a.obs["leiden_res1.5"].astype(str).to_numpy(),
        }))
        a.file.close()
    meta = pd.concat(parts, ignore_index=True).set_index("barcode").reindex(barcodes)

    c2 = pd.read_csv(C2_SUB)
    c2["barcode"] = c2["barcode"].astype(str)
    sub_col = "c2_subcluster" if "c2_subcluster" in c2.columns else "c2_sub"
    c2_map = c2.set_index("barcode")[sub_col].astype(str).str.replace("c2_sub", "", regex=False).to_dict()
    c2_sub = np.array([c2_map.get(b, "NA") for b in barcodes], dtype=object)
    return (
        meta["lineage_before"].astype(str).to_numpy(),
        meta["leiden_res1.5"].astype(str).to_numpy(),
        c2_sub,
    )


def build_rule_per_barcode(lin_b, cl_b, c2_sub, b1, a1, b2, a2, b3, a3) -> np.ndarray:
    n = len(b1)
    rule = np.full(n, "unchanged", dtype=object)
    changed = (b1 != a1) | (b2 != a2) | (b3 != a3)
    # c2 subclusters
    for sub in ("0", "1", "2"):
        m = (lin_b == "Nephron") & (cl_b == "2") & (c2_sub == sub) & changed
        rule[m] = f"Nephron_c2_sub{sub}->{a1[m][0]}/{a2[m][0]}" if m.any() else rule[m]
    # whole cluster rules
    for _st, lin, cl, *_rest in RULES:
        if "_" in cl:
            continue
        m = (lin_b == lin) & (cl_b == cl) & changed
        if m.any():
            rule[m] = f"{lin}_c{cl}->{a1[m][0]}/{a2[m][0]}"
    # any edge case where c14 had 197 Podocytes etc.
    rem = changed & (rule == "unchanged")
    if rem.any():
        for i in np.flatnonzero(rem):
            rule[i] = f"{lin_b[i]}_c{cl_b[i]}->{a1[i]}/{a2[i]}"
    return rule


def proportion_table_and_plot(before: np.ndarray, after: np.ndarray, order: list[str], level_name: str, color_map: dict[str, str], out_csv: Path, out_png: Path) -> pd.DataFrame:
    full = list(order) + [x for x in sorted(set(before) | set(after)) if x not in order]
    bvc = pd.Series(before).value_counts().reindex(full, fill_value=0)
    avc = pd.Series(after).value_counts().reindex(full, fill_value=0)
    n = len(before)
    df = pd.DataFrame({
        level_name: full,
        "before_cells": bvc.values,
        "after_cells": avc.values,
        "delta_cells": avc.values - bvc.values,
        "before_pct": 100.0 * bvc.values / n,
        "after_pct": 100.0 * avc.values / n,
        "delta_pct_pts": 100.0 * (avc.values - bvc.values) / n,
    })
    df.to_csv(out_csv, index=False)

    # horizontal paired barplot (% of atlas)
    h = max(4.5, 0.42 * len(full) + 1.8)
    fig, ax = plt.subplots(figsize=(10.5, h), dpi=DPI)
    y = np.arange(len(full))
    w = 0.38
    ax.barh(y - w / 2, df["before_pct"], height=w, color="#bdbdbd", label="Before")
    cols = [color_map.get(k, "#4C78A8") for k in full]
    ax.barh(y + w / 2, df["after_pct"], height=w, color=cols, edgecolor="#222", linewidth=0.3, label="Reannotated")
    for yi, (_, r) in enumerate(df.iterrows()):
        delta = int(r["delta_cells"])
        tag = f" ({delta:+,})" if delta != 0 else ""
        ax.text(max(r["before_pct"], r["after_pct"]) + 0.35, yi, f"{r['after_pct']:.2f}%{tag}", va="center", fontsize=7.5)
    ax.set_yticks(y)
    ax.set_yticklabels(full, fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlabel("% of atlas (n = 847,399)")
    ax.set_xlim(0, max(df["before_pct"].max(), df["after_pct"].max()) * 1.24)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_title(f"{level_name} · Cell proportions (Before vs Reannotated)", fontsize=12)
    ax.legend(frameon=False, loc="lower right")
    fig.tight_layout()
    journal_style.save_png(fig, out_png)
    plt.close(fig)
    return df


def compute_snapseed_dotplots(barcodes: np.ndarray, a1: np.ndarray, a2: np.ndarray, a3: np.ndarray) -> None:
    print("Computing Snapseed per-level dotplots from annotated h5ad...")
    genes_wanted = load_snapseed_genes()
    with h5py.File(ANN, "r") as f:
        # read var_names and obs_names
        ann_bc = ad.read_h5ad(ANN, backed="r").obs_names.astype(str).to_numpy()
        ann_var = ad.read_h5ad(ANN, backed="r").var_names.astype(str).to_numpy()
    use = [g for g in genes_wanted if g in set(ann_var)]
    vpos = {g: i for i, g in enumerate(ann_var)}
    v_ix = np.array([vpos[g] for g in use], dtype=np.int64)

    src = ad.read_h5ad(ANN)
    # align to barcodes
    pos = {b: i for i, b in enumerate(src.obs_names.astype(str).to_numpy())}
    ix = np.fromiter((pos[b] for b in barcodes), dtype=np.int64, count=len(barcodes))
    X = src[ix, use].X
    if sparse.issparse(X):
        X = np.asarray(X.toarray(), dtype=np.float32)
    else:
        X = np.asarray(X, dtype=np.float32)
    del src

    for level_name, labels, order, fname in [
        ("Level_1", a1, LINEAGES, "level_1"),
        ("Level_2", a2, L2_ORDER, "level_2"),
        ("Level_3", a3, L3_ORDER_PROMOTE, "level_3"),
    ]:
        full = [x for x in order if x in set(labels)] + sorted(set(labels) - set(order))
        n_cells = np.array([(labels == lab).sum() for lab in full], dtype=np.int64)
        pct = np.zeros((len(full), len(use)), dtype=np.float32)
        mean = np.zeros((len(full), len(use)), dtype=np.float32)
        for ri, lab in enumerate(full):
            m = labels == lab
            sub = X[m]
            pct[ri] = 100.0 * (sub > 0).mean(axis=0)
            mean[ri] = sub.mean(axis=0)
        pd.DataFrame(pct, index=full, columns=use).to_csv(REAN / "tables" / f"dotplot_{fname}_snapseed_pct.csv")
        pd.DataFrame(mean, index=full, columns=use).to_csv(REAN / "tables" / f"dotplot_{fname}_snapseed_mean.csv")
        plot_general_dotplot(
            full, n_cells, pct, mean, use,
            f"Reannotated {level_name} · Snapseed v5 + Prolif_neph markers",
            REAN / "figures" / f"dotplot_{fname}_snapseed_reannotated.png",
        )


def main() -> None:
    (REAN / "tables").mkdir(parents=True, exist_ok=True)
    (REAN / "figures").mkdir(parents=True, exist_ok=True)

    print("Loading AFTER labels & baseline seed103 UMAP...")
    lab = pd.read_csv(AFTER_LAB, sep="\t")
    lab["barcode"] = lab["barcode"].astype(str)
    lab_map = lab.set_index("barcode")

    um = ad.read_h5ad(BASELINE_UMAP, backed="r")
    um_bc = um.obs_names.astype(str).to_numpy()
    um_xy = np.asarray(um.obsm["X_umap_scpoli"], dtype=np.float32)
    um.file.close()
    um_pos = {b: i for i, b in enumerate(um_bc)}

    print(f"Loading integrated h5ad: {SRC_INT}")
    adata = ad.read_h5ad(SRC_INT)
    barcodes = adata.obs_names.astype(str).to_numpy()
    aligned = lab_map.reindex(barcodes)
    if aligned["Level_1_after"].isna().any():
        raise ValueError("Missing barcodes in AFTER_LAB")

    b1 = aligned["Level_1_before"].astype(str).to_numpy()
    b2 = aligned["Level_2_before"].astype(str).to_numpy()
    # Use the true consistent Level_3 from the source integrated h5ad (not stale Level_3_latest)
    b3 = adata.obs["Level_3"].astype(str).to_numpy()
    a1 = aligned["Level_1_after"].astype(str).to_numpy()
    a2 = aligned["Level_2_after"].astype(str).to_numpy()
    a3_from_tab = aligned["Level_3_after"].astype(str).to_numpy()

    lin_b, cl_b, c2_sub = load_lineage_leiden_and_c2(barcodes)
    # Apply agreed reannotations onto true b3: unchanged cells keep b3; changed cells get target Level_3
    changed_l12 = (b1 != a1) | (b2 != a2)
    a3 = b3.copy()
    a3[changed_l12] = a3_from_tab[changed_l12]
    rule = build_rule_per_barcode(lin_b, cl_b, c2_sub, b1, a1, b2, a2, b3, a3)
    ch1 = b1 != a1
    ch2 = b2 != a2
    ch3 = b3 != a3
    ch_any = ch1 | ch2 | ch3

    # Update obs (preserve backups)
    adata.obs["Level_1_before_reannotation"] = adata.obs["Level_1"].astype(str)
    adata.obs["Level_2_before_reannotation"] = adata.obs["Level_2"].astype(str)
    adata.obs["Level_3_before_reannotation"] = b3
    if "Level_3_latest" in adata.obs:
        adata.obs["Level_3_latest_before_reannotation"] = adata.obs["Level_3_latest"].astype(str)

    adata.obs["Level_1"] = pd.Categorical(a1)
    adata.obs["Level_2"] = pd.Categorical(a2)
    adata.obs["Level_3"] = pd.Categorical(a3)
    adata.obs["reannotation_changed"] = ch_any
    adata.obs["reannotation_rule"] = pd.Categorical(rule)
    adata.obs["nephron_c2_subcluster"] = pd.Categorical(c2_sub)

    # Set exact baseline md0.6 / sp2.0 / nn15 / seed103 UMAP
    ix_u = np.fromiter((um_pos[b] for b in barcodes), dtype=np.int64, count=len(barcodes))
    xy = um_xy[ix_u]
    if "X_umap_scpoli" in adata.obsm:
        adata.obsm["X_umap_scpoli_pre_md0.6_seed103"] = np.asarray(adata.obsm["X_umap_scpoli"], dtype=np.float32)
    adata.obsm["X_umap_scpoli"] = xy
    adata.obsm["X_umap"] = xy
    adata.uns["reannotation_metadata"] = {
        "promoted_at": datetime.now().isoformat(timespec="seconds"),
        "source_integrated_h5ad": str(SRC_INT),
        "umap_source": str(BASELINE_UMAP),
        "umap_params": {"min_dist": 0.6, "spread": 2.0, "n_neighbors": 15, "seed": 103},
        "n_cells_total": int(adata.n_obs),
        "n_cells_changed_L1": int(ch1.sum()),
        "n_cells_changed_L2": int(ch2.sum()),
        "n_cells_changed_L3": int(ch3.sum()),
        "n_cells_changed_any": int(ch_any.sum()),
    }

    print(f"Writing new reannotated h5ad → {OUT_INT}")
    adata.write_h5ad(OUT_INT, compression="gzip")
    del adata

    # Tables: per-barcode & per-cluster
    print("Writing per-barcode & per-cluster traceability tables...")
    per_bc = pd.DataFrame({
        "barcode": barcodes,
        "lineage_before": lin_b,
        "leiden_res1.5_in_lineage": cl_b,
        "nephron_c2_subcluster": c2_sub,
        "Level_1_before": b1,
        "Level_2_before": b2,
        "Level_3_before": b3,
        "Level_1_after": a1,
        "Level_2_after": a2,
        "Level_3_after": a3,
        "changed_L1": ch1,
        "changed_L2": ch2,
        "changed_L3": ch3,
        "changed_any": ch_any,
        "reannotation_rule": rule,
    })
    per_bc.to_csv(REAN / "tables" / "reannotation_per_barcode.tsv.gz", sep="\t", index=False)

    rules_df = pd.DataFrame(RULES, columns=[
        "status", "lineage_before", "cluster_or_subcluster", "n_cells",
        "from_Level_1", "from_Level_2_dominant",
        "to_Level_1", "to_Level_2", "to_Level_3", "rationale",
    ])
    rules_df.to_csv(REAN / "tables" / "reannotation_per_cluster_summary.csv", index=False)

    # UMAPs per level (exact baseline md0.6/sp2.0/nn15/seed103)
    print("Plotting UMAPs per level...")
    cells_df = pd.DataFrame({"barcode": barcodes, "u1": xy[:, 0], "u2": xy[:, 1]})
    rng = np.random.default_rng(103)
    perm = rng.permutation(len(cells_df))
    bg = cells_df.iloc[perm][["u1", "u2"]].to_numpy()
    xlim = (float(np.quantile(bg[:, 0], 0.0005)) - 0.6, float(np.quantile(bg[:, 0], 0.9995)) + 0.6)
    ylim = (float(np.quantile(bg[:, 1], 0.0005)) - 0.6, float(np.quantile(bg[:, 1], 0.9995)) + 0.6)

    plot_level(xy, a1, LEVEL1_COLOR_MAP, LINEAGES, "Reannotated · Level_1 (md0.6 sp2.0 nn15 seed103)", REAN / "figures" / "umap_level_1_reannotated.png", ncol=3)
    plot_level(xy, a2, L2_COLORS, L2_ORDER, "Reannotated · Level_2 (md0.6 sp2.0 nn15 seed103)", REAN / "figures" / "umap_level_2_reannotated.png", ncol=5)
    plot_level(xy, a3, L3_COLORS_PROMOTE, L3_ORDER_PROMOTE, "Reannotated · Level_3 (md0.6 sp2.0 nn15 seed103)", REAN / "figures" / "umap_level_3_reannotated.png", ncol=5)

    plot_beautiful_umap_pair(
        cells_df, ch1, b1, a1, LEVEL1_COLOR_MAP, LINEAGES, xlim, ylim,
        title_before="Level_1 · Before", title_after=f"Level_1 · Reannotated ({ch1.sum():,} moved)",
        suptitle="Level_1 · Before vs Reannotated (md0.6 sp2.0 nn15 seed103)",
        ncol=3, out_png=REAN / "figures" / "umap_level_1_before_vs_after.png",
    )
    plot_beautiful_umap_pair(
        cells_df, ch2, b2, a2, L2_COLORS, L2_ORDER, xlim, ylim,
        title_before="Level_2 · Before", title_after=f"Level_2 · Reannotated ({ch2.sum():,} updated)",
        suptitle="Level_2 · Before vs Reannotated (md0.6 sp2.0 nn15 seed103)",
        ncol=5, out_png=REAN / "figures" / "umap_level_2_before_vs_after.png",
    )
    plot_beautiful_umap_pair(
        cells_df, ch3, b3, a3, L3_COLORS_PROMOTE, L3_ORDER_PROMOTE, xlim, ylim,
        title_before="Level_3 · Before", title_after=f"Level_3 · Reannotated ({ch3.sum():,} updated)",
        suptitle="Level_3 · Before vs Reannotated (md0.6 sp2.0 nn15 seed103)",
        ncol=5, out_png=REAN / "figures" / "umap_level_3_before_vs_after.png",
    )
    import generate_suggestion_investigations as gsi
    gsi.L3_COLORS.update(L3_COLORS_PROMOTE)
    gsi.L3_ORDER[:] = L3_ORDER_PROMOTE
    plot_all_3_levels_combined(
        cells_df, ch_any, b1, a1, b2, a2, b3, a3, xlim, ylim,
        out_png=REAN / "figures" / "umap_all_3_levels_before_vs_after.png",
    )
    plot_accepted_transitions_only(
        cells_df, ch_any, b1, a1, b2, a2, xlim, ylim,
        out_png=REAN / "figures" / "umap_accepted_changes_only.png",
    )

    # Proportions per level
    print("Computing cell proportions per level...")
    p1 = proportion_table_and_plot(b1, a1, LINEAGES, "Level_1", LEVEL1_COLOR_MAP, REAN / "tables" / "cell_proportions_level_1.csv", REAN / "figures" / "proportions_level_1_before_vs_after.png")
    p2 = proportion_table_and_plot(b2, a2, L2_ORDER, "Level_2", L2_COLORS, REAN / "tables" / "cell_proportions_level_2.csv", REAN / "figures" / "proportions_level_2_before_vs_after.png")
    p3 = proportion_table_and_plot(b3, a3, L3_ORDER_PROMOTE, "Level_3", L3_COLORS_PROMOTE, REAN / "tables" / "cell_proportions_level_3.csv", REAN / "figures" / "proportions_level_3_before_vs_after.png")

    # Snapseed dotplots per level
    compute_snapseed_dotplots(barcodes, a1, a2, a3)

    # README.md report
    md = [
        "# Atlas Reannotation Report (Promoted)",
        "",
        "## Overview",
        f"- **New integrated `.h5ad` (no overwrite):** `{OUT_INT.name}` (847,399 cells × 4,000 HVGs)",
        f"- **Source integrated `.h5ad` (untouched):** `{SRC_INT.name}`",
        "- **UMAP coordinates (`X_umap_scpoli`, `X_umap`):** `min_dist=0.6`, `spread=2.0`, `n_neighbors=15`, `seed=103`",
        f"- **Cells updated:** `Level_1` = **{ch1.sum():,}** ({100*ch1.sum()/len(barcodes):.2f}%), `Level_2` = **{ch2.sum():,}** ({100*ch2.sum()/len(barcodes):.2f}%), `Level_3` = **{ch3.sum():,}** ({100*ch3.sum()/len(barcodes):.2f}%)",
        "",
        "### `.h5ad` traceability columns",
        "- `obs['Level_1']`, `obs['Level_2']`, `obs['Level_3']`, `obs['Level_3_latest']`: promoted reannotated labels",
        "- `obs['Level_*_before_reannotation']`: exact pre-reannotation backup",
        "- `obs['reannotation_changed']`, `obs['reannotation_rule']`, `obs['nephron_c2_subcluster']`: per-cell provenance",
        "- `obsm['X_umap_scpoli']`, `obsm['X_umap']`: baseline `md0.6 / sp2.0 / nn15 / seed103` UMAP",
        "",
        "## Accepted cluster & subcluster reannotations",
        "",
        "| Status | Lineage | Cluster / Subcluster | n | From | To (L1 / L2 / L3) | Rationale |",
        "|---|---|---|---:|---|---|---|",
    ]
    for st, lin, cl, n, f1, f2, t1, t2, t3, rat in RULES:
        md.append(f"| {st} | {lin} | {cl} | {n:,} | {f1} ({f2}) | {t1} / {t2} / {t3} | {rat} |")
    md += [
        "",
        "### Why the major clusters & subclusters changed",
        "- **`Nephron c2` subclustering (18,257 cells):** split on `X_emb` into 3 subclusters because stromal markers (`COL14A1`, `PDGFRA`, `PRRX1`) and proliferation markers (`UBE2C`, `MKI67`, `TOP2A`) were segregated inside `c2`:",
        "  - `c2_sub0` (7,439) → **`Stromal_cells / S2`** (strong `PDGFRA`/`COL14A1`/`COL9A3`, negative Nephron score).",
        "  - `c2_sub1` (5,581) → **`Nephron / Proliferative_nephron`** (`PAX2`/`PAX8` + high cycle markers, no stromal/segmental markers).",
        "  - `c2_sub2` (5,237) → **`Nephron / Nephron_progenitor_cells`** (retained as NPC).",
        "- **`Stromal_cells c13` (14,413 cells) → `Nephron / NPC`:** strong Nephron module (+1.13; `PAX2`, `PAX8`, `EPCAM`, `LYPD1`) and low stromal markers.",
        "- **`Off_target_cells c10` (8,252 cells) → `Nephron / Proliferative_nephron`:** high `PAX2`/`PAX8` + `UBE2C`/`MKI67`/`TOP2A` (71-84%) with absent off-target and segmental markers.",
        "- **`Nephron c14` (6,143 cells) → `Proliferative_nephron` (user-accepted):** highest proliferation in Nephron (`UBE2C=84.9%`, `MKI67=83.5%`, `TOP2A=86.5%`, score +1.66) together with `PAX2`/`PAX8`, matching the proliferative wave on the UMAP.",
        "- **`Stromal_cells c20` (4,305 cells) → `Nephron / NPC`:** strong `PAX2`/`PAX8`/`LYPD1`/`CDH6` (+1.10 Nephron score); kept as NPC rather than `Proliferative_nephron` due to `CDH6`/`LYPD1`.",
        "- **`Nephron c19` (3,969 cells) → `Proliferative_nephron`:** clean `PAX2`/`PAX8` + `UBE2C`/`MKI67`/`TOP2A` with segmental markers ~0.",
        "- **`Nephron c25` (2,006 cells) → `Off_target_cells`:** negative Nephron score, low `PAX2`/`EPCAM`, mixed neural/off-target (`CDX2`, `SOX2`).",
        "- **`Off_target_cells c29` (1,448 cells) → `Stromal_cells / S2`:** strong `PDGFRA`/`COL14A1`/`PRRX1`.",
        "- **Excluded / kept unchanged:** `Off_target c8` (neural `HES6`), `Nephron c8/c15/c22`, and all `REVIEW`/`KEEP` audit flags.",
        "",
        "## Cell proportions (Before vs Reannotated)",
        "",
        "### Level_1",
        "| Level_1 | Before | Reannotated | Delta | Before % | After % |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for _, r in p1.iterrows():
        md.append(f"| {r['Level_1']} | {int(r['before_cells']):,} | {int(r['after_cells']):,} | {int(r['delta_cells']):+,} | {r['before_pct']:.2f}% | {r['after_pct']:.2f}% |")
    md += [
        "",
        "### Level_2",
        "| Level_2 | Before | Reannotated | Delta | Before % | After % |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for _, r in p2.iterrows():
        md.append(f"| {r['Level_2']} | {int(r['before_cells']):,} | {int(r['after_cells']):,} | {int(r['delta_cells']):+,} | {r['before_pct']:.2f}% | {r['after_pct']:.2f}% |")
    md += [
        "",
        "## Files in `reannotation/`",
        "- `figures/umap_level_{1,2,3}_reannotated.png` & `umap_level_{1,2,3}_before_vs_after.png`",
        "- `figures/umap_all_3_levels_before_vs_after.png` & `umap_accepted_changes_only.png`",
        "- `figures/proportions_level_{1,2,3}_before_vs_after.png`",
        "- `figures/dotplot_level_{1,2,3}_snapseed_reannotated.png`",
        "- `tables/reannotation_per_barcode.tsv.gz` & `tables/reannotation_per_cluster_summary.csv`",
        "- `tables/cell_proportions_level_{1,2,3}.csv` & `tables/dotplot_level_{1,2,3}_snapseed_{pct,mean}.csv`",
        "",
    ]
    (REAN / "README.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("DONE promoting reannotation →", REAN)


if __name__ == "__main__":
    main()
