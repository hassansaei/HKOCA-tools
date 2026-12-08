#!/usr/bin/env python3
"""Level-1 lineage identity audit (READ-ONLY w.r.t. atlas annotation).

For each Level_1 compartment:
  1) highlight UMAP on full atlas
  2) write a subset copy (marker-panel expression + X_emb + seed103 UMAP)
  3) score ALL lineage modules + proliferation
  4) Leiden clustering at resolution 1.5 on subset X_emb
  5) classify each cluster: confident / not_sure / wrong(+suggestion)
  6) rich tables + figures (feature plots, heatmaps, bars, violins)

Does NOT modify annotated/integrated atlas files or Level_* labels.
"""
from __future__ import annotations

import json
import logging
import warnings
from pathlib import Path

import anndata as ad
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
import yaml
from matplotlib.lines import Line2D
from scipy import sparse

warnings.filterwarnings("ignore", category=FutureWarning)

ROOT = Path("/data-master/pure-workspace/labss/hmami/atlas_shortcut_new_start")
AUDIT = ROOT / "level1_lineage_audit"
CFG_PATH = AUDIT / "config" / "markers.yaml"
ANNOTATED = ROOT / "annotated_leiden_res2.0_clean.h5ad"
INTEGRATED = ROOT / "scpoli_integrated_leiden_res2.0_clean.h5ad"
UMAP_SLIM = ROOT / "objects" / "scpoli_umap_seed103_md0.6_sp2.0_nn15.h5ad"

sys_path_colors = ROOT.parent / "atlas_shortcut" / "integration_scpoli" / "script"
import sys

sys.path.insert(0, str(sys_path_colors))
from atlas_colors import LEVEL_1_COLORS, palette_for_categories  # noqa: E402

SEED = 103
LEIDEN_RES = 1.5
N_NEIGHBORS = 15
DPI = 300
DOT = 1.2
SUBSAMPLE_FEATURE = 80_000  # feature-plot speed on large subsets

OBS_KEEP = [
    "sample_id",
    "study",
    "source",
    "diff_protocol",
    "sc_protocol",
    "Age",
    "Level_1",
    "Level_2",
    "Level_3",
    "Level_3_latest",
    "leiden_scpoli_res2.0",
]


def setup_logging() -> logging.Logger:
    log_dir = AUDIT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s - %(levelname)s - %(message)s",
        handlers=[
            logging.StreamHandler(sys.stdout),
            logging.FileHandler(log_dir / "level1_lineage_audit.log"),
        ],
    )
    return logging.getLogger("l1_audit")


def load_config() -> dict:
    with open(CFG_PATH, encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def all_marker_genes(cfg: dict) -> list[str]:
    genes: list[str] = []
    seen: set[str] = set()
    for panel in list(cfg["lineages"].values()) + [cfg["proliferation"]]:
        for g in panel["genes"]:
            if g not in seen:
                seen.add(g)
                genes.append(g)
    return genes


def resolve_genes(var_names: pd.Index, wanted: list[str]) -> dict[str, str]:
    upper = {g.upper(): g for g in var_names.astype(str)}
    out = {}
    for g in wanted:
        if g in var_names:
            out[g] = g
        elif g.upper() in upper:
            out[g] = upper[g.upper()]
        else:
            out[g] = None
    return out


def csr_to_dense_safe(X):
    if sparse.issparse(X):
        return np.asarray(X.toarray(), dtype=np.float32)
    return np.asarray(X, dtype=np.float32)


def pct_expressed(mat: np.ndarray, threshold: float = 0.0) -> np.ndarray:
    return 100.0 * (mat > threshold).mean(axis=0)


def mean_expr(mat: np.ndarray) -> np.ndarray:
    return mat.mean(axis=0)


def add_module_score(
    adata: ad.AnnData,
    genes: list[str],
    score_name: str,
    ref_mu: np.ndarray | None = None,
    ref_sd: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Marker-panel module score without genome-wide controls.

    Default: z-score each gene across cells in ``adata``, then mean.
    For lineage audits, compute once on the FULL atlas so foreign vs own
    modules are comparable inside every Level_1 subset.
    Also stores ``{score_name}__rawmean`` = mean of raw panel expression.
    Returns (mu, sd) used for z-scoring (for reuse).
    """
    use = [g for g in genes if g in adata.var_names]
    if not use:
        adata.obs[score_name] = np.float32(0.0)
        adata.obs[f"{score_name}__rawmean"] = np.float32(0.0)
        return np.zeros(0, dtype=np.float32), np.ones(0, dtype=np.float32)
    X = csr_to_dense_safe(adata[:, use].X)
    if ref_mu is None or ref_sd is None:
        mu = X.mean(axis=0)
        sd = X.std(axis=0)
    else:
        mu = np.asarray(ref_mu, dtype=np.float32)
        sd = np.asarray(ref_sd, dtype=np.float32)
    sd = sd.copy()
    sd[sd < 1e-8] = 1.0
    Z = (X - mu) / sd
    adata.obs[score_name] = Z.mean(axis=1).astype(np.float32)
    adata.obs[f"{score_name}__rawmean"] = X.mean(axis=1).astype(np.float32)
    return mu.astype(np.float32), sd.astype(np.float32)


def score_all_modules_on_atlas(adata: ad.AnnData, cfg: dict, log: logging.Logger) -> None:
    """Compute lineage + proliferation scores on the full atlas marker object."""
    log.info("Scoring lineage modules on FULL atlas (%s cells)...", adata.n_obs)
    for ln, panel in cfg["lineages"].items():
        add_module_score(adata, panel["genes"], f"score_{ln}")
    add_module_score(adata, cfg["proliferation"]["genes"], "score_Proliferation")
    lineage_names = list(cfg["lineages"].keys())
    score_mat = adata.obs[[f"score_{ln}" for ln in lineage_names]].to_numpy()
    best_idx = np.argmax(score_mat, axis=1)
    adata.obs["strongest_lineage_module"] = [lineage_names[i] for i in best_idx]
    adata.obs["strongest_lineage_score"] = score_mat[np.arange(score_mat.shape[0]), best_idx].astype(np.float32)


def savefig(fig, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=DPI, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def df_to_markdown(df: pd.DataFrame, index: bool = True) -> str:
    """Markdown table; falls back if tabulate is missing."""
    try:
        return df.to_markdown(index=index)
    except Exception:
        return "```\n" + df.to_string(index=index) + "\n```"


def plot_full_highlight(umap: np.ndarray, labels: np.ndarray, lineage: str, colors: dict, out: Path) -> None:
    fig, ax = plt.subplots(figsize=(9, 8))
    other = labels != lineage
    ax.scatter(umap[other, 0], umap[other, 1], s=0.3, c="#d9d9d9", linewidths=0, rasterized=True, alpha=0.5)
    m = labels == lineage
    ax.scatter(
        umap[m, 0],
        umap[m, 1],
        s=0.8,
        c=colors.get(lineage, "#e41a1c"),
        linewidths=0,
        rasterized=True,
        alpha=0.9,
        label=f"{lineage} (n={m.sum():,})",
    )
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title(f"Level 1 highlight · {lineage}", fontsize=16)
    ax.legend(markerscale=6, frameon=False, fontsize=11, loc="best")
    savefig(fig, out)


def plot_embedding_cats(adata, basis, key, palette, out, title, size=DOT):
    fig, ax = plt.subplots(figsize=(10, 8))
    sc.pl.embedding(
        adata,
        basis=basis,
        color=key,
        ax=ax,
        show=False,
        frameon=False,
        palette=palette,
        size=size,
        alpha=0.9,
        title=title,
        legend_loc="right margin",
    )
    savefig(fig, out)


def plot_score_umaps(adata, score_cols, out_dir: Path, basis="X_umap_scpoli"):
    for col in score_cols:
        fig, ax = plt.subplots(figsize=(8, 7))
        sc.pl.embedding(
            adata,
            basis=basis,
            color=col,
            ax=ax,
            show=False,
            frameon=False,
            size=DOT,
            cmap="viridis",
            title=col,
        )
        savefig(fig, out_dir / f"umap_score__{col}.png")


def plot_feature_genes(adata, genes, out_dir: Path, basis="X_umap_scpoli"):
    plot = adata
    if plot.n_obs > SUBSAMPLE_FEATURE:
        rng = np.random.default_rng(SEED)
        idx = rng.choice(plot.n_obs, SUBSAMPLE_FEATURE, replace=False)
        plot = plot[idx].copy()
    for g in genes:
        if g not in plot.var_names:
            continue
        fig, ax = plt.subplots(figsize=(8, 7))
        sc.pl.embedding(
            plot,
            basis=basis,
            color=g,
            ax=ax,
            show=False,
            frameon=False,
            size=DOT * 1.2,
            cmap="Greys",
            title=g,
        )
        savefig(fig, out_dir / f"feature__{g}.png")


def _groupby_order(values: pd.Series, prefer_numeric: bool = False) -> list[str]:
    labs = [str(x) for x in pd.unique(values.astype(str))]
    if prefer_numeric and all(str(x).isdigit() for x in labs):
        return sorted(labs, key=int)
    # Level_1 canonical order if possible
    canon = list(LEVEL_1_COLORS.keys())
    if set(labs) <= set(canon):
        return [c for c in canon if c in labs]
    return sorted(labs)


def compute_dotplot_stats(
    adata: ad.AnnData,
    groupby: str,
    genes: list[str],
    group_order: list[str] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, list[str]]:
    """Return (pct_expressed, mean_in_expressing_or_zero, group_order)."""
    use = [g for g in genes if g in adata.var_names]
    if not use or groupby not in adata.obs:
        return pd.DataFrame(), pd.DataFrame(), []
    labs = adata.obs[groupby].astype(str)
    order = group_order or _groupby_order(labs, prefer_numeric=("leiden" in groupby.lower()))
    X = csr_to_dense_safe(adata[:, use].X)
    pct_rows, mean_rows = [], []
    for lab in order:
        m = (labs == lab).to_numpy()
        if not np.any(m):
            continue
        sub = X[m]
        pct_rows.append({"group": lab, **{g: float(100.0 * (sub[:, j] > 0).mean()) for j, g in enumerate(use)}})
        # mean expression among all cells in group (standard scanpy-style)
        mean_rows.append({"group": lab, **{g: float(sub[:, j].mean()) for j, g in enumerate(use)}})
    pct = pd.DataFrame(pct_rows).set_index("group")
    mean = pd.DataFrame(mean_rows).set_index("group")
    return pct, mean, list(pct.index)


def plot_dotplot(
    adata: ad.AnnData,
    groupby: str,
    genes: list[str],
    out: Path,
    title: str,
    group_order: list[str] | None = None,
    gene_panel_spans: list[tuple[str, list[str]]] | None = None,
) -> None:
    """Publication-style dotplot: size=% expressed, color=mean expression."""
    pct, mean, order = compute_dotplot_stats(adata, groupby, genes, group_order)
    use = [g for g in genes if g in pct.columns]
    if pct.empty or not use:
        return
    # standardize mean color across genes for readability
    mean_z = mean[use].copy()
    for g in use:
        v = mean_z[g].to_numpy()
        lo, hi = np.nanpercentile(v, 5), np.nanpercentile(v, 95)
        if hi <= lo:
            hi = lo + 1e-6
        mean_z[g] = np.clip((v - lo) / (hi - lo), 0, 1)

    n_g, n_c = len(order), len(use)
    fig_w = max(7.5, 0.42 * n_c + 3.5)
    fig_h = max(4.5, 0.38 * n_g + 2.2)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    # scatter grid
    xs, ys, sizes, colors = [], [], [], []
    for yi, lab in enumerate(order):
        for xi, g in enumerate(use):
            xs.append(xi)
            ys.append(yi)
            sizes.append(max(8.0, float(pct.loc[lab, g]) * 2.2))  # 0-100% → point area
            colors.append(float(mean_z.loc[lab, g]))
    sc_map = ax.scatter(
        xs,
        ys,
        s=sizes,
        c=colors,
        cmap="Reds",
        vmin=0,
        vmax=1,
        edgecolors="k",
        linewidths=0.25,
        alpha=0.95,
    )
    ax.set_xticks(range(n_c))
    ax.set_xticklabels(use, rotation=60, ha="right", fontsize=9)
    ax.set_yticks(range(n_g))
    ax.set_yticklabels([str(x).replace("_", " ") for x in order], fontsize=9)
    ax.set_xlim(-0.6, n_c - 0.4)
    ax.set_ylim(-0.6, n_g - 0.4)
    ax.set_title(title, fontsize=12)
    ax.invert_yaxis()
    cbar = fig.colorbar(sc_map, ax=ax, fraction=0.03, pad=0.02)
    cbar.set_label("mean expr (row-scaled)", fontsize=8)
    # size legend
    for pct_v, lab in ((10, "10%"), (50, "50%"), (90, "90%")):
        ax.scatter([], [], s=max(8.0, pct_v * 2.2), c="0.7", edgecolors="k", linewidths=0.25, label=lab)
    ax.legend(title="% expr", frameon=False, fontsize=8, title_fontsize=8, loc="upper left", bbox_to_anchor=(1.18, 1.0))

    # optional panel separators / top labels
    if gene_panel_spans:
        # draw light vertical guides between panels
        xcursor = 0
        for pname, pgenes in gene_panel_spans:
            present = [g for g in pgenes if g in use]
            if not present:
                continue
            x0 = use.index(present[0]) - 0.5
            x1 = use.index(present[-1]) + 0.5
            ax.axvline(x1, color="0.85", lw=0.8, zorder=0)
            ax.text((x0 + x1) / 2, -0.95, pname.replace("_", "\n"), ha="center", va="top", fontsize=7, color="0.3")

    savefig(fig, out)
    # also dump numeric tables next to figure when under tables/ or figures/
    side = out.with_suffix("")
    pct[use].to_csv(Path(str(side) + "__pct.csv"))
    mean[use].to_csv(Path(str(side) + "__mean.csv"))


def ordered_marker_genes(cfg: dict) -> tuple[list[str], list[tuple[str, list[str]]]]:
    """Genes ordered by lineage panel then proliferation; return spans for labels."""
    spans: list[tuple[str, list[str]]] = []
    genes: list[str] = []
    for ln, panel in cfg["lineages"].items():
        short = {
            "Nephron": "Nephron",
            "Stromal_cells": "Stroma",
            "Off_target_cells": "Off-target",
            "undifferentiated_pluripotent_cells": "Undiff",
            "Ureteric_Epithelium": "Ureteric",
            "Endothelial_cells": "Endo",
        }.get(ln, ln)
        spans.append((short, list(panel["genes"])))
        genes.extend(panel["genes"])
    spans.append(("Prolif", list(cfg["proliferation"]["genes"])))
    genes.extend(cfg["proliferation"]["genes"])
    # unique preserve order
    seen, out = set(), []
    for g in genes:
        if g not in seen:
            seen.add(g)
            out.append(g)
    return out, spans


def plot_global_dotplots(adata: ad.AnnData, cfg: dict, log: logging.Logger) -> None:
    out_dir = AUDIT / "global" / "figures" / "dotplots"
    out_dir.mkdir(parents=True, exist_ok=True)
    genes, spans = ordered_marker_genes(cfg)
    log.info("Global dotplots...")
    plot_dotplot(
        adata,
        "Level_1",
        genes,
        out_dir / "dotplot_Level1__all_markers.png",
        "General · Level_1 × all lineage + prolif markers",
        gene_panel_spans=spans,
    )
    # one panel-focused general dotplot per lineage genes across Level_1
    for ln, panel in cfg["lineages"].items():
        plot_dotplot(
            adata,
            "Level_1",
            panel["genes"] + cfg["proliferation"]["genes"],
            out_dir / f"dotplot_Level1__focus_{ln}.png",
            f"General · Level_1 × {ln} markers (+prolif)",
        )
    plot_dotplot(
        adata,
        "Level_1",
        cfg["proliferation"]["genes"],
        out_dir / "dotplot_Level1__proliferation.png",
        "General · Level_1 × proliferation markers",
    )


def plot_lineage_dotplots(sub: ad.AnnData, own: str, cfg: dict, fig: Path) -> None:
    out_dir = fig / "dotplots"
    out_dir.mkdir(parents=True, exist_ok=True)
    genes, spans = ordered_marker_genes(cfg)
    own_genes = list(cfg["lineages"][own]["genes"])
    foreign_genes = [g for ln, p in cfg["lineages"].items() if ln != own for g in p["genes"]]
    prolif = list(cfg["proliferation"]["genes"])

    # 1) leiden × all markers (main specific)
    plot_dotplot(
        sub,
        "leiden_res1.5",
        genes,
        out_dir / "dotplot_leiden__all_markers.png",
        f"{own} · Leiden res1.5 × all markers",
        gene_panel_spans=spans,
    )
    # 2) leiden × own lineage + prolif
    plot_dotplot(
        sub,
        "leiden_res1.5",
        own_genes + prolif,
        out_dir / "dotplot_leiden__own_plus_prolif.png",
        f"{own} · Leiden × own markers + prolif",
    )
    # 3) leiden × foreign markers (contamination view)
    plot_dotplot(
        sub,
        "leiden_res1.5",
        foreign_genes + prolif,
        out_dir / "dotplot_leiden__foreign_plus_prolif.png",
        f"{own} · Leiden × foreign lineage markers + prolif",
    )
    # 4) cluster call × all markers
    if "cluster_call" in sub.obs:
        plot_dotplot(
            sub,
            "cluster_call",
            genes,
            out_dir / "dotplot_cluster_call__all_markers.png",
            f"{own} · cluster call × all markers",
            group_order=[c for c in ["confident", "not_sure", "wrong"] if c in set(sub.obs["cluster_call"].astype(str))],
            gene_panel_spans=spans,
        )
    # 5) Level_2 / Level_3 specific
    if "Level_2" in sub.obs and sub.obs["Level_2"].nunique() > 1:
        plot_dotplot(
            sub,
            "Level_2",
            genes,
            out_dir / "dotplot_Level2__all_markers.png",
            f"{own} · Level_2 × all markers",
            gene_panel_spans=spans,
        )
        plot_dotplot(
            sub,
            "Level_2",
            own_genes + prolif,
            out_dir / "dotplot_Level2__own_plus_prolif.png",
            f"{own} · Level_2 × own markers + prolif",
        )
    if "Level_3" in sub.obs and sub.obs["Level_3"].nunique() > 1:
        plot_dotplot(
            sub,
            "Level_3",
            own_genes + prolif,
            out_dir / "dotplot_Level3__own_plus_prolif.png",
            f"{own} · Level_3 × own markers + prolif",
        )
    # 6) strongest module vote groups
    if "strongest_lineage_module" in sub.obs:
        plot_dotplot(
            sub,
            "strongest_lineage_module",
            genes,
            out_dir / "dotplot_strongest_module__all_markers.png",
            f"{own} · strongest lineage module × markers",
            gene_panel_spans=spans,
        )


def classify_cluster(row: pd.Series, own: str, lineage_names: list[str], cfg_cls: dict) -> tuple[str, str, str]:
    scores = {ln: float(row[f"score_{ln}"]) for ln in lineage_names}
    own_s = scores[own]
    others = {k: v for k, v in scores.items() if k != own}
    best_other_name = max(others, key=others.get)
    best_other = others[best_other_name]
    best_all_name = max(scores, key=scores.get)
    best_all = scores[best_all_name]
    prolif = float(row["score_Proliferation"])

    tags = []
    if prolif >= cfg_cls["prolif_high"]:
        tags.append("prolif_high")

    margin_own = own_s - best_other
    if (
        best_all_name == own
        and own_s >= cfg_cls["abs_min_own"]
        and margin_own >= cfg_cls["margin_confident"]
    ):
        call = "confident"
        suggestion = own
    elif (
        best_all_name != own
        and best_all >= cfg_cls["abs_min_foreign"]
        and (best_all - own_s) >= cfg_cls["margin_wrong"]
    ):
        call = "wrong"
        suggestion = best_all_name
    else:
        call = "not_sure"
        suggestion = best_all_name if best_all_name != own else best_other_name

    return call, suggestion, "|".join(tags) if tags else ""


def cluster_gene_tables(adata, genes, cluster_key, gene_pct_support) -> tuple[pd.DataFrame, pd.DataFrame]:
    X = csr_to_dense_safe(adata[:, genes].X)
    labs = adata.obs[cluster_key].astype(str).to_numpy()
    clusters = sorted(pd.unique(labs), key=lambda x: int(x) if str(x).isdigit() else str(x))
    mean_rows, pct_rows = [], []
    for cl in clusters:
        m = labs == cl
        sub = X[m]
        mean_rows.append({"cluster": cl, "n_cells": int(m.sum()), **{g: float(sub[:, j].mean()) for j, g in enumerate(genes)}})
        pct_rows.append(
            {
                "cluster": cl,
                "n_cells": int(m.sum()),
                **{g: float(100.0 * (sub[:, j] > 0).mean()) for j, g in enumerate(genes)},
            }
        )
    mean_df = pd.DataFrame(mean_rows).set_index("cluster")
    pct_df = pd.DataFrame(pct_rows).set_index("cluster")
    # support flags
    for g in genes:
        pct_df[f"{g}__support"] = pct_df[g] >= gene_pct_support
    return mean_df, pct_df


def plot_heatmap(df: pd.DataFrame, genes, out: Path, title: str, cmap: str, fmt: str = ".2f"):
    mat = df[genes]
    fig, ax = plt.subplots(figsize=(max(8, 0.55 * len(genes) + 3), max(6, 0.35 * len(mat) + 2)))
    sns.heatmap(mat, ax=ax, cmap=cmap, annot=True, fmt=fmt, linewidths=0.3, linecolor="white")
    ax.set_title(title, fontsize=13)
    ax.set_xlabel("gene")
    ax.set_ylabel("leiden_res1.5")
    savefig(fig, out)


def plot_module_bars(cluster_scores: pd.DataFrame, lineage_names, own, out: Path):
    cols = [f"score_{ln}" for ln in lineage_names] + ["score_Proliferation"]
    plot_df = cluster_scores.reset_index().melt(id_vars=["cluster", "n_cells", "call", "suggestion"], value_vars=cols, var_name="module", value_name="score")
    plot_df["module"] = plot_df["module"].str.replace("^score_", "", regex=True)
    fig, ax = plt.subplots(figsize=(max(10, 0.55 * cluster_scores.shape[0] + 4), 6))
    sns.barplot(data=plot_df, x="cluster", y="score", hue="module", ax=ax)
    ax.axhline(0, color="k", lw=0.6)
    ax.set_title(f"Module scores by cluster · own={own}")
    ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False, fontsize=8)
    ax.set_xlabel("leiden_res1.5")
    savefig(fig, out)


def plot_call_stack(cluster_scores: pd.DataFrame, out: Path, own: str):
    # cell-weighted composition of calls
    tot = cluster_scores["n_cells"].sum()
    parts = (
        cluster_scores.groupby("call", observed=True)["n_cells"].sum().reindex(["confident", "not_sure", "wrong"]).fillna(0)
    )
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    colors = {"confident": "#2ca02c", "not_sure": "#ff7f0e", "wrong": "#d62728"}
    axes[0].bar(parts.index.astype(str), parts.values, color=[colors[i] for i in parts.index])
    axes[0].set_title(f"{own}: cells per call")
    axes[0].set_ylabel("n cells")
    for i, v in enumerate(parts.values):
        axes[0].text(i, v, f"{100*v/tot:.1f}%", ha="center", va="bottom", fontsize=9)

    # per-cluster call strip
    cs = cluster_scores.reset_index()
    y = cs["n_cells"].to_numpy()
    axes[1].bar(cs["cluster"].astype(str), y, color=[colors[c] for c in cs["call"]])
    axes[1].set_title("Cluster sizes colored by call")
    axes[1].set_xlabel("leiden_res1.5")
    axes[1].tick_params(axis="x", labelrotation=90, labelsize=7)
    handles = [Line2D([0], [0], marker="s", color="none", markerfacecolor=colors[k], markersize=8, label=k) for k in colors]
    axes[1].legend(handles=handles, frameon=False, fontsize=9)
    savefig(fig, out)


def plot_score_violins(adata, lineage_names, out: Path, own: str):
    cols = [f"score_{ln}" for ln in lineage_names]
    df = adata.obs[cols].copy()
    df = df.melt(var_name="module", value_name="score")
    df["module"] = df["module"].str.replace("^score_", "", regex=True)
    fig, ax = plt.subplots(figsize=(10, 5))
    sns.violinplot(data=df, x="module", y="score", ax=ax, cut=0, inner="quartile")
    ax.set_title(f"{own} subset · module score distributions")
    ax.tick_params(axis="x", labelrotation=30)
    savefig(fig, out)


def write_lineage_report(
    path: Path,
    own: str,
    n_cells: int,
    cluster_scores: pd.DataFrame,
    gene_mean: pd.DataFrame,
    gene_pct: pd.DataFrame,
    cfg: dict,
    present_genes: list[str],
):
    tot = int(cluster_scores["n_cells"].sum())
    by_call = cluster_scores.groupby("call", observed=True)["n_cells"].sum()
    lines = [
        f"# Level-1 audit · `{own}`",
        "",
        "READ-ONLY investigation. No atlas labels were modified.",
        "",
        "## Scope",
        f"- Cells in subset: **{n_cells:,}**",
        f"- Clustering: neighbors on `X_emb` (n_neighbors={N_NEIGHBORS}, seed={SEED}), Leiden resolution **{LEIDEN_RES}**",
        f"- UMAP basis: seed103 scPoli (`min_dist=0.6`, `spread=2.0`, `nn=15`)",
        f"- Marker genes present in object: {', '.join(present_genes)}",
        "- Module scores: mean of per-gene z-scores computed on the **full atlas**, then inherited by the subset (not re-fit inside the subset).",
        "- Dotplots: `figures/dotplots/` (Leiden×all markers, own+prolif, foreign+prolif, Level_2/3, cluster_call, strongest module).",
        "",
        "## Call summary (cell-weighted)",
    ]
    for call in ["confident", "not_sure", "wrong"]:
        n = int(by_call.get(call, 0))
        lines.append(f"- **{call}**: {n:,} cells ({100*n/tot:.2f}%)")
    lines += ["", "## Thresholds", "```", json.dumps(cfg["classification"], indent=2), "```", ""]

    lines += ["## Cluster table", ""]
    lines.append(df_to_markdown(cluster_scores.copy()))
    lines += ["", "## Notes for interpretation", ""]
    lines.append(
        "- Gene panels include regional markers (e.g. NPHS2/CUBN/SLC12A1 within Nephron; ACTA2/COL9A3 within Stroma). "
        "Presence of any lineage gene supports identity; absence of a regional gene is not evidence against the lineage."
    )
    lines.append(
        "- Endothelium uses **KDR** + **PECAM1** (CD31). **EPCAM** is epithelial and lives in the Nephron panel : not an endothelial marker."
    )
    lines.append(
        "- High proliferation (`UBE2C`/`MKI67`/`TOP2A`) can dilute lineage scores; clusters tagged `prolif_high` need joint reading of lineage + prolif modules."
    )
    lines.append("- `wrong` suggestion = strongest non-own (or winning) lineage module under thresholds: a hypothesis for discussion, not an auto-reannotation.")
    lines += ["", "## Wrong / not_sure clusters (detail)", ""]
    focus = cluster_scores[cluster_scores["call"].isin(["wrong", "not_sure"])].sort_values("n_cells", ascending=False)
    if focus.empty:
        lines.append("_None._")
    else:
        for cl, row in focus.iterrows():
            lines.append(f"### Cluster {cl} · {row['call']} · n={int(row['n_cells']):,} · suggestion=`{row['suggestion']}`")
            lines.append(f"- tags: `{row['tags'] or 'none'}`")
            score_bits = [f"{ln}={row[f'score_{ln}']:.3f}" for ln in cfg["lineages"]]
            lines.append(f"- scores: {', '.join(score_bits)}; Prolif={row['score_Proliferation']:.3f}")
            # top supporting genes by pct
            pcts = gene_pct.loc[str(cl), present_genes].sort_values(ascending=False).head(8)
            lines.append("- top gene detection %: " + ", ".join([f"{g}={pcts[g]:.1f}%" for g in pcts.index]))
            lines.append("")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def process_lineage(
    own: str,
    adata_full_markers: ad.AnnData,
    umap_full: np.ndarray,
    labels_full: np.ndarray,
    cfg: dict,
    log: logging.Logger,
) -> dict:
    log.info("==== %s ====", own)
    out_root = AUDIT / own
    fig = out_root / "figures"
    tab = out_root / "tables"
    obj = out_root / "objects"
    for d in (fig, tab, obj, fig / "feature_plots", fig / "score_umaps"):
        d.mkdir(parents=True, exist_ok=True)

    # 1) full-atlas highlight
    plot_full_highlight(
        umap_full,
        labels_full,
        own,
        LEVEL_1_COLORS,
        AUDIT / "global" / "figures" / f"umap_highlight__{own}.png",
    )
    plot_full_highlight(umap_full, labels_full, own, LEVEL_1_COLORS, fig / f"umap_highlight__{own}.png")

    # 2) subset copy
    mask = labels_full == own
    sub = adata_full_markers[mask].copy()
    sub.obs["Level_1_subset"] = own
    log.info("%s subset n=%s genes=%s", own, sub.n_obs, sub.n_vars)

    lineage_names = list(cfg["lineages"].keys())
    # Module scores were computed on the FULL atlas and inherited by subsetting.
    # Do not re-z-score within the subset (that would break foreign vs own comparison).

    # 3) cluster at res 1.5 on X_emb
    sc.pp.neighbors(sub, use_rep="X_emb", n_neighbors=N_NEIGHBORS, random_state=SEED, key_added="neighbors_emb")
    sc.tl.leiden(
        sub,
        resolution=LEIDEN_RES,
        random_state=SEED,
        key_added="leiden_res1.5",
        neighbors_key="neighbors_emb",
    )

    # 4) cluster-level score table + classification
    gcols = [f"score_{ln}" for ln in lineage_names] + ["score_Proliferation"]
    rows = []
    for cl, g in sub.obs.groupby("leiden_res1.5", observed=True):
        row = {"cluster": str(cl), "n_cells": int(g.shape[0])}
        for c in gcols:
            row[c] = float(g[c].mean())
        # strongest-module composition inside cluster
        comp = g["strongest_lineage_module"].value_counts(normalize=True)
        row["frac_cells_strongest_own"] = float(comp.get(own, 0.0))
        row["frac_cells_strongest_top_foreign"] = float(comp.drop(labels=[own], errors="ignore").max() if comp.drop(labels=[own], errors="ignore").shape[0] else 0.0)
        row["top_foreign_by_cellvote"] = (
            comp.drop(labels=[own], errors="ignore").idxmax() if comp.drop(labels=[own], errors="ignore").shape[0] else ""
        )
        call, suggestion, tags = classify_cluster(pd.Series(row), own, lineage_names, cfg["classification"])
        row["call"] = call
        row["suggestion"] = suggestion
        row["tags"] = tags
        rows.append(row)
    cluster_scores = pd.DataFrame(rows).set_index("cluster")
    cluster_scores = cluster_scores.iloc[np.argsort(cluster_scores.index.astype(int))]
    cluster_scores.to_csv(tab / "cluster_module_scores_and_calls.csv")
    (tab / "cluster_module_scores_and_calls.md").write_text(
        df_to_markdown(cluster_scores) + "\n", encoding="utf-8"
    )

    # map calls onto cells
    call_map = cluster_scores["call"].to_dict()
    sug_map = cluster_scores["suggestion"].to_dict()
    tag_map = cluster_scores["tags"].to_dict()
    sub.obs["cluster_call"] = sub.obs["leiden_res1.5"].astype(str).map(call_map)
    sub.obs["cluster_suggestion"] = sub.obs["leiden_res1.5"].astype(str).map(sug_map)
    sub.obs["cluster_tags"] = sub.obs["leiden_res1.5"].astype(str).map(tag_map)

    # gene-level tables
    present = [g for g in all_marker_genes(cfg) if g in sub.var_names]
    gene_mean, gene_pct = cluster_gene_tables(sub, present, "leiden_res1.5", cfg["classification"]["gene_pct_support"])
    gene_mean.to_csv(tab / "cluster_gene_mean_expression.csv")
    gene_pct.to_csv(tab / "cluster_gene_pct_expressed.csv")

    # overall lineage gene summary for this subset
    X = csr_to_dense_safe(sub[:, present].X)
    overall = pd.DataFrame(
        {
            "gene": present,
            "mean": mean_expr(X),
            "pct_expressed": pct_expressed(X),
            "panel": [
                next((ln for ln, p in {**cfg["lineages"], "Proliferation": cfg["proliferation"]}.items() if g in p["genes"]), "")
                for g in present
            ],
        }
    )
    overall.to_csv(tab / "subset_gene_overall_summary.csv", index=False)

    # Level_2/3 composition within subset
    for col in ["Level_2", "Level_3", "diff_protocol", "study"]:
        if col in sub.obs:
            vc = sub.obs[col].astype(str).value_counts()
            vc.to_csv(tab / f"composition__{col}.csv", header=["n_cells"])
            ct = pd.crosstab(sub.obs["leiden_res1.5"].astype(str), sub.obs[col].astype(str))
            ct.to_csv(tab / f"crosstab__leiden_res1.5__vs__{col}.csv")

    # strongest module confusion vs own
    conf = pd.crosstab(sub.obs["leiden_res1.5"].astype(str), sub.obs["strongest_lineage_module"].astype(str))
    conf.to_csv(tab / "crosstab__leiden__vs__strongest_lineage_module.csv")

    # ---- figures ----
    # leiden
    cats = sorted(sub.obs["leiden_res1.5"].astype(str).unique(), key=lambda x: int(x))
    pal = palette_for_categories(cats, {})
    plot_embedding_cats(sub, "X_umap_scpoli", "leiden_res1.5", pal, fig / "umap_leiden_res1.5.png", f"{own} · Leiden res={LEIDEN_RES}")

    call_pal = {"confident": "#2ca02c", "not_sure": "#ff7f0e", "wrong": "#d62728"}
    plot_embedding_cats(sub, "X_umap_scpoli", "cluster_call", call_pal, fig / "umap_cluster_call.png", f"{own} · cluster call")

    sug_cats = sorted(sub.obs["cluster_suggestion"].astype(str).unique())
    sug_pal = palette_for_categories(sug_cats, LEVEL_1_COLORS)
    plot_embedding_cats(sub, "X_umap_scpoli", "cluster_suggestion", sug_pal, fig / "umap_cluster_suggestion.png", f"{own} · suggested lineage")

    if "Level_2" in sub.obs:
        l2_cats = sorted(sub.obs["Level_2"].astype(str).unique())
        # reuse atlas L1 colors + fallback
        plot_embedding_cats(
            sub,
            "X_umap_scpoli",
            "Level_2",
            palette_for_categories(l2_cats, {}),
            fig / "umap_Level_2.png",
            f"{own} · Level_2",
        )

    plot_score_umaps(sub, gcols, fig / "score_umaps")
    plot_feature_genes(sub, present, fig / "feature_plots")
    plot_lineage_dotplots(sub, own, cfg, fig)
    plot_heatmap(gene_mean, present, fig / "heatmap_cluster_gene_mean.png", f"{own}: mean expression", "viridis", ".2f")
    plot_heatmap(gene_pct[present], present, fig / "heatmap_cluster_gene_pct.png", f"{own}: % expressed", "magma", ".0f")
    plot_module_bars(cluster_scores, lineage_names, own, fig / "bars_module_scores_by_cluster.png")
    plot_call_stack(cluster_scores, fig / "bars_calls_summary.png", own)
    plot_score_violins(sub, lineage_names, fig / "violin_module_scores.png", own)

    # foreign vs own scatter of clusters
    fig2, ax = plt.subplots(figsize=(7, 6))
    own_col = f"score_{own}"
    best_other = []
    for _, r in cluster_scores.iterrows():
        others = {ln: r[f"score_{ln}"] for ln in lineage_names if ln != own}
        best_other.append(max(others.values()) if others else 0.0)
    cluster_scores = cluster_scores.copy()
    cluster_scores["best_other_score"] = best_other
    colors = cluster_scores["call"].map(call_pal)
    ax.scatter(cluster_scores[own_col], cluster_scores["best_other_score"], s=cluster_scores["n_cells"] / 50.0, c=colors, alpha=0.85, edgecolors="k", linewidths=0.3)
    lim = max(cluster_scores[own_col].max(), cluster_scores["best_other_score"].max()) * 1.05 + 1e-3
    ax.plot([0, lim], [0, lim], "k--", lw=0.8, alpha=0.6)
    for cl, r in cluster_scores.iterrows():
        ax.text(r[own_col], r["best_other_score"], str(cl), fontsize=7, ha="center", va="bottom")
    ax.set_xlabel(f"own module ({own})")
    ax.set_ylabel("best other lineage module")
    ax.set_title(f"{own}: cluster identity scatter (size ∝ n cells)")
    savefig(fig2, fig / "scatter_own_vs_best_other_by_cluster.png")

    # mixed-lineage heatmap: only clusters that are wrong/not_sure OR have high foreign cell-vote
    mixed = cluster_scores[
        (cluster_scores["call"].isin(["wrong", "not_sure"]))
        | (cluster_scores["frac_cells_strongest_top_foreign"] >= 0.25)
    ]
    if not mixed.empty:
        plot_heatmap(
            gene_mean.loc[mixed.index.astype(str)],
            present,
            fig / "heatmap_mixed_or_flagged_clusters_gene_mean.png",
            f"{own}: flagged/mixed clusters · gene mean",
            "viridis",
            ".2f",
        )
        # module-only heatmap for flagged
        mod_mat = mixed[[f"score_{ln}" for ln in lineage_names] + ["score_Proliferation"]].copy()
        mod_mat.columns = [c.replace("score_", "") for c in mod_mat.columns]
        fig3, ax = plt.subplots(figsize=(8, max(4, 0.35 * len(mod_mat) + 2)))
        sns.heatmap(mod_mat, ax=ax, cmap="coolwarm", center=0, annot=True, fmt=".2f")
        ax.set_title(f"{own}: flagged clusters · module scores")
        savefig(fig3, fig / "heatmap_mixed_or_flagged_clusters_modules.png")

    # overall gene bar
    fig4, ax = plt.subplots(figsize=(max(8, 0.4 * len(overall)), 4.5))
    sns.barplot(data=overall, x="gene", y="pct_expressed", hue="panel", dodge=False, ax=ax)
    ax.set_title(f"{own}: marker detection rate in subset")
    ax.tick_params(axis="x", labelrotation=60)
    ax.set_ylabel("% cells expressed")
    ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False, fontsize=8)
    savefig(fig4, fig / "bars_subset_gene_detection.png")

    # write subset object (copy for further work; does not touch atlas)
    out_h5 = obj / f"{own}_subset_markerpanel_emb_umap_leiden1.5.h5ad"
    if out_h5.exists():
        out_h5.unlink()
    # drop large neighbor graphs to keep object lighter but keep connectivities for reuse? keep them.
    sub.uns["level1_audit"] = {
        "own_lineage": own,
        "leiden_resolution": LEIDEN_RES,
        "neighbors": N_NEIGHBORS,
        "seed": SEED,
        "umap": "seed103_md0.6_sp2.0_nn15",
        "source_annotated": str(ANNOTATED),
        "source_integrated": str(INTEGRATED),
        "note": "Subset copy for audit only. Atlas Level_* labels unchanged.",
    }
    sub.write_h5ad(out_h5, compression="gzip")
    log.info("wrote %s", out_h5)

    # barcodes
    pd.Series(sub.obs_names.astype(str), name="barcode").to_csv(tab / "barcodes.csv", index=False)

    write_lineage_report(
        out_root / "REPORT.md",
        own,
        int(sub.n_obs),
        cluster_scores,
        gene_mean,
        gene_pct,
        cfg,
        present,
    )

    summary = {
        "lineage": own,
        "n_cells": int(sub.n_obs),
        "n_clusters": int(cluster_scores.shape[0]),
        "n_confident_cells": int(cluster_scores.loc[cluster_scores["call"] == "confident", "n_cells"].sum()),
        "n_not_sure_cells": int(cluster_scores.loc[cluster_scores["call"] == "not_sure", "n_cells"].sum()),
        "n_wrong_cells": int(cluster_scores.loc[cluster_scores["call"] == "wrong", "n_cells"].sum()),
        "pct_confident": float(100 * cluster_scores.loc[cluster_scores["call"] == "confident", "n_cells"].sum() / sub.n_obs),
        "pct_not_sure": float(100 * cluster_scores.loc[cluster_scores["call"] == "not_sure", "n_cells"].sum() / sub.n_obs),
        "pct_wrong": float(100 * cluster_scores.loc[cluster_scores["call"] == "wrong", "n_cells"].sum() / sub.n_obs),
        "object": str(out_h5),
        "report": str(out_root / "REPORT.md"),
    }
    # free
    del sub
    import gc

    gc.collect()
    return summary


def write_global_report(summaries: list[dict], cfg: dict) -> None:
    df = pd.DataFrame(summaries)
    df.to_csv(AUDIT / "global" / "tables" / "lineage_call_summary.csv", index=False)
    df_md = df_to_markdown(df, index=False)
    lines = [
        "# Level-1 lineage identity audit : global report",
        "",
        "Investigation only. **No annotation changes** were written to the atlas.",
        "",
        "## Embedding / clustering",
        f"- UMAP: scPoli seed103 (`spread=2.0`, `min_dist=0.6`, `n_neighbors=15`)",
        f"- Subset neighbors: `X_emb`, n_neighbors={N_NEIGHBORS}, seed={SEED}",
        f"- Leiden resolution: **{LEIDEN_RES}**",
        "",
        "## Marker panels",
    ]
    for ln, panel in cfg["lineages"].items():
        lines.append(f"- **{ln}**: {', '.join(panel['genes'])}")
    lines.append(f"- **Proliferation**: {', '.join(cfg['proliferation']['genes'])}")
    lines += ["", "## Cell-weighted calls by lineage", "", df_md, ""]
    lines += [
        "## How to read calls",
        "- **confident**: own lineage module wins with margin + absolute floor",
        "- **wrong**: another lineage module wins with margin → `suggestion` is that lineage",
        "- **not_sure**: weak/ambiguous margins, ties, or low absolute scores",
        "- `prolif_high` tag: proliferation module ≥ threshold; interpret lineage scores cautiously",
        "",
        "## Important caveats",
        "1. Regional markers (podocyte/PT/LOH; stroma subtypes) support lineage when present; they are not required everywhere.",
        "2. Endothelium = `KDR` + `PECAM1`. `EPCAM` is epithelial (Nephron panel), not endothelial.",
        "3. Organoid mixtures are expected; goal is to quantify and localize them for discussion, not auto-fix.",
        "",
        "## Dotplots",
        "- General (full atlas): `global/figures/dotplots/dotplot_Level1__all_markers.png` + per-lineage gene focus panels",
        "- Specific (each Level_1 folder): `figures/dotplots/` : Leiden, Level_2/3, call, foreign-marker contamination views",
        "",
        "## Per-lineage folders",
    ]
    for s in summaries:
        lines.append(f"- `{s['lineage']}/` → object, figures/, tables/, REPORT.md")
    (AUDIT / "global" / "REPORT.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    # global summary bar
    fig, ax = plt.subplots(figsize=(11, 5))
    x = np.arange(len(df))
    w = 0.25
    ax.bar(x - w, df["pct_confident"], w, label="confident", color="#2ca02c")
    ax.bar(x, df["pct_not_sure"], w, label="not_sure", color="#ff7f0e")
    ax.bar(x + w, df["pct_wrong"], w, label="wrong", color="#d62728")
    ax.set_xticks(x)
    ax.set_xticklabels(df["lineage"], rotation=25, ha="right")
    ax.set_ylabel("% cells")
    ax.set_title("Level-1 audit · call percentages by lineage")
    ax.legend(frameon=False)
    savefig(fig, AUDIT / "global" / "figures" / "bars_calls_by_lineage.png")


def main() -> None:
    log = setup_logging()
    cfg = load_config()
    mpl.rcParams.update({"figure.dpi": DPI, "savefig.dpi": DPI})
    sc.settings.verbosity = 2

    wanted = all_marker_genes(cfg)
    log.info("Loading annotated (backed) for gene panel extract...")
    ann = sc.read_h5ad(ANNOTATED, backed="r")
    gmap = resolve_genes(ann.var_names, wanted)
    missing = [g for g, r in gmap.items() if r is None]
    if missing:
        raise SystemExit(f"Missing genes in annotated object: {missing}")
    gene_cols = [gmap[g] for g in wanted]

    log.info("Loading integrated X_emb + seed103 UMAP...")
    integ = sc.read_h5ad(INTEGRATED, backed="r")
    umap_ad = sc.read_h5ad(UMAP_SLIM, backed="r")
    assert np.array_equal(ann.obs_names.values, integ.obs_names.values)
    assert np.array_equal(ann.obs_names.values, umap_ad.obs_names.values)

    # Build in-memory marker AnnData for all cells (manageable: ~847k x ~24)
    log.info("Materializing marker-panel matrix for all cells...")
    # reading all rows for selected genes efficiently: use backed to_memory on var subset
    # Annndata backed var subset still loads; do it in chunks by gene via X[:, idx]
    var_index = pd.Index(ann.var_names.astype(str))
    idxs = [int(var_index.get_loc(g)) for g in gene_cols]
    # Load full sparse then slice columns: annotated is CSR; column slice is costly.
    # Better: load to memory once if RAM allows (compute node).
    ann_mem = sc.read_h5ad(ANNOTATED)  # full load on compute node
    # Keep only needed obs + genes
    obs_cols = [c for c in OBS_KEEP if c in ann_mem.obs.columns]
    markers = ann_mem[:, gene_cols].copy()
    markers.obs = ann_mem.obs[obs_cols].copy()
    markers.obsm["X_emb"] = np.asarray(integ.obsm["X_emb"], dtype=np.float32)
    markers.obsm["X_umap_scpoli"] = np.asarray(umap_ad.obsm["X_umap_scpoli"], dtype=np.float32)
    if "X_umap_pca" in umap_ad.obsm:
        markers.obsm["X_umap_pca"] = np.asarray(umap_ad.obsm["X_umap_pca"], dtype=np.float32)
    # rename vars to canonical marker symbols
    markers.var_names = pd.Index(wanted)
    labels_full = markers.obs["Level_1"].astype(str).to_numpy()
    umap_full = np.asarray(markers.obsm["X_umap_scpoli"], dtype=np.float32)

    integ.file.close()
    umap_ad.file.close()
    del ann_mem
    import gc

    gc.collect()
    log.info("Marker object ready: %s", markers.shape)
    score_all_modules_on_atlas(markers, cfg, log)

    # global all-lineage UMAP (reference)
    fig, ax = plt.subplots(figsize=(10, 8))
    pal = palette_for_categories(sorted(pd.unique(labels_full)), LEVEL_1_COLORS)
    sc.pl.embedding(
        markers,
        basis="X_umap_scpoli",
        color="Level_1",
        ax=ax,
        show=False,
        frameon=False,
        palette=pal,
        size=0.6,
        title="Level 1 · full atlas (seed103 UMAP)",
    )
    savefig(fig, AUDIT / "global" / "figures" / "umap_Level_1_full.png")
    plot_global_dotplots(markers, cfg, log)

    summaries = []
    for own in cfg["lineages"].keys():
        summaries.append(process_lineage(own, markers, umap_full, labels_full, cfg, log))

    write_global_report(summaries, cfg)
    log.info("DONE")
    print(pd.DataFrame(summaries).to_string(index=False))


if __name__ == "__main__":
    main()
