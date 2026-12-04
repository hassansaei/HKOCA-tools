#!/usr/bin/env python3
"""Publication figures for nephron fullscope DPT.

Writes:
  figures/nephron_fullscope_dpt_umap.png
  figures/nephron_fullscope_dpt_umap_streams.png
  figures/nephron_pseudotime_vs_age.png
  figures/driver_genes/nephron_pseudotime_gene_pt_heatmap_podocyte_branch_drivers.png
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import anndata as ad
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch
from scipy import sparse
from scipy.stats import pearsonr, rankdata, spearmanr
from sklearn.neighbors import NearestNeighbors
from statsmodels.nonparametric.smoothers_lowess import lowess

SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from lib import (  # noqa: E402
    ATLAS_H5AD,
    DRIVER_FIG,
    DRIVER_TAB,
    FIG_DIR,
    LEVEL1_KEY,
    LEVEL2_COLOR_MAP,
    SEED,
    TAB_DIR,
    UMAP_KEY,
    WORKSPACE,
    apply_fig_style,
    cells_table_path,
    ensure_dirs,
    fullscope_pt_path,
    pretty_l2,
    save_fig,
)

TITLE = "Nephron pseudotime  root : NPC d7"
N_BINS = 40
N_UP = 10
N_DOWN = 10
MAX_CELLS = 25_000

PODO_BRANCH = [
    "Nephron_progenitor_cells",
    "Proliferative_nephron",
    "PEC-like",
    "Podocytes",
]
HATCH = {
    "Nephron_progenitor_cells": "",
    "Proliferative_nephron": "..",
    "PEC-like": "xx",
    "Podocytes": "///",
}

PARENT_FULLSCOPE = (
    WORKSPACE
    / "pseudotime_hnoca_style"
    / "tables"
    / "nephron"
    / "nephron_fullscope_dpt_pseudotime.tsv.gz"
)


def style_umap(ax) -> None:
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_aspect("equal")
    for sp in ax.spines.values():
        sp.set_visible(False)


def resolve_pt_table() -> Path:
    local = fullscope_pt_path()
    if local.exists():
        return local
    if PARENT_FULLSCOPE.exists():
        print(f"Using parent DPT table {PARENT_FULLSCOPE}")
        return PARENT_FULLSCOPE
    raise SystemExit(
        f"Missing DPT table.\n  looked for {local}\n  and {PARENT_FULLSCOPE}\n"
        "Run scripts/run_pseudotime.py first (or reuse the parent nephron pipeline)."
    )


def ensure_cells_table() -> pd.DataFrame:
    path = cells_table_path()
    if path.exists():
        tab = pd.read_csv(path, sep="\t", index_col=0)
        if {"umap_1", "umap_2", "dpt_pseudotime"}.issubset(tab.columns):
            return tab

    pt_path = resolve_pt_table()
    pt = pd.read_csv(pt_path, sep="\t", index_col=0)
    pt.index = pt.index.astype(str)
    print(f"Building cells table from atlas + {pt_path} …")

    adata = ad.read_h5ad(ATLAS_H5AD, backed="r")
    neph = adata.obs[LEVEL1_KEY].astype(str).eq("Nephron").to_numpy()
    idx = np.flatnonzero(neph)
    names = pd.Index(adata.obs_names[idx].astype(str))
    umap = np.asarray(adata.obsm[UMAP_KEY][idx], dtype=np.float32)
    obs_cols = [
        c
        for c in ["sample_id", "diff_protocol", "Level_1", "Level_2", "Age_days", "Age"]
        if c in adata.obs.columns
    ]
    obs = adata.obs.iloc[idx][obs_cols].copy()
    obs.index = names
    adata.file.close()

    shared = names.intersection(pt.index)
    if len(shared) < 0.5 * len(pt):
        raise SystemExit(
            f"Poor barcode overlap: atlas nephron {len(names):,} vs DPT {len(pt):,} "
            f"({len(shared):,} shared)"
        )
    out = obs.loc[shared].copy()
    out["dpt_pseudotime"] = pt.loc[shared, "dpt_pseudotime"].to_numpy(dtype=float)
    for col in ("pseudotime_ranks", "is_root", "sample_id", "Level_2", "Age_days"):
        if col in pt.columns:
            out[col] = pt.loc[shared, col].to_numpy()
    name_to_i = {n: i for i, n in enumerate(names)}
    ii = np.array([name_to_i[n] for n in shared], dtype=int)
    out["umap_1"] = umap[ii, 0]
    out["umap_2"] = umap[ii, 1]
    ensure_dirs()
    out.to_csv(path, sep="\t")
    print(f"WROTE {path}  n={len(out):,}")
    return out


def plot_umap_pt(xy, pt) -> None:
    rng = np.random.default_rng(SEED)
    sub = np.sort(rng.choice(len(pt), size=min(120_000, len(pt)), replace=False))
    fig, ax = plt.subplots(figsize=(7.2, 6.4))
    sca = ax.scatter(
        xy[sub, 0],
        xy[sub, 1],
        c=pt[sub],
        s=1.2,
        cmap="viridis",
        linewidths=0,
        rasterized=True,
    )
    style_umap(ax)
    ax.set_title(TITLE, fontsize=16)
    cb = fig.colorbar(sca, ax=ax, fraction=0.046, pad=0.04)
    cb.set_label("pseudotime", fontsize=12)
    cb.ax.tick_params(labelsize=12)
    save_fig(fig, FIG_DIR / "nephron_fullscope_dpt_umap.png")


def pseudotime_velocity_umap(xy, pt, n_neighbors=30) -> np.ndarray:
    nn = NearestNeighbors(n_neighbors=min(n_neighbors + 1, len(xy)), algorithm="auto")
    nn.fit(xy)
    _, idx = nn.kneighbors(xy)
    vel = np.zeros_like(xy, dtype=np.float64)
    for i in range(len(xy)):
        nbrs = idx[i, 1:]
        dpt = pt[nbrs] - pt[i]
        w = np.maximum(dpt, 0.0)
        sw = w.sum()
        if sw <= 0:
            continue
        w = w / sw
        vel[i] = ((xy[nbrs] - xy[i]).T @ w).ravel()
    norms = np.maximum(np.linalg.norm(vel, axis=1, keepdims=True), 1e-8)
    return (vel / norms).astype(np.float32)


def plot_umap_streams(xy, pt) -> None:
    rng = np.random.default_rng(SEED)
    sub = np.sort(rng.choice(len(pt), size=min(80_000, len(pt)), replace=False))
    xy_s, pt_s = xy[sub], pt[sub]
    print("Computing pseudotime-directed velocity on UMAP …")
    vel = pseudotime_velocity_umap(xy_s, pt_s)

    x0, x1 = float(xy_s[:, 0].min()), float(xy_s[:, 0].max())
    y0, y1 = float(xy_s[:, 1].min()), float(xy_s[:, 1].max())
    pad_x, pad_y = 0.03 * (x1 - x0), 0.03 * (y1 - y0)
    nx = ny = 40
    gx = np.linspace(x0 - pad_x, x1 + pad_x, nx)
    gy = np.linspace(y0 - pad_y, y1 + pad_y, ny)
    GridX, GridY = np.meshgrid(gx, gy)
    grid = np.column_stack([GridX.ravel(), GridY.ravel()])

    knn = NearestNeighbors(n_neighbors=20).fit(xy_s)
    dist, idx = knn.kneighbors(grid)
    thr = np.percentile(dist[:, 0], 35)
    dens = dist[:, 0]
    w = 1.0 / np.maximum(dist, 1e-6)
    w /= w.sum(axis=1, keepdims=True)
    U = np.ma.array(np.sum(w * vel[idx, 0], axis=1).reshape(ny, nx), mask=dens.reshape(ny, nx) > thr)
    V = np.ma.array(np.sum(w * vel[idx, 1], axis=1).reshape(ny, nx), mask=dens.reshape(ny, nx) > thr)

    fig, ax = plt.subplots(figsize=(7.2, 6.4))
    sca = ax.scatter(
        xy_s[:, 0],
        xy_s[:, 1],
        c=pt_s,
        s=1.2,
        cmap="viridis",
        linewidths=0,
        rasterized=True,
        zorder=1,
    )
    ax.streamplot(
        GridX, GridY, U, V, color="black", density=1.4, linewidth=0.9, arrowsize=1.1, zorder=2
    )
    style_umap(ax)
    ax.set_xlim(x0 - pad_x, x1 + pad_x)
    ax.set_ylim(y0 - pad_y, y1 + pad_y)
    ax.set_title(TITLE, fontsize=16)
    cb = fig.colorbar(sca, ax=ax, fraction=0.046, pad=0.04)
    cb.set_label("pseudotime", fontsize=12)
    cb.ax.tick_params(labelsize=12)
    save_fig(fig, FIG_DIR / "nephron_fullscope_dpt_umap_streams.png")


def loess_line(x, y, frac=0.5):
    order = np.argsort(x)
    xs, ys = x[order], y[order]
    if len(xs) > 30_000:
        rng = np.random.default_rng(SEED)
        take = np.sort(rng.choice(len(xs), size=30_000, replace=False))
        xs, ys = xs[take], ys[take]
        order2 = np.argsort(xs)
        xs, ys = xs[order2], ys[order2]
    sm = lowess(ys, xs, frac=frac, it=1, return_sorted=True)
    return sm[:, 0], sm[:, 1]


def plot_pt_vs_age(tab: pd.DataFrame) -> None:
    if "sample_id" not in tab.columns:
        raise SystemExit("sample_id required for age vs pseudotime")
    age = tab["Age_days"].to_numpy(dtype=float)
    pt = tab["dpt_pseudotime"].to_numpy(dtype=float)
    ok = np.isfinite(age) & np.isfinite(pt)
    samp = (
        tab.loc[ok]
        .groupby("sample_id", observed=True)
        .agg(Age_days=("Age_days", "first"), pt=("dpt_pseudotime", "median"))
        .dropna()
    )
    rho_ss, p_ss = spearmanr(samp["Age_days"], samp["pt"])
    rho_p, p_p = pearsonr(samp["Age_days"], samp["pt"])

    fig, ax = plt.subplots(figsize=(6.8, 5.4))
    ax.scatter(
        samp["Age_days"],
        samp["pt"],
        s=55,
        c="#E45756",
        alpha=0.85,
        edgecolors="white",
        linewidths=0.4,
        zorder=1,
    )
    sx, sy = loess_line(
        samp["Age_days"].to_numpy(dtype=float),
        samp["pt"].to_numpy(dtype=float),
    )
    ax.plot(sx, sy, color="#B22222", lw=2.8, zorder=2, label="LOESS")
    ax.set_xlabel("Age (days)", fontsize=14)
    ax.set_ylabel("Sample median pseudotime", fontsize=14)
    ax.set_title(f"Pseudotime versus age (ρ = {rho_ss:.3f})", fontsize=16)
    ax.tick_params(labelsize=12)
    ax.legend(frameon=False, fontsize=12, loc="upper left")
    fig.tight_layout()
    save_fig(fig, FIG_DIR / "nephron_pseudotime_vs_age.png")

    stats = pd.DataFrame(
        [
            {
                "level": "sample",
                "spearman_rho": rho_ss,
                "spearman_p": p_ss,
                "pearson_r": rho_p,
                "pearson_p": p_p,
                "n": int(len(samp)),
            }
        ]
    )
    stats_path = TAB_DIR / "nephron_pseudotime_vs_age_stats.tsv"
    stats.to_csv(stats_path, sep="\t", index=False)
    print(f"WROTE {stats_path}")
    print(stats.to_string(index=False))


def dense_matrix(X, idx: np.ndarray) -> np.ndarray:
    sub = X[idx]
    if sparse.issparse(sub):
        return sub.toarray().astype(np.float32, copy=False)
    return np.asarray(sub, dtype=np.float32)


def spearman_vs_pt(mat: np.ndarray, pt: np.ndarray) -> np.ndarray:
    pt_r = rankdata(pt).astype(np.float64)
    order = np.argsort(mat, axis=0, kind="mergesort")
    ranks = np.empty_like(mat, dtype=np.float64)
    n = mat.shape[0]
    rows = np.arange(n, dtype=np.float64) + 1.0
    for j in range(mat.shape[1]):
        ranks[order[:, j], j] = rows
    pt_c = pt_r - pt_r.mean()
    gene_c = ranks - ranks.mean(axis=0, keepdims=True)
    num = gene_c.T @ pt_c
    den = np.sqrt((gene_c**2).sum(axis=0) * (pt_c**2).sum())
    den = np.maximum(den, 1e-12)
    return (num / den).astype(np.float64)


def bin_means(mat, genes, gix, dig, n_bins, min_cells=15) -> np.ndarray:
    z = np.full((len(genes), n_bins), np.nan, dtype=float)
    for ri, g in enumerate(genes):
        v = mat[:, gix[g]]
        for b in range(n_bins):
            m = dig == b
            if int(m.sum()) < min_cells:
                continue
            z[ri, b] = float(v[m].mean())
    mu = np.nanmean(z, axis=1, keepdims=True)
    sd = np.nanstd(z, axis=1, keepdims=True)
    sd[sd < 1e-8] = 1.0
    return (z - mu) / sd


def hex_rgb(h: str) -> list[float]:
    h = h.lstrip("#")
    return [int(h[i : i + 2], 16) / 255.0 for i in (0, 2, 4)]


def plot_podocyte_drivers(meta: pd.DataFrame) -> None:
    meta = meta.copy()
    meta.index = meta.index.astype(str)

    print(f"Loading expression from {ATLAS_H5AD} …", flush=True)
    adata = ad.read_h5ad(ATLAS_H5AD)
    neph = adata.obs[LEVEL1_KEY].astype(str).eq("Nephron")
    adata = adata[neph].copy()
    adata.obs_names = adata.obs_names.astype(str)

    shared = adata.obs_names.intersection(meta.index)
    if len(shared) < 0.5 * len(meta):
        raise SystemExit(f"Poor expression overlap: {len(shared):,}")
    adata = adata[shared].copy()
    adata.obs["dpt_pseudotime"] = meta.loc[shared, "dpt_pseudotime"].to_numpy(dtype=float)
    if "Level_2" not in adata.obs.columns:
        adata.obs["Level_2"] = meta.loc[shared, "Level_2"].astype(str).to_numpy()

    pt_all = adata.obs["dpt_pseudotime"].to_numpy(dtype=float)
    l2_all = adata.obs["Level_2"].astype(str).to_numpy()
    ok = np.isfinite(pt_all)
    rng = np.random.default_rng(SEED)
    idx_all = np.flatnonzero(ok)
    idx = (
        np.sort(rng.choice(idx_all, size=MAX_CELLS, replace=False))
        if len(idx_all) > MAX_CELLS
        else idx_all
    )

    genes_all = adata.var_names.astype(str).to_numpy()
    gix = {g: i for i, g in enumerate(genes_all)}
    mat = dense_matrix(adata.X, idx)
    pt, l2 = pt_all[idx], l2_all[idx]

    m = np.isin(l2, PODO_BRANCH)
    pt_b, l2_b, mat_b = pt[m], l2[m], mat[m]
    print(f"Podocyte-branch cells in subsample: {int(m.sum()):,}", flush=True)

    print("Spearman ρ vs DPT (podocyte branch) …", flush=True)
    rho = spearman_vs_pt(mat_b, pt_b)
    corr = pd.DataFrame({"gene": genes_all, "spearman_r": rho}).dropna()
    corr = corr.sort_values("spearman_r", ascending=False)
    corr.to_csv(
        DRIVER_TAB / "gene_vs_dpt_spearman_podocyte_branch_fullscope.csv", index=False
    )

    gene_list = list(
        dict.fromkeys(list(corr.head(N_UP)["gene"]) + list(corr.tail(N_DOWN).iloc[::-1]["gene"]))
    )
    rho_map = corr.set_index("gene")["spearman_r"].to_dict()

    dpt_min, dpt_max = 0.0, 1.0
    edges = np.linspace(dpt_min, dpt_max, N_BINS + 1)
    dig = np.clip(np.digitize(pt_b, edges[1:-1], right=True), 0, N_BINS - 1)

    frac = np.zeros((len(PODO_BRANCH), N_BINS), dtype=float)
    for b in range(N_BINS):
        mb = dig == b
        n = int(mb.sum())
        if n == 0:
            continue
        labs = l2_b[mb]
        for i, ct in enumerate(PODO_BRANCH):
            frac[i, b] = float((labs == ct).sum()) / n

    z = bin_means(mat_b, gene_list, gix, dig, N_BINS)
    peak = np.nanargmax(np.nan_to_num(z, nan=-np.inf), axis=1)
    order = np.argsort(peak)
    z_ord = z[order]
    g_ord = [gene_list[i] for i in order]
    direction = ["up" if float(rho_map[g]) >= 0 else "down" for g in g_ord]
    row_rgb = np.array(
        [hex_rgb("#C62828" if d == "up" else "#1565C0") for d in direction],
        dtype=float,
    )

    FS_TITLE, FS_LABEL, FS_TICK = 22, 20, 17
    FS_GENE, FS_LEG, FS_LEG_TITLE = 15, 17, 18

    out = DRIVER_FIG / "nephron_pseudotime_gene_pt_heatmap_podocyte_branch_drivers.png"
    fig = plt.figure(figsize=(17.0, max(7.6, 0.44 * len(g_ord) + 3.6)))
    gs = GridSpec(
        2,
        4,
        height_ratios=[1.15, max(5.4, 0.38 * len(g_ord))],
        width_ratios=[0.5, 4.4, 20, 1.25],
        hspace=0.12,
        wspace=0.20,
        left=0.05,
        right=0.68,
        top=0.90,
        bottom=0.10,
    )
    ax_side = fig.add_subplot(gs[1, 0])
    ax_genes = fig.add_subplot(gs[1, 1])
    ax_comp = fig.add_subplot(gs[0, 2])
    ax_heat = fig.add_subplot(gs[1, 2], sharex=ax_comp)
    ax_cbar = fig.add_subplot(gs[1, 3])

    bottom = np.zeros(N_BINS)
    for i, ct in enumerate(PODO_BRANCH):
        ax_comp.bar(
            edges[:-1],
            frac[i],
            bottom=bottom,
            width=np.diff(edges),
            align="edge",
            color=LEVEL2_COLOR_MAP.get(ct, "#999999"),
            edgecolor="white",
            linewidth=0.45,
            hatch=HATCH.get(ct, ""),
            label=pretty_l2(ct),
        )
        bottom = bottom + frac[i]
    ax_comp.set_xlim(dpt_min, dpt_max)
    ax_comp.set_ylim(0, 1)
    ax_comp.set_yticks([0, 0.5, 1.0])
    ax_comp.set_yticklabels(["0", "0.5", "1"], fontsize=FS_TICK)
    ax_comp.set_ylabel("Level_2\nfraction", fontsize=FS_LABEL)
    ax_comp.tick_params(labelbottom=False)
    ax_comp.set_title(
        "Nephron podocyte branch: data-driven DPT drivers (fullscope)",
        fontsize=FS_TITLE,
        pad=10,
    )
    ax_comp.spines[["top", "right"]].set_visible(False)

    shared_patches = [
        Patch(
            facecolor=LEVEL2_COLOR_MAP.get(ct, "#999999"),
            edgecolor="#333333",
            linewidth=0.6,
            hatch=HATCH.get(ct, ""),
            label=pretty_l2(ct),
        )
        for ct in PODO_BRANCH
    ]
    dir_patches = [
        Patch(facecolor="#C62828", edgecolor="#333333", label="increases with DPT"),
        Patch(facecolor="#1565C0", edgecolor="#333333", label="decreases with DPT"),
    ]
    fig.legend(
        handles=shared_patches,
        loc="upper left",
        bbox_to_anchor=(0.74, 0.90),
        frameon=True,
        fancybox=False,
        edgecolor="#DDDDDD",
        fontsize=FS_LEG,
        title="Level_2",
        title_fontsize=FS_LEG_TITLE,
        borderaxespad=0.0,
    )
    fig.legend(
        handles=dir_patches,
        loc="upper left",
        bbox_to_anchor=(0.74, 0.40),
        frameon=True,
        fancybox=False,
        edgecolor="#DDDDDD",
        fontsize=FS_LEG,
        title="Driver direction",
        title_fontsize=FS_LEG_TITLE,
        borderaxespad=0.0,
    )

    pod_i = PODO_BRANCH.index("Podocytes")
    pod_x = None
    for b in range(N_BINS):
        if frac[pod_i, b] >= 0.5 and float(frac[:, b].sum()) > 0:
            pod_x = float(edges[b])
            ax_comp.axvline(pod_x, color="#333333", lw=1.0, ls="--", alpha=0.75)
            break

    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad(color="#F0F0F0")
    norm = mcolors.TwoSlopeNorm(vmin=-2.2, vcenter=0.0, vmax=2.2)
    X, Y = np.meshgrid(edges, np.arange(len(g_ord) + 1))
    mesh = ax_heat.pcolormesh(
        X, Y, np.ma.masked_invalid(z_ord), cmap=cmap, norm=norm, shading="flat"
    )
    ax_heat.set_ylim(len(g_ord), 0)
    ax_heat.set_yticks([])
    ax_heat.set_xlabel("DPT pseudotime", fontsize=FS_LABEL)
    ax_heat.set_xlim(dpt_min, dpt_max)
    ax_heat.set_xticks(np.linspace(dpt_min, dpt_max, 9))
    ax_heat.tick_params(axis="x", labelsize=FS_TICK)
    if pod_x is not None:
        ax_heat.axvline(pod_x, color="#555555", lw=1.0, ls="--", alpha=0.7)

    ax_genes.set_ylim(len(g_ord), 0)
    ax_genes.set_xlim(0, 1)
    for i, g in enumerate(g_ord):
        r = float(rho_map[g])
        ax_genes.text(
            0.98,
            i + 0.5,
            f"{g}  ({r:+.2f})",
            ha="right",
            va="center",
            fontsize=FS_GENE,
            color="#222222",
            clip_on=False,
        )
    ax_genes.axis("off")

    ax_side.imshow(
        row_rgb.reshape(-1, 1, 3),
        aspect="auto",
        extent=[0, 1, len(g_ord), 0],
        interpolation="nearest",
    )
    ax_side.set_ylim(len(g_ord), 0)
    ax_side.set_xlim(0, 1)
    ax_side.set_xticks([])
    ax_side.set_yticks([])
    for sp in ax_side.spines.values():
        sp.set_visible(False)

    cb = fig.colorbar(mesh, cax=ax_cbar)
    cb.set_label("")
    ax_cbar.set_title("z-score", fontsize=FS_TICK, pad=8)
    cb.ax.tick_params(labelsize=FS_TICK)

    save_fig(fig, out)
    pd.DataFrame(
        {
            "gene": g_ord,
            "spearman_r": [float(rho_map[g]) for g in g_ord],
            "direction": direction,
            "peak_bin": peak[order],
            "peak_dpt_left": [edges[int(i)] for i in peak[order]],
        }
    ).to_csv(DRIVER_TAB / "podocyte_branch_drivers_gene_order_fullscope.csv", index=False)
    print(f"Done → {out}", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--only",
        choices=["all", "umap", "age", "drivers"],
        default="all",
        help="Subset of figures to regenerate",
    )
    args = ap.parse_args()
    ensure_dirs()
    apply_fig_style()

    tab = ensure_cells_table()
    xy = tab[["umap_1", "umap_2"]].to_numpy(dtype=np.float32)
    pt = tab["dpt_pseudotime"].to_numpy(dtype=np.float64)

    if args.only in {"all", "umap"}:
        plot_umap_pt(xy, pt)
        plot_umap_streams(xy, pt)
    if args.only in {"all", "age"}:
        plot_pt_vs_age(tab)
    if args.only in {"all", "drivers"}:
        plot_podocyte_drivers(tab)
    print("DONE plot_figures")


if __name__ == "__main__":
    main()
