#!/usr/bin/env python3
"""Leiden clustering on scPoli embedding + top gene markers / cluster.

Does NOT re-annotate. Adds obs['leiden_scpoli_res{resolution}'] (keeps any
existing resolution columns). Also writes tables/ + UMAP figure.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

ROOT = Path("/data-master/pure-workspace/labss/hmami/atlas_shortcut/integration_scpoli")
DEFAULT_H5AD = ROOT / "objects" / "scpoli_integrated_snapseed_v5_leiden_res1.0.h5ad"
N_TOP = 15
RESOLUTION = 1.0


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5ad", type=Path, default=DEFAULT_H5AD)
    parser.add_argument("--resolution", type=float, default=RESOLUTION)
    parser.add_argument("--n-top", type=int, default=N_TOP)
    parser.add_argument("--n-neighbors", type=int, default=15)
    parser.add_argument(
        "--recompute-neighbors",
        action="store_true",
        help="Recompute neighbors even if neighbors_scpoli_cluster already exists.",
    )
    args = parser.parse_args()

    cluster_key = f"leiden_scpoli_res{args.resolution}"
    uns_key = f"rank_genes_groups_{cluster_key}"

    fig_dir = ROOT / "figures"
    tab_dir = ROOT / "tables"
    fig_dir.mkdir(parents=True, exist_ok=True)
    tab_dir.mkdir(parents=True, exist_ok=True)

    print(f"Loading {args.h5ad}")
    adata = ad.read_h5ad(args.h5ad)
    if "X_emb" not in adata.obsm:
        raise SystemExit("Missing obsm['X_emb']")

    need_nn = args.recompute_neighbors or ("neighbors_scpoli_cluster" not in adata.uns)
    if need_nn:
        print("Neighbors on X_emb...")
        sc.pp.neighbors(
            adata,
            use_rep="X_emb",
            n_neighbors=args.n_neighbors,
            key_added="neighbors_scpoli_cluster",
            random_state=42,
        )
    else:
        print("Reusing existing neighbors_scpoli_cluster")

    print(f"Leiden resolution={args.resolution} → obs['{cluster_key}']...")
    sc.tl.leiden(
        adata,
        resolution=args.resolution,
        key_added=cluster_key,
        neighbors_key="neighbors_scpoli_cluster",
        flavor="igraph",
        n_iterations=2,
        random_state=42,
    )
    n_cl = adata.obs[cluster_key].nunique()
    print(f"  → {n_cl} clusters")
    vc = adata.obs[cluster_key].value_counts().sort_index()
    vc.to_csv(tab_dir / f"{cluster_key}_cells_per_cluster.csv", header=["n_cells"])

    # Expression for DE: log1p-normalize a copy of X (counts-like HVGs)
    print("Preparing log1p expression for rank_genes_groups...")
    ad_de = adata.copy()
    if sp.issparse(ad_de.X):
        xmax = float(ad_de.X.data.max()) if ad_de.X.nnz else 0.0
    else:
        xmax = float(np.max(ad_de.X))
    if xmax > 20:
        sc.pp.normalize_total(ad_de, target_sum=1e4)
        sc.pp.log1p(ad_de)

    print(f"rank_genes_groups (t-test, n_genes={args.n_top})...")
    sc.tl.rank_genes_groups(
        ad_de,
        groupby=cluster_key,
        method="t-test_overestim_var",
        n_genes=args.n_top,
        use_raw=False,
    )
    adata.obs[cluster_key] = ad_de.obs[cluster_key]
    adata.uns[uns_key] = ad_de.uns["rank_genes_groups"]

    rows = []
    rg = ad_de.uns["rank_genes_groups"]
    names = rg["names"]
    scores = rg["scores"]
    pvals = rg["pvals_adj"]
    logfc = rg.get("logfoldchanges")
    groups = (
        list(names.dtype.names)
        if hasattr(names, "dtype")
        else list(ad_de.obs[cluster_key].cat.categories)
    )
    for g in groups:
        for i in range(args.n_top):
            rows.append(
                {
                    "cluster": g,
                    "rank": i + 1,
                    "gene": names[g][i],
                    "score": float(scores[g][i]),
                    "pval_adj": float(pvals[g][i]),
                    "logfoldchange": float(logfc[g][i]) if logfc is not None else np.nan,
                    "n_cells": int(vc.get(g, vc.get(str(g), 0))),
                }
            )
    markers = pd.DataFrame(rows)
    out_csv = tab_dir / f"{cluster_key}_top{args.n_top}_markers.csv"
    markers.to_csv(out_csv, index=False)
    print(f"Wrote {out_csv}")

    wide = markers.pivot(index="cluster", columns="rank", values="gene").rename(
        columns={i: f"gene_{i}" for i in range(1, args.n_top + 1)}
    )
    wide_path = tab_dir / f"{cluster_key}_top{args.n_top}_markers_wide.csv"
    wide.to_csv(wide_path)
    print(f"Wrote {wide_path}")

    if "X_umap_scpoli" in adata.obsm:
        mpl.rcParams.update({"figure.dpi": 300, "savefig.dpi": 300})
        fig, ax = plt.subplots(figsize=(12, 10))
        sc.pl.embedding(
            adata,
            basis="X_umap_scpoli",
            color=cluster_key,
            ax=ax,
            show=False,
            frameon=False,
            size=1.5,
            alpha=1.0,
            title=f"scPoli UMAP · Leiden res={args.resolution} ({n_cl} clusters)",
            legend_loc="on data",
            legend_fontsize=6,
            legend_fontoutline=1,
        )
        out_png = fig_dir / f"umap_{cluster_key}.png"
        fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        print(f"Wrote {out_png}")

    print(f"Writing updated object → {args.h5ad}")
    adata.write_h5ad(args.h5ad, compression="gzip")
    print("DONE")


if __name__ == "__main__":
    main()
