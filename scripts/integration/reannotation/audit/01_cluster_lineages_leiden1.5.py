#!/usr/bin/env python3
"""Step 01: within-lineage Leiden 1.5 on the post-integration res2.0 atlas.

Input
-----
``scpoli_integrated_leiden_res2.0_clean.h5ad``
  The clean scPoli-integrated organoid atlas (res2.0 annotation lineage).
  Required: ``obsm['X_emb']``, ``obs['Level_1']``.

What this step does
-------------------
Snapseed / res2.0 labels are largely correct, but some pockets remain mixed
inside a Level_1 compartment. To expose those pockets without retraining
scPoli:

1. Subset cells by current ``Level_1``.
2. Build neighbors on ``X_emb`` (n_neighbors=15, random_state=103).
3. Cluster with Leiden resolution **1.5** (random_state=103).
4. For Nephron Leiden cluster ``2`` only, subcluster on ``X_emb`` into three
   major programs (stromal-like / proliferative / NPC) using a short
   resolution sweep, then renumber subclusters 0,1,2 by size.

Leiden 1.5 is an **audit clustering** only. It does not replace the atlas
embedding and is not written back onto the source h5ad.

Output (under ``outputs/``; source h5ad never overwritten)
---------------------------------------------------------
- ``tables/barcode_leiden1.5_assignments.tsv.gz``
- ``tables/leiden1.5_per_lineage_cluster_counts.csv``
- ``cache/nephron_c2_subclusters.csv``
- ``tables/step01_clustering_metadata.json``

Run next: ``../02_apply_reannotation.py``
"""
from __future__ import annotations

import json
import sys
from datetime import datetime
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

HERE = Path(__file__).resolve().parent
PKG = HERE.parent
if str(PKG) not in sys.path:
    sys.path.insert(0, str(PKG))

from paths import (  # noqa: E402
    C2_SUBCLUSTERS,
    CLUSTER_ASSIGNMENTS,
    CLUSTER_COUNTS,
    LEIDEN_RES,
    LINEAGES,
    N_NEIGHBORS,
    OUT_CACHE,
    OUT_TABLES,
    SEED,
    SRC_INT,
    STEP01_META,
)


def _emb_only_subset(adata: ad.AnnData, mask: np.ndarray) -> ad.AnnData:
    """Minimal AnnData with obs + X_emb (no expression matrix copy)."""
    idx = np.flatnonzero(mask)
    sub = ad.AnnData(
        X=np.zeros((idx.size, 1), dtype=np.float32),
        obs=adata.obs.iloc[idx].copy(),
    )
    sub.obs_names = adata.obs_names[idx]
    sub.obsm["X_emb"] = np.asarray(adata.obsm["X_emb"][idx], dtype=np.float32)
    return sub


def cluster_lineages_leiden_1_5(
    adata: ad.AnnData,
) -> tuple[np.ndarray, np.ndarray, pd.DataFrame]:
    n = adata.n_obs
    lineage_before = np.full(n, "NA", dtype=object)
    leiden = np.full(n, "NA", dtype=object)
    l1 = adata.obs["Level_1"].astype(str).to_numpy()
    count_rows: list[dict] = []

    for lin in LINEAGES:
        mask = l1 == lin
        n_lin = int(mask.sum())
        if n_lin == 0:
            print(f"  [{lin}] skip (0 cells)")
            continue
        print(
            f"  [{lin}] n={n_lin:,} → neighbors(nn={N_NEIGHBORS}) "
            f"+ Leiden res={LEIDEN_RES}"
        )
        sub = _emb_only_subset(adata, mask)
        sc.pp.neighbors(
            sub,
            use_rep="X_emb",
            n_neighbors=N_NEIGHBORS,
            random_state=SEED,
            key_added="neighbors_emb",
        )
        sc.tl.leiden(
            sub,
            resolution=LEIDEN_RES,
            random_state=SEED,
            key_added="leiden_res1.5",
            neighbors_key="neighbors_emb",
        )
        labels = sub.obs["leiden_res1.5"].astype(str).to_numpy()
        lineage_before[mask] = lin
        leiden[mask] = labels
        vc = pd.Series(labels).value_counts()
        for cl, n_cells in vc.items():
            count_rows.append(
                {
                    "lineage_before": lin,
                    "leiden_res1.5": str(cl),
                    "n_cells": int(n_cells),
                }
            )
        print(f"    → {vc.shape[0]} clusters; largest={int(vc.iloc[0]):,}")

    return lineage_before, leiden, pd.DataFrame(count_rows)


def subcluster_nephron_c2(
    adata: ad.AnnData,
    lineage_before: np.ndarray,
    leiden: np.ndarray,
) -> tuple[np.ndarray, str]:
    """Split Nephron Leiden-1.5 cluster 2 into three major subclusters."""
    c2_sub = np.full(adata.n_obs, "NA", dtype=object)
    mask = (lineage_before == "Nephron") & (leiden == "2")
    n_c2 = int(mask.sum())
    if n_c2 == 0:
        raise RuntimeError("No Nephron Leiden-1.5 cluster '2' found for subclustering.")

    print(f"  [Nephron c2] n={n_c2:,} → subcluster sweep on X_emb")
    sub = _emb_only_subset(adata, mask)
    sc.pp.neighbors(sub, use_rep="X_emb", n_neighbors=N_NEIGHBORS, random_state=SEED)

    chosen_res = None
    for res in (0.08, 0.12, 0.15, 0.20, 0.25, 0.30):
        key = f"leiden_c2_{res:.2f}"
        sc.tl.leiden(sub, resolution=res, key_added=key, random_state=SEED)
        vc = sub.obs[key].value_counts()
        n_major = int((vc >= 200).sum())
        print(
            f"    res={res:.2f} → n_clusters={len(vc)}, "
            f"n_major(>=200)={n_major}, sizes={vc.to_dict()}"
        )
        if n_major == 3 and chosen_res is None:
            chosen_res = key

    if chosen_res is None:
        for res in (0.15, 0.20, 0.12, 0.25, 0.30, 0.08):
            key = f"leiden_c2_{res:.2f}"
            if key in sub.obs:
                vc = sub.obs[key].value_counts()
                if (vc >= 200).sum() >= 2:
                    chosen_res = key
                    break
    if chosen_res is None:
        raise RuntimeError("Failed to choose a Nephron c2 Leiden resolution.")

    raw_lbl = sub.obs[chosen_res].astype(str).to_numpy()
    vc = pd.Series(raw_lbl).value_counts()
    major = vc[vc >= 200].index.tolist()
    if len(vc) > len(major) and major:
        x_emb = np.asarray(sub.obsm["X_emb"], dtype=np.float32)
        centroids = {m: x_emb[raw_lbl == m].mean(axis=0) for m in major}
        for tiny in vc[vc < 200].index:
            for i in np.where(raw_lbl == tiny)[0]:
                best = min(
                    major,
                    key=lambda m: float(np.linalg.norm(x_emb[i] - centroids[m])),
                )
                raw_lbl[i] = best

    # Renumber 0, 1, 2 by descending size.
    order = pd.Series(raw_lbl).value_counts().index.tolist()
    remap = {old: str(i) for i, old in enumerate(order)}
    renum = np.array([remap[x] for x in raw_lbl], dtype=object)
    c2_sub[mask] = renum
    print(
        f"    final ({chosen_res}): "
        + ", ".join(
            f"sub{k}={int(v):,}" for k, v in pd.Series(renum).value_counts().items()
        )
    )
    return c2_sub, chosen_res


def main() -> None:
    if not SRC_INT.exists():
        raise FileNotFoundError(f"Missing source integrated object: {SRC_INT}")

    OUT_TABLES.mkdir(parents=True, exist_ok=True)
    OUT_CACHE.mkdir(parents=True, exist_ok=True)

    print(f"Loading integrated h5ad: {SRC_INT}")
    adata = ad.read_h5ad(SRC_INT)
    if "X_emb" not in adata.obsm:
        raise KeyError("Missing obsm['X_emb']")
    if "Level_1" not in adata.obs:
        raise KeyError("Missing obs['Level_1']")

    barcodes = adata.obs_names.astype(str).to_numpy()

    print("Per-Level_1 Leiden res=1.5 on X_emb …")
    lineage_before, leiden, cluster_counts = cluster_lineages_leiden_1_5(adata)
    cluster_counts.to_csv(CLUSTER_COUNTS, index=False)

    print("Subclustering Nephron Leiden cluster 2 …")
    c2_sub, c2_key = subcluster_nephron_c2(adata, lineage_before, leiden)

    assign = pd.DataFrame(
        {
            "barcode": barcodes,
            "lineage_before": lineage_before,
            "leiden_res1.5": leiden,
            "nephron_c2_subcluster": c2_sub,
        }
    )
    assign.to_csv(CLUSTER_ASSIGNMENTS, sep="\t", index=False)

    c2_mask = c2_sub != "NA"
    pd.DataFrame(
        {
            "barcode": barcodes[c2_mask],
            "c2_subcluster": c2_sub[c2_mask],
            "chosen_leiden_key": c2_key,
        }
    ).to_csv(C2_SUBCLUSTERS, index=False)

    meta = {
        "created_at": datetime.now().isoformat(timespec="seconds"),
        "source_integrated_h5ad": str(SRC_INT),
        "n_cells": int(adata.n_obs),
        "leiden_params": {
            "resolution": LEIDEN_RES,
            "n_neighbors": N_NEIGHBORS,
            "random_state": SEED,
            "use_rep": "X_emb",
            "scope": "per_Level_1",
        },
        "nephron_c2_chosen_leiden_key": c2_key,
        "n_nephron_c2_cells": int(c2_mask.sum()),
        "outputs": {
            "assignments": str(CLUSTER_ASSIGNMENTS),
            "cluster_counts": str(CLUSTER_COUNTS),
            "c2_subclusters": str(C2_SUBCLUSTERS),
        },
    }
    STEP01_META.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")

    print(f"Wrote assignments → {CLUSTER_ASSIGNMENTS}")
    print(f"Wrote counts      → {CLUSTER_COUNTS}")
    print(f"Wrote c2 subs     → {C2_SUBCLUSTERS}")
    print("DONE step 01. Next: python 02_apply_reannotation.py")


if __name__ == "__main__":
    main()
