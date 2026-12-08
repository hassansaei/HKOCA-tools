#!/usr/bin/env python3
"""Deep dive into Nephron cluster 2 (18,257 cells):
Subcluster on X_emb into 2-3 subclusters, inspect all 79 Snapseed markers,
lineage module scores, Level_2/Level_3_latest/study/protocol, and UMAP spread.

Writes ONLY inside `level1_lineage_audit/investigations/cache/`.
"""
from __future__ import annotations

from pathlib import Path
import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
import yaml

ROOT = Path("/data-master/pure-workspace/labss/hmami/atlas_shortcut_new_start")
AUD = ROOT / "level1_lineage_audit"
INV = AUD / "investigations"
CACHE = INV / "cache"
ANN = ROOT / "annotated_leiden_res2.0_clean.h5ad"
SNAP_YAML = ROOT / "snapseed_markers_v5.yaml"


def load_snapseed_genes() -> list[str]:
    with open(SNAP_YAML) as f:
        snap = yaml.safe_load(f)
    ordered, seen = [], set()

    def walk(node):
        if not isinstance(node, dict):
            return
        for g in node.get("marker_genes", []):
            if g not in seen:
                seen.add(g)
                ordered.append(g)
        sub = node.get("subtypes")
        if isinstance(sub, dict):
            for v in sub.values():
                walk(v)
        for k, v in node.items():
            if k not in ("marker_genes", "subtypes") and isinstance(v, dict):
                walk(v)

    walk(snap)
    return ordered


def main() -> None:
    CACHE.mkdir(parents=True, exist_ok=True)
    p = next((AUD / "Nephron" / "objects").glob("*_leiden1.5.h5ad"))
    a = ad.read_h5ad(p)
    c2_mask = a.obs["leiden_res1.5"].astype(str) == "2"
    sub = a[c2_mask].copy()
    print(f"Nephron c2 cells: {sub.n_obs:,}")

    # Neighbors on X_emb + test Leiden resolutions to get 2 or 3 clean subclusters
    sc.pp.neighbors(sub, use_rep="X_emb", n_neighbors=15, random_state=103)
    chosen_res = None
    for res in (0.08, 0.12, 0.15, 0.20, 0.25, 0.30):
        key = f"leiden_c2_{res:.2f}"
        sc.tl.leiden(sub, resolution=res, key_added=key, random_state=103)
        vc = sub.obs[key].value_counts()
        # Keep non-trivial clusters (>=200 cells)
        n_major = int((vc >= 200).sum())
        print(f"  res={res:.2f} -> n_clusters={len(vc)}, n_major(>200)={n_major}, sizes={vc.to_dict()}")
        if n_major == 3 and chosen_res is None:
            chosen_res = key
    if chosen_res is None:
        # fallback to res=0.15 or merge tiny clusters
        for res in (0.15, 0.20, 0.12, 0.25, 0.30, 0.08):
            key = f"leiden_c2_{res:.2f}"
            if key in sub.obs:
                vc = sub.obs[key].value_counts()
                if (vc >= 200).sum() >= 2:
                    chosen_res = key
                    break

    # Collapse any tiny (<200 cells) residual cluster into nearest major cluster in X_emb
    raw_lbl = sub.obs[chosen_res].astype(str).to_numpy()
    vc = pd.Series(raw_lbl).value_counts()
    major = vc[vc >= 200].index.tolist()
    if len(vc) > len(major) and major:
        x_emb = np.asarray(sub.obsm["X_emb"], dtype=np.float32)
        centroids = {m: x_emb[raw_lbl == m].mean(axis=0) for m in major}
        for tiny in vc[vc < 200].index:
            idx_t = np.where(raw_lbl == tiny)[0]
            for i in idx_t:
                best = min(major, key=lambda m: float(np.linalg.norm(x_emb[i] - centroids[m])))
                raw_lbl[i] = best
    # Renumber 0, 1, 2 by size descending
    order = pd.Series(raw_lbl).value_counts().index.tolist()
    remap = {old: str(i) for i, old in enumerate(order)}
    sub.obs["c2_subcluster"] = pd.Categorical([remap[x] for x in raw_lbl], categories=[str(i) for i in range(len(order))])
    print(f"Final c2 subclusters ({chosen_res}):", sub.obs["c2_subcluster"].value_counts().to_dict())

    # Save cell assignments + UMAP + scores
    xy = np.asarray(sub.obsm["X_umap_scpoli"], dtype=np.float32)
    score_cols = [c for c in sub.obs.columns if c.startswith("score_") and "__" not in c]
    out_cells = pd.DataFrame(
        {
            "barcode": sub.obs_names.astype(str),
            "c2_subcluster": sub.obs["c2_subcluster"].astype(str),
            "u1": xy[:, 0],
            "u2": xy[:, 1],
            "Level_2": sub.obs["Level_2"].astype(str),
            "Level_3_latest": sub.obs["Level_3_latest"].astype(str),
            "study": sub.obs["study"].astype(str),
            "diff_protocol": sub.obs["diff_protocol"].astype(str),
            "Age": sub.obs["Age"].astype(str),
        }
    )
    for sc_col in score_cols:
        out_cells[sc_col] = sub.obs[sc_col].astype(float).to_numpy()
    out_cells.to_csv(CACHE / "nephron_c2_subclusters.csv", index=False)

    # Extract ALL 79 Snapseed markers for each c2 subcluster from ANN (read-only)
    genes = load_snapseed_genes()
    full = ad.read_h5ad(ANN, backed="r")
    vn = full.var_names.astype(str).tolist()
    bc_to_row = pd.Series(np.arange(full.n_obs, dtype=np.int64), index=full.obs_names.astype(str))
    full.file.close()

    genes_present = [g for g in genes if g in vn]
    g_idx = np.array([vn.index(g) for g in genes_present], dtype=np.int64)
    g_map = np.full(len(vn), -1, dtype=np.int32)
    g_map[g_idx] = np.arange(len(g_idx), dtype=np.int32)

    r_idx = bc_to_row.loc[sub.obs_names.astype(str)].to_numpy()
    sub_ids = sub.obs["c2_subcluster"].astype(int).to_numpy()
    n_sub = int(sub_ids.max()) + 1
    sizes = np.bincount(sub_ids, minlength=n_sub)
    pos_cnt = np.zeros((n_sub, len(genes_present)), dtype=np.int64)
    mean_sum = np.zeros((n_sub, len(genes_present)), dtype=np.float64)

    order_rows = np.argsort(r_idx)
    r_sorted = r_idx[order_rows]
    s_sorted = sub_ids[order_rows]

    with h5py.File(ANN, "r") as f:
        gc = f["layers"]["counts"]
        gx = f["X"]
        indptr_c = gc["indptr"][:]
        indptr_x = gx["indptr"][:]
        for r, sid in zip(r_sorted, s_sorted):
            sc0, ec0 = int(indptr_c[r]), int(indptr_c[r + 1])
            if ec0 > sc0:
                cols = g_map[np.asarray(gc["indices"][sc0:ec0], dtype=np.int64)]
                hit = cols[cols >= 0]
                if len(hit):
                    pos_cnt[sid, hit] += 1
            sx0, ex0 = int(indptr_x[r]), int(indptr_x[r + 1])
            if ex0 > sx0:
                cols_x = g_map[np.asarray(gx["indices"][sx0:ex0], dtype=np.int64)]
                m_x = cols_x >= 0
                if np.any(m_x):
                    dat_x = np.asarray(gx["data"][sx0:ex0], dtype=np.float64)[m_x]
                    mean_sum[sid, cols_x[m_x]] += dat_x

    df_pct = pd.DataFrame(100.0 * pos_cnt / sizes[:, None], columns=genes_present)
    df_pct.insert(0, "n_cells", sizes)
    df_pct.insert(0, "c2_subcluster", [f"c2_sub{i}" for i in range(n_sub)])
    df_pct.to_csv(CACHE / "nephron_c2_subclusters_snapseed_pct.csv", index=False)

    df_mean = pd.DataFrame(mean_sum / sizes[:, None], columns=genes_present)
    df_mean.insert(0, "n_cells", sizes)
    df_mean.insert(0, "c2_subcluster", [f"c2_sub{i}" for i in range(n_sub)])
    df_mean.to_csv(CACHE / "nephron_c2_subclusters_snapseed_mean.csv", index=False)

    # Summary print
    key_cols = ["PAX2","PAX8","EPCAM","LYPD1","CDH6","KRT8","KRT18","PDGFRA","PDGFRB","COL14A1","COL1A1","PRRX1","ACTA2","TAGLN","EBF3","ZFHX4","COL9A3","TOP2A","MKI67","UBE2C","HES6","STMN2","SOX2","KDR","PECAM1"]
    key_cols = [c for c in key_cols if c in df_pct.columns]
    print("\n=== Nephron c2 subclusters key markers (% expressing) ===")
    print(df_pct[["c2_subcluster", "n_cells"] + key_cols].round(1).to_string(index=False))

    sc_df = out_cells.groupby("c2_subcluster")[score_cols].mean().round(3)
    print("\n=== Nephron c2 subclusters mean module scores ===")
    print(sc_df.to_string())


if __name__ == "__main__":
    main()
