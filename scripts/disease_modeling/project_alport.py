#!/usr/bin/env python3
"""Project Alport organoids (Moderate 1C3_B1, Severe 2F10_B1) onto the atlas.

scPoli query surgery against the local reference model, then snap-NN placement
onto the atlas seed UMAP (X_umap_scpoli). Writes alport_projected.h5ad under
alport_projection/projections/ 
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.neighbors import NearestNeighbors

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
ALPORT_ROOT = HERE.parent.parents[2]

from scpoli_helpers import (  # noqa: E402
    align_to_reference_genes,
    classify_safe,
    get_latent_safe,
    load_model_attrs,
    load_reference_genes,
    patch_anndata_for_scarches,
)

QUERY = ALPORT_ROOT / "data" / "query" / "sct_prepared_rna_counts.h5ad"
MODEL_DIR = ALPORT_ROOT / "data" / "model" / "scPoli_Reference_Model_leiden_res2.0_clean"
ATLAS_INT = ALPORT_ROOT / "data" / "atlas" / "scpoli_integrated_reannotated_final.h5ad"

PROJ_DIR = ALPORT_ROOT / "projections"
OUT_H5AD = PROJ_DIR / "alport_projected.h5ad"
SURG_DIR = PROJ_DIR / "scpoli_query_surgery"
SUMMARY = PROJ_DIR / "alport_projection_summary.json"

NN_UMAP = 30
SURGERY_EPOCHS = 50
SURGERY_PRETRAIN = 40


def main() -> None:
    PROJ_DIR.mkdir(parents=True, exist_ok=True)
    patch_anndata_for_scarches()
    import torch
    from scarches.models.scpoli import scPoli

    print(f"Loading Alport query: {QUERY}")
    q_raw = ad.read_h5ad(QUERY)
    if "counts" in q_raw.layers:
        q_raw.X = (
            q_raw.layers["counts"].tocsr()
            if sp.issparse(q_raw.layers["counts"])
            else sp.csr_matrix(q_raw.layers["counts"])
        )
    elif not sp.issparse(q_raw.X):
        q_raw.X = sp.csr_matrix(q_raw.X)

    attrs = load_model_attrs(MODEL_DIR)
    cond_keys = attrs.get("condition_keys_") or ["study", "sample_id"]
    if isinstance(cond_keys, str):
        cond_keys = [cond_keys]
    placeholder_col = attrs["cell_type_keys_"][0]
    ref_genes = load_reference_genes(MODEL_DIR)

    if "study" not in q_raw.obs.columns:
        q_raw.obs["study"] = "Alport_XLAS"
    q_raw.obs["study"] = q_raw.obs["study"].astype(str)
    q_raw.obs["sample_id"] = q_raw.obs["sample_id"].astype(str)

    q_aligned = align_to_reference_genes(q_raw, ref_genes)
    q_aligned.obs[placeholder_col] = pd.Categorical(["Unknown"] * q_aligned.n_obs)
    for ck in cond_keys:
        q_aligned.obs[ck] = q_aligned.obs[ck].astype(str).astype("category")
    q_aligned.obs["conditions_combined"] = (
        q_aligned.obs[cond_keys].astype(str).agg("_".join, axis=1)
    )

    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"Device: {device}")

    orig_setitem = pd.DataFrame.__setitem__

    def _setitem(self, key, value):
        if key == "conditions_combined" and isinstance(value, pd.DataFrame) and value.shape[1] == 1:
            value = value.iloc[:, 0]
        return orig_setitem(self, key, value)

    surgery_ready = (SURG_DIR / "model_params.pt").exists()
    pd.DataFrame.__setitem__ = _setitem
    try:
        if surgery_ready:
            print(f"Reusing saved surgery model: {SURG_DIR}")
            scpoli_query = scPoli.load(str(SURG_DIR), adata=q_aligned, map_location=device)
        else:
            scpoli_query = scPoli.load_query_data(
                adata=q_aligned,
                reference_model=str(MODEL_DIR),
                labeled_indices=[],
                unknown_ct_names=["Unknown"],
                map_location=device,
            )
    finally:
        pd.DataFrame.__setitem__ = orig_setitem

    if not surgery_ready:
        print(
            f"Training scPoli query surgery "
            f"(epochs={SURGERY_EPOCHS}, cells={q_aligned.n_obs:,})..."
        )
        scpoli_query.train(
            n_epochs=SURGERY_EPOCHS,
            pretraining_epochs=SURGERY_PRETRAIN,
            eta=10.0,
            early_stopping_kwargs={
                "early_stopping_metric": "val_prototype_loss",
                "mode": "min",
                "threshold": 0,
                "patience": 20,
                "reduce_lr": True,
                "lr_patience": 13,
                "lr_factor": 0.1,
            },
            use_early_stopping=True,
        )
        SURG_DIR.mkdir(parents=True, exist_ok=True)
        scpoli_query.save(str(SURG_DIR), overwrite=True)
        print(f"Saved surgery model → {SURG_DIR}")

    print("Extracting latent + classifying Level_2...")
    q_lat = np.asarray(get_latent_safe(scpoli_query, q_aligned, mean=True), dtype=np.float32)
    res = classify_safe(scpoli_query, q_aligned)
    proto_key = getattr(scpoli_query, "cell_type_keys_", [placeholder_col])[0]
    if proto_key not in res:
        proto_key = next(iter(res))
    preds = np.asarray(res[proto_key]["preds"]).astype(str)
    uncert = np.asarray(res[proto_key]["uncert"], dtype=np.float32)

    print(f"Loading atlas latent + UMAP from {ATLAS_INT.name}...")
    ann = ad.read_h5ad(ATLAS_INT, backed="r")
    a_obs = ann.obs[["Level_1", "Level_2"]].copy()
    x_emb = np.asarray(ann.obsm["X_emb"], dtype=np.float32)
    ann.file.close()

    l2_to_l1 = (
        a_obs.groupby(["Level_2", "Level_1"], observed=True)
        .size()
        .reset_index(name="n")
        .sort_values(["Level_2", "n"], ascending=[True, False])
        .drop_duplicates("Level_2")
        .set_index("Level_2")["Level_1"]
        .to_dict()
    )

    with h5py.File(ATLAS_INT, "r") as fh:
        atlas_umap = np.asarray(fh["obsm"]["X_umap_scpoli"], dtype=np.float32)

    print(f"Snap-NN UMAP placement (k={NN_UMAP})...")
    nn = NearestNeighbors(n_neighbors=NN_UMAP, metric="euclidean", n_jobs=-1)
    nn.fit(x_emb)
    dists, idx = nn.kneighbors(q_lat)
    w = 1.0 / np.maximum(dists, 1e-6)
    w = w / w.sum(axis=1, keepdims=True)
    q_umap = np.einsum("nk,nkd->nd", w, atlas_umap[idx]).astype(np.float32)

    q_out = ad.AnnData(X=q_raw.X.copy(), obs=q_raw.obs.copy(), var=q_raw.var.copy())
    q_out.layers["counts"] = q_raw.X.copy()
    q_out.obsm["X_scpoli"] = q_lat
    q_out.obsm["X_umap_scpoli_projected"] = q_umap
    q_out.obs["Level_2_pred"] = pd.Categorical(preds)
    q_out.obs["Level_2_pred_clean"] = pd.Categorical(preds)
    q_out.obs["Level_1_pred"] = pd.Categorical(
        pd.Series(preds, index=q_out.obs_names).map(l2_to_l1).fillna("Off_target_cells").astype(str)
    )
    q_out.obs["Level_2_uncert"] = uncert
    q_out.obs["mean_nn_dist_30"] = dists.mean(axis=1).astype(np.float32)
    q_out.obs["model"] = q_out.obs["sample_id"].map(
        {"1C3_B1": "Moderate", "2F10_B1": "Severe"}
    ).fillna("Other")

    q_out.write_h5ad(OUT_H5AD, compression="gzip")
    summary = {
        "n_cells": int(q_out.n_obs),
        "device": device,
        "samples": q_out.obs["sample_id"].value_counts().to_dict(),
        "Level_2_pred": q_out.obs["Level_2_pred_clean"].value_counts().to_dict(),
        "surgery_reused": surgery_ready,
        "model_dir": str(MODEL_DIR),
        "atlas_integrated": str(ATLAS_INT),
        "out_h5ad": str(OUT_H5AD),
    }
    SUMMARY.write_text(json.dumps(summary, indent=2))
    print("Saved projected object:", OUT_H5AD)
    print("Level_2_pred counts:", summary["Level_2_pred"])


if __name__ == "__main__":
    main()
