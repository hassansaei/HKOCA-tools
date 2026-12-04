#!/usr/bin/env python
"""wkNN label transfer + snap organoids onto each reference UMAP."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.neighbors import NearestNeighbors

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lib_projection import (  # noqa: E402
    OUT,
    RANDOM_SEED,
    UNLABELED_CATEGORY,
    WKNN_K,
    ensure_cache_dirs,
    ensure_dirs,
    save_json,
    setup_logging,
)

ensure_cache_dirs()
logger = setup_logging("03_land_query")

MAX_OVERLAY = 80000
SNAP_K = 15
LABEL_KEYS = {"adult": "fine_annotation", "fetal": "author_annotation"}


def wknn_transfer(ref_latent, qry_latent, ref_labels, k=WKNN_K):
    n_ref = ref_latent.shape[0]
    k_ref = min(k, max(1, n_ref - 1))
    k_qr = min(k, n_ref)

    nn_ref = NearestNeighbors(
        n_neighbors=min(k_ref + 1, n_ref), metric="euclidean", n_jobs=-1
    )
    nn_ref.fit(ref_latent)
    _, ref_idx_full = nn_ref.kneighbors(ref_latent)
    ref_nn = np.empty((n_ref, k_ref), dtype=np.int32)
    for i, row in enumerate(ref_idx_full):
        s = [int(j) for j in row if int(j) != i][:k_ref]
        if len(s) < k_ref:
            s = s + [i] * (k_ref - len(s))
        ref_nn[i] = s

    nn_qr = NearestNeighbors(n_neighbors=k_qr, metric="euclidean", n_jobs=-1)
    nn_qr.fit(ref_latent)
    _, qry_idx = nn_qr.kneighbors(qry_latent)
    qry_nn = np.ascontiguousarray(qry_idx, dtype=np.int32)

    uniq = sorted({str(x) for x in ref_labels})
    lab_to_code = {lab: i for i, lab in enumerate(uniq)}
    label_codes = np.asarray([lab_to_code[str(x)] for x in ref_labels], dtype=np.int32)
    n_labels = len(uniq)

    try:
        from numba import njit, prange

        @njit(cache=True)
        def _jaccard_sq(a, b):
            i = j = inter = 0
            na, nb = a.shape[0], b.shape[0]
            aa = np.sort(a)
            bb = np.sort(b)
            while i < na and j < nb:
                if aa[i] == bb[j]:
                    inter += 1
                    i += 1
                    j += 1
                elif aa[i] < bb[j]:
                    i += 1
                else:
                    j += 1
            union = na + nb - inter
            if union == 0:
                return 0.0
            jac = inter / union
            return jac * jac

        @njit(parallel=True, cache=True)
        def _vote(qry_nn_, ref_nn_, label_codes_, n_labels_):
            n = qry_nn_.shape[0]
            kk = qry_nn_.shape[1]
            best = np.empty(n, dtype=np.int32)
            conf = np.empty(n, dtype=np.float32)
            for qi in prange(n):
                scores = np.zeros(n_labels_, dtype=np.float64)
                total = 0.0
                qn = qry_nn_[qi]
                for t in range(kk):
                    b = qn[t]
                    w = _jaccard_sq(qn, ref_nn_[b])
                    lab = label_codes_[b]
                    scores[lab] += w
                    total += w
                if total <= 0:
                    counts = np.zeros(n_labels_, dtype=np.int32)
                    for t in range(kk):
                        counts[label_codes_[qn[t]]] += 1
                    bi = 0
                    for lab in range(1, n_labels_):
                        if counts[lab] > counts[bi]:
                            bi = lab
                    best[qi] = bi
                    conf[qi] = counts[bi] / max(counts.sum(), 1)
                else:
                    bi = 0
                    for lab in range(1, n_labels_):
                        if scores[lab] > scores[bi]:
                            bi = lab
                    best[qi] = bi
                    conf[qi] = scores[bi] / total
            return best, conf

        logger.info("wkNN voting with numba (n_query=%d k=%d)", qry_nn.shape[0], k_qr)
        best_codes, confidence = _vote(qry_nn, ref_nn, label_codes, n_labels)
        transferred = np.asarray([uniq[int(c)] for c in best_codes], dtype=object)
        return transferred, np.asarray(confidence, dtype=np.float32)
    except Exception as exc:
        logger.warning("numba path failed (%s); Python fallback", exc)

    transferred = np.empty(qry_latent.shape[0], dtype=object)
    confidence = np.zeros(qry_latent.shape[0], dtype=np.float32)
    ref_nbrs = [set(row.tolist()) for row in ref_nn]
    for qi in range(qry_latent.shape[0]):
        nbrs = [int(j) for j in qry_nn[qi]]
        qset = set(nbrs)
        scores = {}
        for r in nbrs:
            inter = len(qset & ref_nbrs[r])
            union = len(qset | ref_nbrs[r])
            jacc = (inter / union) if union > 0 else 0.0
            lab = str(ref_labels[r])
            scores[lab] = scores.get(lab, 0.0) + jacc * jacc
        if not scores:
            transferred[qi] = "NA"
            confidence[qi] = 0.0
            continue
        ranked = sorted(scores.items(), key=lambda x: x[1], reverse=True)
        transferred[qi] = ranked[0][0]
        total = sum(scores.values())
        confidence[qi] = float(ranked[0][1] / total) if total > 0 else 0.0
    return transferred, confidence


def run_wknn(atlas: str, label_key: str) -> Path:
    mapped_path = OUT["projection"] / f"organoid_mapped_{atlas}.h5ad"
    latent_path = OUT["reference"] / f"{atlas}_scANVI_latent.h5ad"
    logger.info("=== wkNN: %s ===", atlas)
    reference = sc.read_h5ad(latent_path)
    query = sc.read_h5ad(mapped_path)
    if "X_scANVI" not in reference.obsm or "X_scANVI" not in query.obsm:
        raise KeyError(f"{atlas}: missing X_scANVI")

    ref_labels = reference.obs[label_key].astype(str).to_numpy()
    valid = pd.notna(ref_labels) & ~np.isin(
        ref_labels, ["", "nan", "None", "NA", "Unknown", UNLABELED_CATEGORY]
    )
    if int(valid.sum()) < WKNN_K:
        raise RuntimeError(f"{atlas}: only {valid.sum()} labelled ref cells")

    ref_latent = np.asarray(reference.obsm["X_scANVI"][valid], dtype=np.float32)
    qry_latent = np.asarray(query.obsm["X_scANVI"], dtype=np.float32)
    transferred, confidence = wknn_transfer(
        ref_latent, qry_latent, ref_labels[valid], k=WKNN_K
    )

    query.obs["weighted_knn_label"] = pd.Categorical(transferred)
    query.obs["wkNN_label"] = query.obs["weighted_knn_label"]
    query.obs["weighted_knn_confidence"] = confidence
    query.obs["wkNN_confidence"] = confidence
    query.obs["scANVI_wkNN_agreement"] = (
        query.obs["scANVI_predicted_label"].astype(str).to_numpy() == transferred
    )

    query.write_h5ad(mapped_path, compression="gzip")
    tagged = mapped_path.with_name(mapped_path.stem + "_wknn.h5ad")
    query.write_h5ad(tagged, compression="gzip")

    if "Level_2" in query.obs.columns:
        ct = pd.crosstab(
            query.obs["Level_2"].astype(str),
            query.obs["weighted_knn_label"].astype(str),
        )
        ct.to_csv(OUT["results"] / f"crosstab_Level2_x_wkNN_{atlas}.csv")
        ct.div(ct.sum(axis=1).replace(0, np.nan), axis=0).to_csv(
            OUT["results"] / f"crosstab_Level2_x_wkNN_{atlas}_frac.csv"
        )

    query.obs.groupby("weighted_knn_label", observed=True)["weighted_knn_confidence"].agg(
        ["count", "mean", "median"]
    ).reset_index().to_csv(
        OUT["results"] / f"wknn_confidence_by_label_{atlas}.csv", index=False
    )
    save_json(
        {
            "atlas": atlas,
            "k": WKNN_K,
            "n_query": int(query.n_obs),
            "n_ref_valid": int(valid.sum()),
            "mean_confidence": float(confidence.mean()),
            "agreement_scANVI": float(query.obs["scANVI_wkNN_agreement"].mean()),
        },
        OUT["results"] / f"wknn_summary_{atlas}.json",
    )
    return tagged


def style_ax(ax, title):
    ax.set_title(title, fontsize=16)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("UMAP1", fontsize=14)
    ax.set_ylabel("UMAP2", fontsize=14)
    for spine in ax.spines.values():
        spine.set_visible(False)


def fit_reference_umap(reference, atlas):
    if "X_umap_reference" in reference.obsm:
        logger.info("%s: reusing existing reference UMAP", atlas)
        return reference
    logger.info("%s: neighbors + UMAP on reference latent", atlas)
    sc.pp.neighbors(reference, use_rep="X_scANVI", n_neighbors=30, random_state=RANDOM_SEED)
    sc.tl.umap(reference, random_state=RANDOM_SEED)
    reference.obsm["X_umap_reference"] = reference.obsm["X_umap"].copy()
    return reference


def snap_query(reference, query, atlas):
    ref_umap = np.asarray(reference.obsm["X_umap_reference"], dtype=np.float32)
    ref_lat = np.asarray(reference.obsm["X_scANVI"], dtype=np.float32)
    qry_lat = np.asarray(query.obsm["X_scANVI"], dtype=np.float32)
    k = min(SNAP_K, ref_lat.shape[0])
    nn = NearestNeighbors(n_neighbors=k, metric="euclidean", n_jobs=-1)
    nn.fit(ref_lat)
    dist, idx = nn.kneighbors(qry_lat)
    w = 1.0 / np.maximum(dist, 1e-6)
    w = w / w.sum(axis=1, keepdims=True)
    query.obsm["X_umap_on_reference"] = np.einsum("ik,ikj->ij", w, ref_umap[idx]).astype(
        np.float32
    )
    query.obs["snap_nn_ref_index"] = idx[:, 0]
    logger.info("%s: snapped %d query cells (k=%d)", atlas, qry_lat.shape[0], k)
    return query


def stratified_idx(obs, key, n_max, seed):
    rng = np.random.default_rng(seed)
    n = len(obs)
    if key not in obs.columns or n <= n_max:
        return np.arange(n, dtype=np.intp)
    labels = obs[key].astype(str).to_numpy()
    parts = []
    per = max(50, n_max // max(len(pd.unique(labels)), 1))
    for lab in pd.unique(labels):
        ix = np.flatnonzero(labels == lab)
        if len(ix) > per:
            ix = rng.choice(ix, size=per, replace=False)
        parts.append(ix)
    out = np.concatenate(parts)
    if len(out) > n_max:
        out = rng.choice(out, size=n_max, replace=False)
    return np.sort(out.astype(np.intp, copy=False))


def plot_atlas(reference, query, label_key, atlas):
    fig_dir = OUT["figures"] / atlas
    fig_dir.mkdir(parents=True, exist_ok=True)
    ru = np.asarray(reference.obsm["X_umap_reference"])
    qu = np.asarray(query.obsm["X_umap_on_reference"])
    xlim = (min(ru[:, 0].min(), qu[:, 0].min()) - 0.5, max(ru[:, 0].max(), qu[:, 0].max()) + 0.5)
    ylim = (min(ru[:, 1].min(), qu[:, 1].min()) - 0.5, max(ru[:, 1].max(), qu[:, 1].max()) + 0.5)

    fig, ax = plt.subplots(figsize=(8, 6))
    labs = reference.obs[label_key].astype(str)
    for lab in sorted(labs.unique()):
        m = labs == lab
        ax.scatter(
            ru[m, 0], ru[m, 1], s=1, alpha=0.35, linewidths=0,
            label=lab if int(m.sum()) > 200 else None,
        )
    style_ax(ax, f"{atlas}: reference {label_key}")
    ax.legend(markerscale=4, fontsize=12, loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False)
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    fig.savefig(fig_dir / "UMAP_reference_celltypes.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 6))
    ax.scatter(ru[:, 0], ru[:, 1], c="#DDDDDD", s=1, alpha=0.25, linewidths=0)
    hb = ax.hexbin(qu[:, 0], qu[:, 1], gridsize=80, cmap="YlOrRd", mincnt=1, linewidths=0)
    cbar = plt.colorbar(hb, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("organoid cells", fontsize=12)
    cbar.ax.tick_params(labelsize=12)
    style_ax(ax, f"{atlas}: organoid presence on reference UMAP")
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    fig.savefig(fig_dir / "UMAP_organoid_presence.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    if "Level_2" in query.obs:
        idx = stratified_idx(query.obs, "Level_2", MAX_OVERLAY, RANDOM_SEED)
        fig, ax = plt.subplots(figsize=(8, 6))
        ax.scatter(ru[:, 0], ru[:, 1], c="#EEEEEE", s=1, alpha=0.3, linewidths=0)
        l2 = query.obs["Level_2"].astype(str).to_numpy()
        for lab in sorted(set(l2[idx])):
            m = l2[idx] == lab
            ax.scatter(qu[idx][m, 0], qu[idx][m, 1], s=2, alpha=0.5, linewidths=0, label=lab)
        style_ax(ax, f"{atlas}: organoid Level_2 on reference UMAP")
        ax.legend(markerscale=3, fontsize=12, loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False)
        ax.set_xlim(*xlim)
        ax.set_ylim(*ylim)
        fig.savefig(fig_dir / "UMAP_organoid_Level2.png", dpi=300, bbox_inches="tight")
        plt.close(fig)

    tkey = "wkNN_label" if "wkNN_label" in query.obs else "scANVI_predicted_label"
    if tkey in query.obs:
        idx = stratified_idx(query.obs, tkey, MAX_OVERLAY, RANDOM_SEED)
        fig, ax = plt.subplots(figsize=(8, 6))
        ax.scatter(ru[:, 0], ru[:, 1], c="#EEEEEE", s=1, alpha=0.3, linewidths=0)
        labs = query.obs[tkey].astype(str).to_numpy()
        for lab in sorted(set(labs[idx])):
            m = labs[idx] == lab
            ax.scatter(qu[idx][m, 0], qu[idx][m, 1], s=2, alpha=0.5, linewidths=0, label=lab)
        style_ax(ax, f"{atlas}: organoid {tkey} on reference UMAP")
        ax.legend(markerscale=3, fontsize=12, loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False)
        ax.set_xlim(*xlim)
        ax.set_ylim(*ylim)
        fig.savefig(fig_dir / f"UMAP_organoid_{tkey}.png", dpi=300, bbox_inches="tight")
        plt.close(fig)

    reference.write_h5ad(OUT["reference"] / f"{atlas}_scANVI_latent_umap.h5ad", compression="gzip")
    query.write_h5ad(OUT["projection"] / f"organoid_on_{atlas}_umap.h5ad", compression="gzip")
    logger.info("%s UMAP figures → %s", atlas, fig_dir)


def run_umap(atlas: str, label_key: str) -> None:
    ref_path = OUT["reference"] / f"{atlas}_scANVI_latent.h5ad"
    qry_w = OUT["projection"] / f"organoid_mapped_{atlas}_wknn.h5ad"
    qry_path = qry_w if qry_w.exists() else OUT["projection"] / f"organoid_mapped_{atlas}.h5ad"
    reference = fit_reference_umap(sc.read_h5ad(ref_path), atlas)
    query = snap_query(reference, sc.read_h5ad(qry_path), atlas)
    plot_atlas(reference, query, label_key, atlas)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--atlas", choices=("adult", "fetal", "both"), default="both")
    ap.add_argument(
        "--step",
        choices=("wknn", "umap", "both"),
        default="both",
        help="wkNN only, UMAP only, or both (default)",
    )
    args = ap.parse_args()

    ensure_dirs()
    atlases = ("adult", "fetal") if args.atlas == "both" else (args.atlas,)
    for atlas in atlases:
        label_key = LABEL_KEYS[atlas]
        if args.step in ("wknn", "both"):
            run_wknn(atlas, label_key)
        if args.step in ("umap", "both"):
            run_umap(atlas, label_key)
    logger.info("Landing complete (%s / %s)", args.atlas, args.step)


if __name__ == "__main__":
    main()
