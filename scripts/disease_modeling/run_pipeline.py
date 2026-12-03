#!/usr/bin/env python3
"""From atlas + disease + 2G9 objects → three paired-F contrasts → double-diff + GSEA.

k=100, day 20–25. Writes into this folder only.
"""
from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib as L  # noqa: E402

warnings.filterwarnings("ignore", category=FutureWarning)


def log(msg: str) -> None:
    print(msg, flush=True)


def load_objects() -> dict:
    for p, name in (
        (L.ANNOTATED, "ANNOTATED"),
        (L.INTEGRATED, "INTEGRATED"),
        (L.PROJ, "PROJ"),
    ):
        if not p.exists():
            raise FileNotFoundError(f"Missing {name}: {p}")

    log("Loading atlas obs + latent...")
    ann = ad.read_h5ad(L.ANNOTATED, backed="r")
    aobs = ann.obs[["sample_id", "Level_2", "Age", "study"]].copy()
    ann_genes = ann.var_names.astype(str).to_numpy()
    n_ann_vars = int(ann.n_vars)
    ann.file.close()

    integ = ad.read_h5ad(L.INTEGRATED, backed="r")
    x_emb = np.asarray(integ.obsm["X_emb"], dtype=np.float32)
    integ.file.close()

    aobs["sample_id"] = aobs["sample_id"].astype(str).str.replace(".", "_", regex=False)
    aobs["Age_days"] = pd.to_numeric(aobs["Age"].map(L.parse_age), errors="coerce")

    log("Loading disease projection...")
    q = ad.read_h5ad(L.PROJ)
    q.obs["sample_id"] = q.obs["sample_id"].astype(str)
    q.obs["model"] = q.obs["sample_id"].map(L.DISEASE).astype(str)
    q_genes = q.var_names.astype(str).tolist()
    gene_pos = {g: i for i, g in enumerate(ann_genes)}
    shared = [g for g in q_genes if g in gene_pos]
    ann_gidx = np.array([gene_pos[g] for g in shared], dtype=np.int64)
    q_gidx = np.array([q_genes.index(g) for g in shared], dtype=np.int64)

    q_podo = np.where(q.obs["Level_2_pred_clean"].astype(str).to_numpy() == L.CT)[0]
    q_lat = np.asarray(q.obsm["X_scpoli"], dtype=np.float32)[q_podo]
    q_model = q.obs["model"].to_numpy()[q_podo]
    q_sid = q.obs["sample_id"].to_numpy()[q_podo]

    if "counts" in q.layers:
        q_cnt = q.layers["counts"][:, q_gidx].tocsr()[q_podo]
    else:
        q_cnt = q.X[:, q_gidx].tocsr()[q_podo]
    q_log = L.lognorm_csr(q_cnt)
    del q_cnt

    log(
        f"  disease Podocytes: {len(q_podo):,} "
        f"(Mod={(q_model == 'Moderate').sum():,}, Sev={(q_model == 'Severe').sum():,})"
    )
    log(f"  shared genes: {len(shared):,}")

    return {
        "aobs": aobs,
        "x_emb": x_emb,
        "ann_genes": ann_genes,
        "ann_gidx": ann_gidx,
        "n_ann_vars": n_ann_vars,
        "shared": shared,
        "q_log": q_log,
        "q_lat": q_lat,
        "q_model": q_model,
        "q_sid": q_sid,
    }


def _anchor_log(
    a_rows: np.ndarray, gene_idx: np.ndarray, n_ann_vars: int, cache: dict, key: str
) -> np.ndarray:
    if key in cache:
        return cache[key]
    log(f"  extracting atlas counts ({key}, n={len(a_rows):,})...")
    a_counts = L.extract_rows_counts_h5py(L.ANNOTATED, a_rows, gene_idx, n_ann_vars)
    a_log = L.lognorm_csr(a_counts)
    del a_counts
    cache[key] = a_log
    return a_log


def run_disease_contrast(
    objs: dict,
    *,
    name: str,
    a_rows: np.ndarray,
    cache: dict,
    cache_key: str,
) -> pd.DataFrame:
    out = L.CONTRASTS / name
    tab = out / "tables"
    tab.mkdir(parents=True, exist_ok=True)
    log(f"\n=== contrast: {name} | anchors={len(a_rows):,} | query={objs['q_log'].shape[0]:,} ===")
    if len(a_rows) < max(20, L.K // 2):
        raise RuntimeError(f"Too few anchors ({len(a_rows)}) for {name}")

    a_lat = objs["x_emb"][a_rows]
    a_log = _anchor_log(a_rows, objs["ann_gidx"], objs["n_ann_vars"], cache, cache_key)
    log("  wkNN match + metacell expression...")
    matched, soft, k_eff = L.match_expression(a_lat, objs["q_lat"], a_log, L.K)
    log(f"  paired F-test (k_eff={k_eff})...")
    deg = L.paired_f_test(objs["q_log"], matched, objs["shared"])
    deg.to_csv(tab / "01_pairedF_deg.tsv", sep="\t", index=False)

    diag = pd.DataFrame(
        {
            "sample_id": objs["q_sid"],
            "model": objs["q_model"],
            "wknn_row_sum": np.asarray(soft.sum(axis=1)).ravel(),
        }
    )
    diag.to_csv(tab / "00_matching_diagnostics.tsv", sep="\t", index=False)

    meta = {
        "contrast": name,
        "k": L.K,
        "k_eff": int(k_eff),
        "window": "d20_25",
        "n_query": int(objs["q_log"].shape[0]),
        "n_anchors": int(len(a_rows)),
        "n_genes": int(len(objs["shared"])),
        "weighting": "jaccard_square",
        "method": "HNOCA_wknn + cell_paired_f_nonzero",
    }
    (out / "run_meta.json").write_text(json.dumps(meta, indent=2))
    log(f"  wrote {tab / '01_pairedF_deg.tsv'}  genes={len(deg):,}")
    return deg


def run_ctrl_2g9_vs_atlas(
    objs: dict,
    a_rows: np.ndarray,
    cache: dict,
    cache_key: str,
) -> pd.DataFrame:
    name = "ctrl_2g9_vs_atlas_excl"
    out = L.CONTRASTS / name
    tab = out / "tables"
    tab.mkdir(parents=True, exist_ok=True)

    q_rows = L.query_2g9_rows(objs["aobs"])
    log(f"\n=== contrast: {name} | query_2G9={len(q_rows):,} | anchors={len(a_rows):,} ===")
    if len(q_rows) < 50 or len(a_rows) < max(20, L.K // 2):
        raise RuntimeError(f"Too few cells (query={len(q_rows)}, anchors={len(a_rows)})")

    genes = list(objs["shared"])
    gene_idx = objs["ann_gidx"]

    log("  extracting query (2G9) counts...")
    q_counts = L.extract_rows_counts_h5py(L.ANNOTATED, q_rows, gene_idx, objs["n_ann_vars"])
    q_log = L.lognorm_csr(q_counts)
    del q_counts

    a_log = _anchor_log(a_rows, gene_idx, objs["n_ann_vars"], cache, cache_key)
    q_lat = objs["x_emb"][q_rows]
    a_lat = objs["x_emb"][a_rows]
    log("  wkNN match + metacell expression...")
    matched, soft, k_eff = L.match_expression(a_lat, q_lat, a_log, L.K)
    log(f"  paired F-test (k_eff={k_eff})...")
    deg = L.paired_f_test(q_log, matched, genes)
    deg.to_csv(tab / "01_pairedF_deg.tsv", sep="\t", index=False)

    sid = objs["aobs"]["sample_id"].astype(str).to_numpy()[q_rows]
    pd.DataFrame(
        {
            "sample_id": sid,
            "model": "2G9",
            "wknn_row_sum": np.asarray(soft.sum(axis=1)).ravel(),
        }
    ).to_csv(tab / "00_matching_diagnostics.tsv", sep="\t", index=False)

    meta = {
        "contrast": name,
        "k": L.K,
        "k_eff": int(k_eff),
        "window": "d20_25",
        "n_query": int(len(q_rows)),
        "n_anchors": int(len(a_rows)),
        "n_genes": int(len(genes)),
        "weighting": "jaccard_square",
        "method": "HNOCA_wknn + cell_paired_f_nonzero",
    }
    (out / "run_meta.json").write_text(json.dumps(meta, indent=2))
    log(f"  wrote {tab / '01_pairedF_deg.tsv'}  genes={len(deg):,}")
    return deg


def build_double_diff(
    iso: pd.DataFrame, atl: pd.DataFrame, ctrl: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    m = (
        iso.rename(columns={c: f"{c}_iso" for c in iso.columns if c != "gene"})
        .merge(
            atl.rename(columns={c: f"{c}_disease_atlas" for c in atl.columns if c != "gene"}),
            on="gene",
        )
        .merge(
            ctrl.rename(columns={c: f"{c}_2g9_atlas" for c in ctrl.columns if c != "gene"}),
            on="gene",
        )
    )
    m["pct_disease_podocytes"] = m["pct_expressing_query_iso"]
    m["detected_gt50"] = m["pct_disease_podocytes"] > L.DET_CUT
    m["logFC_isogenic"] = m["logFC_iso"]
    m["logFC_disease_vs_atlas"] = m["logFC_disease_atlas"]
    m["logFC_2g9_vs_atlas"] = m["logFC_2g9_atlas"]
    m["double_diff"] = m["logFC_disease_vs_atlas"] - m["logFC_2g9_vs_atlas"]
    m["isogenic_DEG"] = m["logFC_isogenic"].abs() > L.LFC
    m["isogenic_FDR_sig"] = m["FDR_iso"] < L.FDR_CUT
    m["same_sign_double_vs_iso"] = np.sign(m["double_diff"]) == np.sign(m["logFC_isogenic"])
    nz = (m["double_diff"] != 0) & (m["logFC_isogenic"] != 0)
    m.loc[~nz, "same_sign_double_vs_iso"] = False
    m["is_Y_linked"] = m["gene"].isin(L.Y_GENES)
    m["alport_associated"] = (
        m["isogenic_DEG"]
        & m["isogenic_FDR_sig"]
        & m["detected_gt50"]
        & m["same_sign_double_vs_iso"]
        & ~m["is_Y_linked"]
    )

    focus = m.loc[m["isogenic_DEG"] & m["isogenic_FDR_sig"] & m["detected_gt50"]].copy()
    if len(focus) > 2:
        from scipy.stats import spearmanr

        rho, p = spearmanr(focus["logFC_isogenic"], focus["double_diff"])
        conc = float(focus["same_sign_double_vs_iso"].mean())
    else:
        rho, p, conc = np.nan, np.nan, np.nan

    stats = {
        "lfc_cut": L.LFC,
        "fdr_cut": L.FDR_CUT,
        "detection_cut": L.DET_CUT,
        "n_genes_merged": int(len(m)),
        "n_isogenic_DEG_detected": int(len(focus)),
        "spearman_iso_vs_double_diff": float(rho) if len(focus) > 2 else np.nan,
        "spearman_p": float(p) if len(focus) > 2 else np.nan,
        "sign_concordance_iso_vs_double_diff": conc,
        "n_alport_associated": int(m["alport_associated"].sum()),
        "formula": "double_diff = (disease-atlas_D) - (2G9-atlas_C)",
        "k": L.K,
        "window": "d20_25",
        "annotated": str(L.ANNOTATED),
        "integrated": str(L.INTEGRATED),
        "proj": str(L.PROJ),
    }
    return m, focus, stats


def write_tables(m: pd.DataFrame, focus: pd.DataFrame, stats: dict) -> None:
    L.TABLES.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([stats]).to_csv(L.TABLES / "00_summary.csv", index=False)
    keep = [
        c
        for c in [
            "gene",
            "alport_associated",
            "isogenic_DEG",
            "isogenic_FDR_sig",
            "detected_gt50",
            "same_sign_double_vs_iso",
            "is_Y_linked",
            "logFC_isogenic",
            "double_diff",
            "logFC_disease_vs_atlas",
            "logFC_2g9_vs_atlas",
            "pct_disease_podocytes",
            "FDR_iso",
            "FDR_disease_atlas",
            "FDR_2g9_atlas",
        ]
        if c in m.columns
    ]
    out = m.assign(_abs=m["logFC_isogenic"].abs()).sort_values(
        ["alport_associated", "isogenic_DEG", "isogenic_FDR_sig", "same_sign_double_vs_iso", "_abs"],
        ascending=[False, False, False, False, False],
    ).drop(columns="_abs")
    out[keep].to_csv(L.TABLES / "02_double_diff_all_genes.csv", index=False)
    focus[keep].to_csv(L.TABLES / "03_isogenic_DEGs_double_diff.csv", index=False)
    alport = out.loc[out["alport_associated"], keep]
    alport.to_csv(L.TABLES / "04_alport_associated_genes.csv", index=False)
    (L.ROOT / "run_meta.json").write_text(
        json.dumps({**stats, "alport_genes": alport["gene"].tolist()}, indent=2)
    )
    log(
        f"  Alport n={stats['n_alport_associated']}  "
        f"Spearman={stats['spearman_iso_vs_double_diff']:.3f}  "
        f"concordance={100 * stats['sign_concordance_iso_vs_double_diff']:.1f}%"
    )


def run_gsea_step(full: pd.DataFrame) -> None:
    L.GSEA_DIR.mkdir(parents=True, exist_ok=True)
    rank = pd.to_numeric(full["double_diff"], errors="coerce")
    rank.index = full["gene"].astype(str)
    rank = rank + 1e-9 * pd.to_numeric(full["logFC_isogenic"], errors="coerce").to_numpy()
    rank = rank.replace([np.inf, -np.inf], np.nan).dropna()
    log(f"  GSEA prerank on {len(rank):,} genes...")
    gsea = L.run_gsea(rank, L.load_collections())
    if gsea.empty:
        log("  GSEA empty")
        return
    gsea.to_csv(L.GSEA_DIR / "02_GSEA_full.tsv", sep="\t", index=False)
    gsea.to_csv(L.TABLES / "10_GSEA_full.tsv", sep="\t", index=False)
    kid = L.plot_gsea_bars(gsea, n=15)
    if len(kid):
        kid.to_csv(L.GSEA_DIR / "03_GSEA_kidney.tsv", sep="\t", index=False)
    log(f"  GSEA terms={len(gsea):,}; kidney plotted={len(kid)}")
    log(f"  wrote {L.FIGURES / '04c_gsea_kidney.png'}")


def main() -> None:
    L.apply_rcparams()
    L.CONTRASTS.mkdir(parents=True, exist_ok=True)
    log(f"ROOT={L.ROOT}")
    log(f"ANNOTATED={L.ANNOTATED}")
    log(f"INTEGRATED={L.INTEGRATED}")
    log(f"PROJ={L.PROJ}")

    log("\n0/4 load objects")
    objs = load_objects()
    cache: dict = {}

    a_2g9 = L.anchors_2g9(objs["aobs"])
    a_excl = L.anchors_atlas_excl_2g9(objs["aobs"])
    log(f"  anchors 2G9 d20-25: {len(a_2g9):,}")
    log(f"  anchors atlas excl 2G9 d20-25: {len(a_excl):,}")

    log("\n1/4 disease vs 2G9 (isogenic)")
    iso = run_disease_contrast(
        objs, name="disease_vs_2g9", a_rows=a_2g9, cache=cache, cache_key="anchors_2g9"
    )

    log("\n2/4 disease vs atlas excl 2G9 (atlas_D)")
    atl = run_disease_contrast(
        objs,
        name="disease_vs_atlas_excl",
        a_rows=a_excl,
        cache=cache,
        cache_key="anchors_excl",
    )

    log("\n3/4 2G9 vs atlas excl 2G9 (atlas_C)")
    ctrl = run_ctrl_2g9_vs_atlas(objs, a_excl, cache, "anchors_excl")

    log("\n4/4 double-diff merge → fig02 → GSEA")
    m, focus, stats = build_double_diff(iso, atl, ctrl)
    write_tables(m, focus, stats)
    L.plot_fig02(m, focus, stats, lfc=L.LFC, title_extra=f"FDR < {L.FDR_CUT}", n_top=10)
    run_gsea_step(m)
    log("DONE")


if __name__ == "__main__":
    main()
