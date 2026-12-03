#!/usr/bin/env python3
"""Helpers for the Alport double-diff package (DE, GSEA, figures).

Object paths default under alport_projection/; override with
ALPORT_ANNOTATED / ALPORT_INTEGRATED / ALPORT_PROJ.
"""
from __future__ import annotations

import os
import re
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
from matplotlib.lines import Line2D
from scipy.stats import f as f_dist
from statsmodels.stats.multitest import multipletests

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ALPORT_ROOT = ROOT.parents[2]

ANNOTATED = Path(
    os.environ.get(
        "ALPORT_ANNOTATED",
        str(ALPORT_ROOT / "data" / "atlas" / "annotated_reannotated.h5ad"),
    )
)
INTEGRATED = Path(
    os.environ.get(
        "ALPORT_INTEGRATED",
        str(ALPORT_ROOT / "data" / "atlas" / "scpoli_integrated_reannotated_final.h5ad"),
    )
)
PROJ = Path(
    os.environ.get(
        "ALPORT_PROJ",
        str(ALPORT_ROOT / "projections" / "alport_projected.h5ad"),
    )
)

GENE_SETS = ROOT / "gene_sets"
TABLES = ROOT / "tables"
FIGURES = ROOT / "figures"
GSEA_DIR = ROOT / "gsea"
CONTRASTS = ROOT / "contrasts"

SEED = 20261125
CT = "Podocytes"
DISEASE = {"1C3_B1": "Moderate", "2F10_B1": "Severe"}
CTRL2G9 = ["2G9_R1", "2G9_R2"]
K = 100
AGE_LO, AGE_HI = 20.0, 25.0
MIN_PODO_WINDOW = 20
LFC = 0.1
FDR_CUT = 0.05
DET_CUT = 0.50

C_UP, C_DOWN = "#D7191C", "#2C7BB6"

COLLECTIONS = {
    "GO_BP": "c5.go.bp.v2024.1.Hs.symbols.gmt",
    "GO_CC": "c5.go.cc.enrichr_GO_Cellular_Component_2023.gmt",
    "KEGG": "c2.cp.kegg.v2023.1.Hs.symbols.gmt",
    "Reactome": "c2.cp.reactome.v2024.1.Hs.symbols.gmt",
}

KIDNEY_RE = re.compile(
    r"(kidney|nephron|glomerul|podocyt|basement.?membrane|basal.?lamina|"
    r"ECM.?receptor|extracellular.?matrix|collagen|focal.?adhesion|"
    r"adherens.?junction|slit.?diaphragm|renal)",
    re.I,
)
EXCLUDE_TERM_RE = re.compile(r"adrenaline|noradrenaline|adrenal_cortex|adrenal_gland", re.I)

FORCE_UP = ["EMP3", "TUBB2A", "PTH1R", "UBE2M", "AIF1"]
FORCE_DN = ["MAGI1", "FHIT", "COL4A5", "COL3A1", "MACROD2"]
Y_GENES = {
    "RPS4Y1", "DDX3Y", "UTY", "EIF1AY", "USP9Y", "KDM5D",
    "ZFY", "NLGN4Y", "TMSB4Y", "XIST",
}


def apply_rcparams() -> None:
    plt.rcParams.update(
        {
            "font.size": 14,
            "axes.titlesize": 16,
            "axes.labelsize": 14,
            "xtick.labelsize": 12,
            "ytick.labelsize": 12,
            "legend.fontsize": 12,
            "legend.title_fontsize": 13,
            "figure.titlesize": 18,
            "font.weight": "normal",
            "axes.labelweight": "normal",
            "axes.titleweight": "normal",
            "font.style": "normal",
        }
    )


def savefig(fig, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=300, bbox_inches="tight")


def parse_age(v) -> float:
    s = str(v).strip().lower()
    m = re.match(r"^d(\d+(?:\.\d+)?)$", s)
    if m:
        return float(m.group(1))
    try:
        return float(s)
    except Exception:
        return float("nan")


def extract_rows_counts_h5py(
    h5_path: Path, row_idx: np.ndarray, gene_idx: np.ndarray, n_full_vars: int
) -> sp.csr_matrix:
    row_idx = np.asarray(row_idx, dtype=np.int64)
    gene_idx = np.asarray(gene_idx, dtype=np.int64)
    k = len(gene_idx)
    mapping = np.full(n_full_vars, -1, dtype=np.int64)
    mapping[gene_idx] = np.arange(k, dtype=np.int64)
    data_out, col_out = [], []
    new_indptr = np.zeros(len(row_idx) + 1, dtype=np.int64)
    nnz = 0
    with h5py.File(h5_path, "r") as f:
        g = f["layers"]["counts"]
        indptr = g["indptr"][:]
        for i, r in enumerate(row_idx):
            s, e = int(indptr[r]), int(indptr[r + 1])
            if e > s:
                idx = np.asarray(g["indices"][s:e], dtype=np.int64)
                dat = np.asarray(g["data"][s:e], dtype=np.float32)
                cols = mapping[idx]
                keep = cols >= 0
                if np.any(keep):
                    data_out.append(dat[keep])
                    col_out.append(cols[keep].astype(np.int32))
                    nnz += int(keep.sum())
            new_indptr[i + 1] = nnz
    d = np.concatenate(data_out) if data_out else np.array([], dtype=np.float32)
    c = np.concatenate(col_out) if col_out else np.array([], dtype=np.int32)
    return sp.csr_matrix((d, c, new_indptr), shape=(len(row_idx), k))


def lognorm_csr(counts: sp.csr_matrix) -> np.ndarray:
    lib = np.asarray(counts.sum(axis=1)).ravel()
    lib = np.where(lib > 0, lib, 1.0)
    x = counts.multiply(1e4 / lib[:, None]).tocsr()
    x.data = np.log1p(x.data).astype(np.float32)
    return np.asarray(x.toarray(), dtype=np.float32)


def f_nonzero_matrix(E: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    n = E.shape[0]
    coef = E.mean(axis=0)
    resid = E - coef
    df_resid = max(n - 1, 1)
    mss = (resid ** 2).sum(axis=0) / df_resid
    num = (E ** 2).sum(axis=0) / n
    with np.errstate(divide="ignore", invalid="ignore"):
        fval = num / np.where(mss > 0, mss, np.nan)
        p = 1.0 - np.abs(0.5 - f_dist.cdf(fval, n, df_resid)) * 2.0
    p = np.where(np.isfinite(p), p, 1.0)
    fval = np.where(np.isfinite(fval), fval, 0.0)
    return fval.astype(float), coef.astype(float), p.astype(float)


def filter_deg_table(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    gene = out["gene"].astype(str)
    keep = ~gene.str.upper().str.startswith("MT-")
    return out.loc[keep].reset_index(drop=True)


def paired_f_test(query_X: np.ndarray, matched_X: np.ndarray, genes: list[str]) -> pd.DataFrame:
    diff = np.asarray(query_X, dtype=np.float64) - np.asarray(matched_X, dtype=np.float64)
    fval, coef, pval = f_nonzero_matrix(diff)
    holm = multipletests(pval, method="holm")[1]
    bh = multipletests(pval, method="fdr_bh")[1]
    pct_q = (np.asarray(query_X) > 0).mean(axis=0)
    pct_m = (np.asarray(matched_X) > 0).mean(axis=0)
    out = pd.DataFrame(
        {
            "gene": genes,
            "logFC": coef,
            "mean_query": np.asarray(query_X, dtype=float).mean(axis=0),
            "mean_matched": np.asarray(matched_X, dtype=float).mean(axis=0),
            "f": fval,
            "PValue": pval,
            "padj_holm": holm,
            "FDR": bh,
            "pct_expressing_query": pct_q,
            "pct_expressing_matched": pct_m,
            "n_pairs": diff.shape[0],
            "statistical_mode": "cell_paired_f_nonzero",
        }
    )
    out["signed_logp"] = np.sign(out["logFC"]) * (
        -np.log10(np.clip(out["PValue"].to_numpy(dtype=float), 1e-300, 1.0))
    )
    return filter_deg_table(out).sort_values("PValue").reset_index(drop=True)


def match_expression(a_lat, q_lat, a_log, k: int):
    from metacell_matching import get_wknn, row_normalize

    k_eff = int(min(k, a_lat.shape[0]))
    wknn = get_wknn(
        ref=a_lat,
        query=q_lat,
        k=k_eff,
        query2ref=True,
        ref2query=False,
        weighting_scheme="jaccard_square",
    )
    soft = row_normalize(wknn)
    matched = soft @ a_log
    if hasattr(matched, "toarray"):
        matched = np.asarray(matched.toarray(), dtype=np.float32)
    else:
        matched = np.asarray(matched, dtype=np.float32)
    return matched, soft, k_eff


def _podo_age_ok(aobs: pd.DataFrame) -> tuple[np.ndarray, pd.Series, np.ndarray]:
    l2 = aobs["Level_2"].astype(str)
    sid = aobs["sample_id"].astype(str)
    age = aobs["Age_days"].to_numpy(dtype=float)
    podo = (l2 == CT).to_numpy()
    age_ok = np.isfinite(age) & (age >= AGE_LO) & (age <= AGE_HI)
    return podo, sid, age_ok


def anchors_2g9(aobs: pd.DataFrame) -> np.ndarray:
    podo, sid, age_ok = _podo_age_ok(aobs)
    return np.where(podo & sid.isin(CTRL2G9).to_numpy() & age_ok)[0].astype(np.int64)


def anchors_atlas_excl_2g9(aobs: pd.DataFrame) -> np.ndarray:
    podo, sid, age_ok = _podo_age_ok(aobs)
    exclude = set(DISEASE) | set(CTRL2G9)
    base = podo & ~sid.isin(exclude).to_numpy() & age_ok
    vc = pd.Series(sid[base]).value_counts()
    keep = set(vc[vc >= MIN_PODO_WINDOW].index)
    return np.where(base & sid.isin(keep).to_numpy())[0].astype(np.int64)


def query_2g9_rows(aobs: pd.DataFrame) -> np.ndarray:
    podo, sid, age_ok = _podo_age_ok(aobs)
    q = np.where(podo & sid.isin(CTRL2G9).to_numpy() & age_ok)[0].astype(np.int64)
    if len(q) < 100:
        q = np.where(podo & sid.isin(CTRL2G9).to_numpy())[0].astype(np.int64)
    return q


def read_gmt(path: Path) -> dict[str, list[str]]:
    out = {}
    with path.open() as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3:
                out[parts[0]] = [g for g in parts[2:] if g]
    return out


def clean_term(term: str) -> str:
    t = str(term)
    for pref in ("HALLMARK_", "KEGG_", "REACTOME_", "GOBP_", "GOCC_", "GO_"):
        if t.upper().startswith(pref):
            t = t[len(pref) :]
            break
    if "(GO:" in t:
        t = t.split("(GO:")[0].strip()
    return t.replace("_", " ").strip()


def load_collections() -> dict[str, dict[str, list[str]]]:
    return {name: read_gmt(GENE_SETS / fname) for name, fname in COLLECTIONS.items()}


def run_gsea(rank: pd.Series, collections: dict[str, dict[str, list[str]]]) -> pd.DataFrame:
    import gseapy as gp

    rnk = rank.dropna().sort_values(ascending=False)
    parts = []
    for cname, gsets in collections.items():
        try:
            pre = gp.prerank(
                rnk=rnk,
                gene_sets=gsets,
                min_size=10,
                max_size=500,
                permutation_num=500,
                seed=SEED,
                outdir=None,
                no_plot=True,
                verbose=False,
            )
            res = pre.res2d.copy()
            res["collection"] = cname
            parts.append(res)
        except Exception as e:
            print(f"GSEA warn {cname}: {e}", flush=True)
    if not parts:
        return pd.DataFrame()
    out = pd.concat(parts, ignore_index=True)
    tcol = "Term" if "Term" in out.columns else out.columns[0]
    fcol = "FDR q-val" if "FDR q-val" in out.columns else "NOM p-val"
    out["term_clean"] = out[tcol].map(clean_term)
    out["NES"] = pd.to_numeric(out["NES"], errors="coerce")
    out["FDR"] = pd.to_numeric(out[fcol], errors="coerce")
    return out


def _side_labels(ax, df: pd.DataFrame, lim: float) -> None:
    up = df[df["logFC_isogenic"] > 0].sort_values("double_diff", ascending=False).reset_index(drop=True)
    dn = df[df["logFC_isogenic"] < 0].sort_values("double_diff", ascending=False).reset_index(drop=True)

    def stack_y(n: int, y_hi: float, y_lo: float) -> np.ndarray:
        if n <= 0:
            return np.array([])
        if n == 1:
            return np.array([(y_hi + y_lo) / 2.0])
        return np.linspace(y_hi, y_lo, n)

    for sub, x_lab, ha, y_hi, y_lo in (
        (up, lim * 0.55, "left", lim * 0.70, lim * 0.12),
        (dn, -lim * 0.55, "right", -lim * 0.12, -lim * 0.70),
    ):
        if not len(sub):
            continue
        ys = stack_y(len(sub), y_hi, y_lo)
        for i, r in sub.iterrows():
            ax.annotate(
                str(r["gene"]),
                xy=(float(r["logFC_isogenic"]), float(r["double_diff"])),
                xytext=(x_lab, float(ys[i])),
                textcoords="data",
                fontsize=7.5,
                color="#B2182B",
                ha=ha,
                va="center",
                bbox=dict(
                    boxstyle="round,pad=0.10",
                    facecolor="white",
                    edgecolor="#B2182B",
                    alpha=0.92,
                    linewidth=0.45,
                ),
                arrowprops=dict(
                    arrowstyle="-",
                    color="#B2182B",
                    lw=0.5,
                    alpha=0.65,
                    shrinkA=2,
                    shrinkB=3,
                    connectionstyle="arc3,rad=0",
                ),
                zorder=6,
                clip_on=True,
            )


def plot_fig02(
    full: pd.DataFrame,
    focus: pd.DataFrame,
    stats: dict,
    *,
    lfc: float = 0.1,
    title_extra: str = "FDR < 0.05",
    n_top: int = 10,
) -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    apply_rcparams()
    alport = full.loc[full["alport_associated"]].copy()
    top_up = alport.loc[alport["logFC_isogenic"] > 0].nlargest(n_top, "logFC_isogenic")
    top_dn = alport.loc[alport["logFC_isogenic"] < 0].nsmallest(n_top, "logFC_isogenic")
    force = alport.loc[alport["gene"].isin(FORCE_UP + FORCE_DN)]
    label_df = pd.concat([top_up, top_dn, force], ignore_index=True).drop_duplicates("gene")
    present_force = sorted(force["gene"].tolist())
    skipped_force = [g for g in FORCE_UP + FORCE_DN if g not in set(present_force)]

    fig, ax = plt.subplots(figsize=(9.6, 6.8))
    not_focus = full["detected_gt50"] & ~(full["isogenic_DEG"] & full["isogenic_FDR_sig"])
    bg = full.loc[not_focus]
    ax.scatter(
        bg["logFC_isogenic"], bg["double_diff"], s=4, c="0.75", alpha=0.22,
        rasterized=True, linewidths=0, label=f"Detected, not iso call (n={len(bg):,})",
    )
    disagree = focus.loc[~focus["same_sign_double_vs_iso"]]
    ax.scatter(
        disagree["logFC_isogenic"], disagree["double_diff"], s=18, c="#E69F00", alpha=0.9,
        linewidths=0, label=f"Disagree on direction (n={len(disagree)})", zorder=3,
    )
    if len(alport):
        ax.scatter(
            alport["logFC_isogenic"], alport["double_diff"], s=16, c="#D7191C", alpha=0.8,
            linewidths=0, label=f"Alport-associated (n={len(alport)})", zorder=4,
        )
    if len(label_df):
        ax.scatter(
            label_df["logFC_isogenic"], label_df["double_diff"], s=42,
            facecolors="none", edgecolors="#B2182B", linewidths=1.2, zorder=5,
        )

    lim = max(
        float(np.nanmax(np.abs(np.concatenate([
            focus["logFC_isogenic"].to_numpy(), focus["double_diff"].to_numpy()
        ])))) * 1.15,
        0.5,
    )
    ax.axhline(0, color="0.5", lw=0.8)
    ax.axvline(0, color="0.5", lw=0.8)
    ax.plot([-lim, lim], [-lim, lim], ls="--", color="0.4", lw=1.0, label="y = x")
    ax.axvline(lfc, color="0.65", ls=":", lw=0.9)
    ax.axvline(-lfc, color="0.65", ls=":", lw=0.9)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("logFC isogenic (disease − 2G9)", fontsize=14)
    ax.set_ylabel(
        "Double difference\n"
        r"(disease − $\mathrm{atlas}_{D}$) − (2G9 − $\mathrm{atlas}_{C}$)",
        fontsize=14,
    )
    subtitle = f"Podocytes · k={K} · day {AGE_LO:.0f}–{AGE_HI:.0f} · |logFC| > {lfc} · detection >50%"
    if title_extra:
        subtitle = f"{subtitle} · {title_extra}"
    ax.set_title("Isogenic logFC vs atlas-corrected double difference\n" + subtitle, fontsize=15)
    rho = float(stats["spearman_iso_vs_double_diff"])
    conc = float(stats["sign_concordance_iso_vs_double_diff"])
    ax.text(
        0.03, 0.97,
        f"Spearman ρ = {rho:.3f}\nSign concordance = {100 * conc:.1f}%\n(isogenic calls, n={len(focus)})",
        transform=ax.transAxes, va="top", ha="left", fontsize=11,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="0.8", alpha=0.95),
        zorder=7,
    )
    if len(label_df):
        _side_labels(ax, label_df, lim)

    handles, labels = ax.get_legend_handles_labels()
    extra = [
        Line2D([0], [0], color="none", label=r"$\mathrm{atlas}_{D}$: atlas metacells of disease (excl 2G9)"),
        Line2D([0], [0], color="none", label=r"$\mathrm{atlas}_{C}$: atlas metacells of 2G9 (excl 2G9)"),
    ]
    fig.subplots_adjust(right=0.68)
    ax.legend(
        handles + extra, labels + [h.get_label() for h in extra],
        loc="upper left", bbox_to_anchor=(1.03, 1.0), frameon=False, fontsize=9, borderaxespad=0.0,
    )
    savefig(fig, FIGURES / "02_isogenic_vs_double_diff.png")
    plt.close(fig)
    print(
        f"Wrote {FIGURES / '02_isogenic_vs_double_diff.png'}  "
        f"n_top={n_top}; labeled={len(label_df)}; forced={present_force}; skipped={skipped_force}",
        flush=True,
    )


def _gsea_prep(gsea: pd.DataFrame) -> pd.DataFrame:
    g = gsea.copy()
    g["NES"] = pd.to_numeric(g["NES"], errors="coerce")
    g["FDR"] = pd.to_numeric(g["FDR"], errors="coerce")
    g = g.dropna(subset=["NES", "FDR"])
    g = g[~g["term_clean"].astype(str).str.contains(EXCLUDE_TERM_RE, na=False)]
    g["term_plot"] = g["term_clean"].astype(str).map(lambda t: (t[:72] + "…") if len(t) > 72 else t)
    if "collection" in g.columns:
        g["term_plot"] = g.apply(lambda r: f"{r['term_plot']}  [{r['collection']}]", axis=1)
    return g


def _gsea_barh(ax, plot_df: pd.DataFrame, title: str, colors) -> None:
    if plot_df.empty:
        ax.text(0.5, 0.5, "No enriched terms", ha="center", va="center", fontsize=14)
        ax.set_axis_off()
        return
    ordered = plot_df.sort_values("NES")
    cols = colors if isinstance(colors, (list, tuple, np.ndarray)) else [colors] * len(ordered)
    ax.barh(ordered["term_plot"], ordered["NES"], color=cols, edgecolor="none", height=0.72)
    ax.axvline(0, color="0.35", lw=1.0)
    ax.set_xlabel("NES", fontsize=14)
    ax.set_title(title, fontsize=15, pad=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(axis="y", labelsize=11)
    ax.annotate(
        "disease down", xy=(0, 0), xycoords=("axes fraction", "axes fraction"),
        xytext=(0.02, -0.12), textcoords="axes fraction",
        color=C_DOWN, fontsize=11, ha="left", va="top", annotation_clip=False,
    )
    ax.annotate(
        "disease up", xy=(0, 0), xycoords=("axes fraction", "axes fraction"),
        xytext=(0.98, -0.12), textcoords="axes fraction",
        color=C_UP, fontsize=11, ha="right", va="top", annotation_clip=False,
    )


def plot_gsea_bars(gsea: pd.DataFrame, n: int = 15) -> pd.DataFrame:
    FIGURES.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)
    apply_rcparams()
    if gsea is None or gsea.empty:
        return pd.DataFrame()
    g = _gsea_prep(gsea)

    def colors_by_nes(sub: pd.DataFrame) -> list[str]:
        return [C_UP if nes > 0 else C_DOWN for nes in sub.sort_values("NES")["NES"]]

    def one(sub: pd.DataFrame, title: str, path: Path, by_sign: bool = False, solid=None):
        fig, ax = plt.subplots(figsize=(9.4, max(5.0, 0.36 * max(len(sub), 1) + 1.8)))
        cols = colors_by_nes(sub) if by_sign or solid is None else solid
        _gsea_barh(ax, sub, title, cols)
        fig.tight_layout()
        savefig(fig, path)
        plt.close(fig)

    up = g[g["NES"] > 0].sort_values("FDR").head(n)
    dn = g[g["NES"] < 0].sort_values("FDR").head(n)
    one(up, f"GSEA up (top {n} by FDR)", FIGURES / "04a_gsea_up.png", solid=C_UP)
    one(dn, f"GSEA down (top {n} by FDR)", FIGURES / "04b_gsea_down.png", solid=C_DOWN)

    kidney_pat = KIDNEY_RE.pattern.replace("(", "(?:")
    term_hit = g["term_clean"].astype(str).str.contains(kidney_pat, case=False, na=False, regex=True)
    if "Term" in g.columns:
        term_hit = term_hit | g["Term"].astype(str).str.contains(kidney_pat, case=False, na=False, regex=True)
    kid = g[term_hit].sort_values("FDR").head(max(n, 20))
    one(kid, f"Kidney-related GSEA (top {len(kid)})", FIGURES / "04c_gsea_kidney.png", by_sign=True)
    kid_out = kid.drop(columns=["term_plot"], errors="ignore")
    kid_out.to_csv(TABLES / "04c_gsea_kidney.tsv", sep="\t", index=False)

    comb = pd.concat([up, dn], ignore_index=True).drop_duplicates(subset=["term_plot"])
    fig, ax = plt.subplots(figsize=(10.2, max(6.2, 0.34 * max(len(comb), 1) + 2.0)))
    _gsea_barh(ax, comb, f"GSEA combined (top {n} up / {n} down)", colors_by_nes(comb))
    fig.tight_layout()
    savefig(fig, FIGURES / "04d_gsea_combined.png")
    plt.close(fig)
    return kid_out
