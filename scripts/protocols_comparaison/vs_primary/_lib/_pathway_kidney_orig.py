#!/usr/bin/env python
"""Kidney-focused pathways for protocol differences vs primary (adult/fetal)."""
from __future__ import annotations

import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import obonet
import pandas as pd
import seaborn as sns
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lib_config import (  # noqa: E402
    DIRS,
    PATHS,
    PRIMARIES,
    PROTOCOL_COLORS,
    PROTOCOLS_3,
    TARGET_CELLTYPES,
    apply_fig_style,
    ensure_dirs,
)

apply_fig_style()

P_THRESH = 0.05
UP, DN = "#C62828", "#1565C0"

# Core kidney / nephron / metabolism programs (all cell types)
KIDNEY_GO_PARENTS = [
    "GO:0001822", "GO:0072001", "GO:0001655", "GO:0003094", "GO:0097205",
    "GO:0003097", "GO:0097254", "GO:0003093", "GO:0032835", "GO:0072080",
    "GO:0072073", "GO:0072012", "GO:0072310", "GO:0072311", "GO:0090521",
    "GO:0072112", "GO:0070293",
]

# Transport / ion / channel — applied ONLY for Proximal_tubule
TRANSPORT_GO_PARENTS = [
    "GO:0055085",  # transmembrane transport
    "GO:0006811",  # ion transport
    "GO:0006865",  # amino acid transport
    "GO:0015849",  # organic acid transport
    "GO:0015711",  # organic anion transport
    "GO:0015695",  # organic cation transport
    "GO:0006814",  # sodium ion transport
    "GO:0006813",  # potassium ion transport
    "GO:0006816",  # calcium ion transport
    "GO:0006817",  # phosphate ion transport
    "GO:0005216",  # ion channel activity
    "GO:0015075",  # ion transmembrane transporter activity
]

NAME_RE = re.compile(
    r"kidney|renal|nephron|glomerul|podocyt|ureteric|collecting duct|"
    r"proximal tubul|distal tubul|loop of henle|thick ascending|"
    r"juxtaglomerul|renin|aldosterone|aquaporin|metaneph|"
    r"bicarbonate reclamation|sodium reabsorb|potassium secretion|"
    r"water reabsorb|nephropathy|nephritis|polycystic kidney|"
    r"vitamin d|calcium reabsorb|"
    r"amino acid (?:catabolic|metabolic)|"
    r"fatty acid|oxidative phosphoryl|xenobiotic|bile acid|"
    r"citric acid|tca cycle|glycolysis|hypoxia|emt|wnt|notch|tgf|"
    r"epithelial.?mesenchymal|extracellular matrix|collagen|"
    r"basement membrane|slit diaphragm|mTORC1|apoptosis",
    re.I,
)

# PT-only transport lexicon
TRANSPORT_RE = re.compile(
    r"organic cation|organic anion|zwitterion transport|"
    r"slc transporter|slc[- ]mediated|"
    r"amino acid (?:transport|reabsorb|import)|"
    r"\btransport\b|\btransporter\b|transmembrane transport|"
    r"\bchannel\b|ion channel|channel activity|"
    r"ion transport|cation|anion|"
    r"monocarboxylic|dicarboxylic|carboxylic acid|"
    r"organic substance transport|nitrogen compound transport|"
    r"sodium ion|potassium ion|calcium ion|magnesium ion|chloride|"
    r"phosphate|bicarbonate|proton transmembrane|"
    r"brush border|microvilli|endocytosis|import into cell|"
    r"icosanoid transport|lipid transport|bile acid and bile salt|"
    r"symporter|antiporter|exchanger|solute carrier|"
    r"reabsorb|secretion",
    re.I,
)

HALLMARK_KEEP = re.compile(
    r"OXIDATIVE_PHOSPHORYLATION|GLYCOLYSIS|HYPOXIA|EMT|EPITHELIAL_MESENCHYMAL|"
    r"FATTY_ACID|MTORC1|TNFA|INFLAMMATORY|APOPTOSIS|P53|WNT|TGF|"
    r"MYC|G2M|E2F|INTERFERON|COMPLEMENT|ANGIOGENESIS",
    re.I,
)


def clean_term(term: str, max_len: int = 52) -> str:
    s = re.sub(r"^\[.*?\]\s*", "", str(term))
    s = re.sub(r"\s*\(GO:\d+\)$", "", s)
    return s[: max_len - 1] + "…" if len(s) > max_len else s


def _go_descendants(obo_path: Path, parents: list[str]) -> set[str]:
    if not obo_path.exists():
        return set()
    graph = obonet.read_obo(obo_path)
    union: set[str] = set()
    for parent in parents:
        if parent in graph:
            union |= set(nx.ancestors(graph, parent)) | {parent}
    return union


def kidney_go_ids(obo_path: Path) -> set[str]:
    return _go_descendants(obo_path, KIDNEY_GO_PARENTS)


def transport_go_ids(obo_path: Path) -> set[str]:
    return _go_descendants(obo_path, TRANSPORT_GO_PARENTS)


def is_kidney(term: str, ontology: set[str]) -> bool:
    """Core kidney filter (no broad transport) — all cell types."""
    t = str(term)
    if NAME_RE.search(t) or HALLMARK_KEEP.search(t):
        return True
    return any(g in t for g in ontology)


def is_transport(term: str, ontology_transport: set[str]) -> bool:
    """Transport / ion / channel — Proximal_tubule only."""
    t = str(term)
    if TRANSPORT_RE.search(t):
        return True
    return any(g in t for g in ontology_transport)


def select_kidney_rows(
    ora: pd.DataFrame,
    ontology: set[str],
    ontology_transport: set[str],
    cell_type: str | None = None,
) -> pd.DataFrame:
    """Kidney ORA rows; transport terms added only for Proximal_tubule."""
    sub = ora if cell_type is None else ora[ora["cell_type"] == cell_type]
    base = sub[sub["term"].astype(str).map(lambda t: is_kidney(t, ontology))]
    if cell_type == "Proximal_tubule":
        tr = sub[sub["term"].astype(str).map(lambda t: is_transport(t, ontology_transport))]
        out = pd.concat([base, tr], ignore_index=True)
        return out.drop_duplicates(
            subset=[
                c
                for c in ["primary", "cell_type", "gene_set", "protocol", "library", "term"]
                if c in out.columns
            ]
        )
    return base.copy()


def _diverging_from_ora(
    d: pd.DataFrame,
    primary: str,
    title: str,
    out_png: Path,
    top_n: int = 28,
    min_p: float = 1.0,
) -> None:
    """Build Shared Up/Down diverging bars from an ORA subset."""
    if d.empty:
        return
    d = d.copy()
    if min_p < 1.0:
        keep_terms = set(d.loc[d["pval"] < min_p, "term"])
        d = d[d["term"].isin(keep_terms)]
    if d.empty:
        return
    d["nlp"] = -np.log10(np.clip(d["pval"].to_numpy(float), 1e-300, 1))
    rows = []
    for (lib, term), g in d.groupby(["library", "term"]):
        up = g[g["gene_set"] == "Shared_Up_3of3"]
        dn = g[g["gene_set"] == "Shared_Down_3of3"]
        rows.append(
            {
                "label": f"[{lib}] {clean_term(term, 58)}",
                "up": float(up["nlp"].max()) if len(up) else 0.0,
                "down": float(dn["nlp"].max()) if len(dn) else 0.0,
                "up_sig": bool((up["pval"] < P_THRESH).any()) if len(up) else False,
                "down_sig": bool((dn["pval"] < P_THRESH).any()) if len(dn) else False,
            }
        )
    bar = pd.DataFrame(rows)
    if bar.empty:
        return
    bar["sort"] = bar[["up", "down"]].max(axis=1)
    bar = bar.sort_values("sort").tail(top_n).reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(13.5, max(5, 0.34 * len(bar) + 2)))
    for i, r in bar.iterrows():
        if r["down"] > 0:
            ax.barh(i, -r["down"], height=0.7, color=DN if r["down_sig"] else "#90CAF9")
        if r["up"] > 0:
            ax.barh(i, r["up"], height=0.7, color=UP if r["up_sig"] else "#EF9A9A")
    ax.axvline(0, color="#222", lw=1)
    ax.set_yticks(range(len(bar)))
    ax.set_yticklabels(bar["label"], fontsize=11)
    ax.set_xlabel(f"−log10(p)  (left = Shared Down, right = Shared Up vs {primary})", fontsize=13)
    ax.set_title(title, fontsize=15)
    ax.legend(
        handles=[
            Patch(facecolor=UP, label="Shared Up (org>primary)"),
            Patch(facecolor=DN, label="Shared Down (org<primary)"),
            Patch(facecolor="#EF9A9A", label="n.s. Up (p≥0.05)"),
            Patch(facecolor="#90CAF9", label="n.s. Down (p≥0.05)"),
        ],
        frameon=False,
        fontsize=10,
        loc="upper left",
        bbox_to_anchor=(1.02, 1.0),
        borderaxespad=0.0,
    )
    ax.spines[["top", "right"]].set_visible(False)
    fig.subplots_adjust(right=0.72)
    fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.3)
    plt.close(fig)


def plot_shared_diverging(
    ora: pd.DataFrame,
    primary: str,
    cell_type: str,
    out_png: Path,
    ontology: set[str],
    ontology_transport: set[str],
) -> None:
    """Top kidney-filtered Shared ORA terms by −log10(p).

    Transport lexicon is included only for Proximal_tubule.
    Dark bars = p<0.05, light bars = n.s.
    """
    kid_ct = select_kidney_rows(ora, ontology, ontology_transport, cell_type=cell_type)
    d = kid_ct[
        (kid_ct["primary"] == primary)
        & (kid_ct["cell_type"] == cell_type)
        & (kid_ct["gene_set"].isin(["Shared_Up_3of3", "Shared_Down_3of3"]))
    ].copy()
    top_n = 30 if cell_type == "Proximal_tubule" else 28
    _diverging_from_ora(
        d,
        primary,
        f"{cell_type.replace('_', ' ')}: shared programs vs {primary}",
        out_png,
        top_n=top_n,
        min_p=1.0,
    )


FDR_GSEA = 0.25


def plot_shared_gsea_nes_diverging(
    gsea: pd.DataFrame,
    primary: str,
    cell_type: str,
    out_png: Path,
    ontology: set[str],
    ontology_transport: set[str],
    top_n: int | None = None,
) -> bool:
    """GSEA analogue of shared kidney diverging panel, scored by mean NES.

    Shared = same NES sign in all 3 protocols. Bar length = |mean NES|.
    Dark = FDR≤0.25 in ≥2 protocols; light = weaker.
    Does not touch ORA shared_kidney_diverging figures.
    """
    if top_n is None:
        top_n = 30 if cell_type == "Proximal_tubule" else 28
    sub = gsea[(gsea["primary"] == primary) & (gsea["cell_type"] == cell_type)].copy()
    if sub.empty:
        return False

    def _keep(term: str) -> bool:
        if is_kidney(term, ontology):
            return True
        return cell_type == "Proximal_tubule" and is_transport(term, ontology_transport)

    sub = sub[sub["Term"].astype(str).map(_keep)]
    if sub.empty:
        return False

    nes = sub.pivot_table(index="Term", columns="protocol", values="NES", aggfunc="mean")
    fdr = sub.pivot_table(index="Term", columns="protocol", values="FDR", aggfunc="min")
    cols = [p for p in PROTOCOLS_3 if p in nes.columns]
    if len(cols) < 3:
        return False
    nes = nes.reindex(columns=cols)
    fdr = fdr.reindex(index=nes.index, columns=cols)
    nes = nes.dropna()
    if nes.empty:
        return False

    same_sign = np.sign(nes).nunique(axis=1) == 1
    nes = nes.loc[same_sign]
    fdr = fdr.reindex(nes.index)
    if nes.empty:
        return False

    mean_nes = nes.mean(axis=1)
    n_sig = (fdr <= FDR_GSEA).sum(axis=1)

    def _label(term: str, max_len: int = 52) -> str:
        t = str(term)
        m = re.match(r"^(\[.*?\])\s*(.*)$", t)
        if not m:
            return clean_term(t, max_len)
        body = re.sub(r"\s*\(GO:\d+\)$", "", m.group(2))
        if len(body) > max_len:
            body = body[: max_len - 1] + "…"
        return f"{m.group(1)} {body}"

    bar = pd.DataFrame(
        {
            "term": nes.index.astype(str),
            "label": [_label(t) for t in nes.index],
            "nes": mean_nes.to_numpy(float),
            "n_sig": n_sig.reindex(nes.index).fillna(0).astype(int).to_numpy(),
        }
    )
    bar["absnes"] = bar["nes"].abs()
    bar["sig"] = bar["n_sig"] >= 2
    bar = bar.sort_values("absnes").tail(top_n).reset_index(drop=True)

    fig, ax = plt.subplots(figsize=(13.5, max(5, 0.34 * len(bar) + 2)))
    for i, r in bar.iterrows():
        if r["nes"] < 0:
            ax.barh(i, r["nes"], height=0.7, color=DN if r["sig"] else "#90CAF9")
        elif r["nes"] > 0:
            ax.barh(i, r["nes"], height=0.7, color=UP if r["sig"] else "#EF9A9A")
    ax.axvline(0, color="#222", lw=1)
    ax.set_yticks(range(len(bar)))
    ax.set_yticklabels(bar["label"], fontsize=11)
    ax.set_xlabel(
        f"Mean NES across protocols  (left = Shared Down, right = Shared Up vs {primary})",
        fontsize=13,
    )
    ax.set_title(
        f"{cell_type.replace('_', ' ')}: shared GSEA programs vs {primary} (NES)",
        fontsize=15,
    )
    ax.legend(
        handles=[
            Patch(facecolor=UP, label="Shared Up NES>0 (org>primary)"),
            Patch(facecolor=DN, label="Shared Down NES<0 (org<primary)"),
            Patch(facecolor="#EF9A9A", label=f"n.s. Up (FDR>{FDR_GSEA} in <2 protocols)"),
            Patch(facecolor="#90CAF9", label=f"n.s. Down (FDR>{FDR_GSEA} in <2 protocols)"),
        ],
        frameon=False,
        fontsize=10,
        loc="upper left",
        bbox_to_anchor=(1.02, 1.0),
        borderaxespad=0.0,
    )
    ax.spines[["top", "right"]].set_visible(False)
    fig.subplots_adjust(right=0.72)
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.3)
    plt.close(fig)

    # Side table (does not overwrite ORA outputs)
    out_csv = out_png.with_suffix(".csv")
    bar.assign(
        **{p: nes.loc[bar["term"], p].to_numpy(float) for p in cols},
        **{f"FDR_{p}": fdr.loc[bar["term"], p].to_numpy(float) for p in cols},
    ).to_csv(out_csv, index=False)
    return True


def plot_podocyte_protocol_pathways(kid: pd.DataFrame, primary: str, out_png: Path) -> None:
    """Podocyte-focused kidney ORA across Shared + per-protocol gene sets."""
    d = kid[
        (kid["primary"] == primary)
        & (kid["cell_type"] == "Podocytes")
        & (kid["pval"] < P_THRESH)
    ].copy()
    if d.empty:
        return
    d["nlp"] = -np.log10(np.clip(d["pval"], 1e-300, 1))
    # Prefer Shared + Protocol_Up/Down + protocol-specific
    keep_sets = {
        "Shared_Up_3of3",
        "Shared_Down_3of3",
        "Protocol_Up",
        "Protocol_Down",
        "Protocol_specific_1of3",
    }
    d = d[d["gene_set"].isin(keep_sets)]
    if d.empty:
        return
    term_rank = (
        d.groupby("term")["nlp"].max().sort_values(ascending=False).head(20).index.tolist()
    )
    d = d[d["term"].isin(term_rank)].copy()
    d["x"] = d.apply(
        lambda r: (
            "Shared Up"
            if r["gene_set"] == "Shared_Up_3of3"
            else "Shared Down"
            if r["gene_set"] == "Shared_Down_3of3"
            else f"{r['protocol']} Up"
            if r["gene_set"] == "Protocol_Up"
            else f"{r['protocol']} Down"
            if r["gene_set"] == "Protocol_Down"
            else f"{r['protocol']} unique"
        ),
        axis=1,
    )
    piv = d.groupby(["term", "x"])["nlp"].max().unstack("x").fillna(0)
    # order columns
    col_order = [c for c in ["Shared Up", "Shared Down"] if c in piv.columns]
    for proto in PROTOCOLS_3:
        for suffix in [" Up", " Down", " unique"]:
            c = f"{proto}{suffix}"
            if c in piv.columns:
                col_order.append(c)
    piv = piv.reindex(index=term_rank, columns=col_order)
    fig, ax = plt.subplots(figsize=(max(10, 1.3 * len(col_order) + 4), max(5.5, 0.35 * len(piv) + 1.5)))
    sns.heatmap(piv, cmap="YlOrRd", ax=ax, linewidths=0.25, cbar_kws={"label": "−log10(p)"})
    ax.set_yticklabels([clean_term(t, 55) for t in piv.index], fontsize=10, rotation=0)
    ax.set_xticklabels(piv.columns, fontsize=10, rotation=45, ha="right")
    ax.set_title(f"Podocytes kidney pathways vs {primary}", fontsize=15)
    ax.set_xlabel("")
    ax.set_ylabel("")
    fig.tight_layout()
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_protocol_driver_heatmap(kid: pd.DataFrame, primary: str, out_png: Path) -> None:
    """Protocol-specific kidney pathways: which protocol uniquely differs from primary."""
    d = kid[
        (kid["primary"] == primary)
        & (kid["gene_set"] == "Protocol_specific_1of3")
        & (kid["pval"] < P_THRESH)
    ].copy()
    if d.empty:
        return
    d["nlp"] = -np.log10(np.clip(d["pval"], 1e-300, 1))
    piv = d.groupby(["term", "protocol"])["nlp"].max().unstack("protocol")
    piv = piv.reindex(columns=PROTOCOLS_3)
    score = piv.max(axis=1).sort_values(ascending=False)
    piv = piv.loc[score.head(30).index].fillna(0)
    fig, ax = plt.subplots(figsize=(8, max(5.5, 0.34 * len(piv) + 1.5)))
    sns.heatmap(piv, cmap="YlOrRd", ax=ax, linewidths=0.25, cbar_kws={"label": "−log10(p)"})
    ax.set_yticklabels([clean_term(t, 55) for t in piv.index], fontsize=10, rotation=0)
    ax.set_title(
        f"Protocol-specific kidney pathways vs {primary}\n(unique organoid–primary deviations)",
        fontsize=14,
    )
    ax.set_xlabel("")
    fig.tight_layout()
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)


PAIRWISE_PROTOCOLS = [
    ("Morizane vs Takasato", "Morizane", "Takasato"),
    ("Morizane vs Freedman", "Morizane", "Freedman"),
    ("Takasato vs Freedman", "Takasato", "Freedman"),
]


def _keep_kidney_term(
    term: str,
    cell_type: str | None,
    ontology: set[str],
    ontology_transport: set[str],
) -> bool:
    if is_kidney(term, ontology):
        return True
    return cell_type == "Proximal_tubule" and is_transport(term, ontology_transport)


def _protocol_nes_kidney(
    gsea: pd.DataFrame,
    primary: str,
    cell_type: str,
    protocol: str,
    ontology: set[str],
    ontology_transport: set[str],
) -> tuple[pd.Series, pd.Series]:
    """NES and FDR per kidney term for one protocol vs primary (GSEA prerank)."""
    sub = gsea[
        (gsea["primary"] == primary)
        & (gsea["cell_type"] == cell_type)
        & (gsea["protocol"] == protocol)
    ].copy()
    if sub.empty:
        return pd.Series(dtype=float), pd.Series(dtype=float)
    sub = sub[
        sub["Term"].astype(str).map(
            lambda t: _keep_kidney_term(t, cell_type, ontology, ontology_transport)
        )
    ]
    if sub.empty:
        return pd.Series(dtype=float), pd.Series(dtype=float)
    # one row per term
    sub = sub.sort_values("FDR").drop_duplicates("Term", keep="first")
    return (
        sub.set_index("Term")["NES"].astype(float),
        sub.set_index("Term")["FDR"].astype(float),
    )


def plot_protocol_pairwise_kidney_heatmap(
    gsea: pd.DataFrame,
    primary: str,
    out_png: Path,
    ontology: set[str],
    ontology_transport: set[str],
    top_terms: int = 40,
    cell_type: str | None = None,
) -> bool:
    """Kidney pathways × 3 pairwise protocol contrasts using ΔNES.

    For each protocol, NES comes from preranked GSEA vs the matched primary
    (positive = organoid-up). Pairwise cell = NES_A − NES_B.
    Red = first protocol more organoid-up (or less down) than the second.
    Terms must be FDR≤0.25 in ≥1 of the two compared protocols (per cell type).
    """
    if cell_type is None:
        cts = [
            c
            for c in TARGET_CELLTYPES
            if c in set(gsea.loc[gsea["primary"] == primary, "cell_type"].astype(str))
        ]
    else:
        cts = [cell_type]

    nes_cache: dict[str, dict[str, pd.Series]] = {p: {} for p in PROTOCOLS_3}
    fdr_cache: dict[str, dict[str, pd.Series]] = {p: {} for p in PROTOCOLS_3}
    for proto in PROTOCOLS_3:
        for ct in cts:
            nes, fdr = _protocol_nes_kidney(
                gsea, primary, ct, proto, ontology, ontology_transport
            )
            nes_cache[proto][ct] = nes
            fdr_cache[proto][ct] = fdr

    col_data: dict[str, dict[str, float]] = {lab: {} for lab, _, _ in PAIRWISE_PROTOCOLS}
    all_terms: set[str] = set()
    for lab, a, b in PAIRWISE_PROTOCOLS:
        term_vals: dict[str, list[float]] = {}
        for ct in cts:
            sa, sb = nes_cache[a][ct], nes_cache[b][ct]
            fa, fb = fdr_cache[a][ct], fdr_cache[b][ct]
            for t in set(sa.index) | set(sb.index):
                # keep biologically supported contrasts only
                f_a = float(fa.get(t, np.nan))
                f_b = float(fb.get(t, np.nan))
                ok = (np.isfinite(f_a) and f_a <= FDR_GSEA) or (
                    np.isfinite(f_b) and f_b <= FDR_GSEA
                )
                if not ok:
                    continue
                diff = float(sa.get(t, 0.0) - sb.get(t, 0.0))
                if diff == 0.0:
                    continue
                term_vals.setdefault(t, []).append(diff)
        for t, vals in term_vals.items():
            col_data[lab][t] = float(np.mean(vals))
            all_terms.add(t)

    if not all_terms:
        return False

    piv = pd.DataFrame(
        {lab: pd.Series(col_data[lab]) for lab, _, _ in PAIRWISE_PROTOCOLS}
    ).fillna(0.0)
    piv["score"] = piv.abs().max(axis=1)
    piv = piv.sort_values("score", ascending=False).head(top_terms).drop(columns=["score"])
    if piv.empty or (piv.abs().to_numpy() == 0).all():
        return False

    vmax = float(np.nanmax(np.abs(piv.to_numpy(dtype=float))))
    vmax = max(vmax, 1.0)
    if cell_type is None:
        title = f"Protocol contrasts vs {primary} (ΔNES, mean across cell types)"
    else:
        title = f"{cell_type.replace('_', ' ')}: protocol contrasts vs {primary} (ΔNES)"
    fig, ax = plt.subplots(figsize=(9.5, max(6.5, 0.30 * len(piv) + 2.2)))
    sns.heatmap(
        piv,
        cmap="RdBu_r",
        center=0,
        vmin=-vmax,
        vmax=vmax,
        ax=ax,
        linewidths=0.3,
        cbar_kws={"label": "ΔNES\n(red = 1st protocol higher)"},
    )
    ax.set_yticklabels([clean_term(t, 58) for t in piv.index], fontsize=10, rotation=0)
    ax.set_xticklabels(list(piv.columns), fontsize=11, rotation=25, ha="right")
    ax.set_title(title, fontsize=14)
    ax.set_xlabel("")
    ax.set_ylabel("")
    fig.subplots_adjust(right=0.88)
    fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.3)
    plt.close(fig)
    piv.to_csv(out_png.with_suffix(".csv"))
    return True


def _cleanup_old_pairwise_figures(fig_dir: Path, primary: str) -> None:
    """Remove obsolete per-cell-type / per-contrast pairwise heatmaps."""
    patterns = [
        f"{primary}__*__*_vs_*_kidney_heatmap.png",
        f"{primary}__*__*_vs_*_kidney_heatmap.csv",
        f"{primary}__*_vs_*_kidney_diff_overview.png",
        f"{primary}__*_vs_*_kidney_diff_overview.csv",
        f"{primary}__*_vs_primary_kidney_heatmap.png",
        f"{primary}__*_vs_primary_kidney_heatmap.csv",
    ]
    for pat in patterns:
        for p in fig_dir.glob(pat):
            # keep the new combined file if name collides (it won't)
            p.unlink(missing_ok=True)


def write_insight(kid: pd.DataFrame, gsea_kid: pd.DataFrame | None) -> None:
    lines = [
        "# Kidney pathways — protocol differences vs primary",
        "",
        "How each protocol's organoid transcriptome differs from",
        "adult/fetal primary, then which kidney programs are shared vs protocol-specific.",
        "",
    ]
    for primary in PRIMARIES:
        sub = kid[(kid["primary"] == primary) & (kid["pval"] < P_THRESH)]
        lines.append(f"## vs {primary}")
        lines.append("")
        n_shared = int(sub["gene_set"].isin(["Shared_Up_3of3", "Shared_Down_3of3"]).sum())
        n_spec = int((sub["gene_set"] == "Protocol_specific_1of3").sum())
        lines.append(f"- Kidney ORA hits (p<0.05): shared={n_shared}, protocol-specific={n_spec}")
        for proto in PROTOCOLS_3:
            n = int(((sub["gene_set"] == "Protocol_specific_1of3") & (sub["protocol"] == proto)).sum())
            lines.append(f"  - {proto}-specific: {n}")
        lines.append("")
        top = sub.sort_values("pval").head(25)[
            ["cell_type", "gene_set", "protocol", "library", "term", "pval", "fdr"]
        ]
        lines.append("```")
        lines.append(top.to_string(index=False))
        lines.append("```")
        lines.append("")
    if gsea_kid is not None and not gsea_kid.empty:
        lines.append("## Kidney-filtered GSEA (FDR≤0.25)")
        lines.append("")
        cols = [c for c in ["primary", "cell_type", "protocol", "Term", "NES", "FDR"] if c in gsea_kid.columns]
        lines.append("```")
        lines.append(gsea_kid.sort_values("FDR").head(30)[cols].to_string(index=False))
        lines.append("```")
        lines.append("")
    (DIRS["tab_kidney"] / "00_kidney_insight.md").write_text("\n".join(lines))


def main() -> None:
    ensure_dirs()
    ora_path = DIRS["tab_ora"] / "ora_all.csv"
    if not ora_path.exists():
        raise SystemExit(f"Missing {ora_path}; run 02_pathway_ora.py first")
    ora = pd.read_csv(ora_path)
    ontology = kidney_go_ids(PATHS["go_obo"])
    ontology_transport = transport_go_ids(PATHS["go_obo"])
    print(f"Kidney GO IDs: {len(ontology)}; transport GO IDs (PT-only): {len(ontology_transport)}", flush=True)

    # Core kidney table (no broad transport) for non-PT plots / insight
    kid = select_kidney_rows(ora, ontology, ontology_transport, cell_type=None)
    kid.to_csv(DIRS["tab_kidney"] / "ora_kidney_filtered.csv", index=False)
    # PT-augmented table for reference
    kid_pt = select_kidney_rows(ora, ontology, ontology_transport, cell_type="Proximal_tubule")
    kid_pt.to_csv(DIRS["tab_kidney"] / "ora_kidney_filtered_PT_with_transport.csv", index=False)
    print(f"Kidney-filtered ORA: {len(kid)} / {len(ora)} (PT+transport rows: {len(kid_pt)})", flush=True)

    for primary in PRIMARIES:
        present_cts = set(ora.loc[ora["primary"] == primary, "cell_type"].astype(str).unique())
        counts = (
            kid[
                (kid["primary"] == primary)
                & (kid["gene_set"].isin(["Shared_Up_3of3", "Shared_Down_3of3"]))
                & (kid["pval"] < P_THRESH)
            ]
            .groupby("cell_type")
            .size()
            .sort_values(ascending=False)
        )
        focus = list(counts.index)
        has_podo = "Podocytes" in present_cts
        if has_podo and "Podocytes" not in focus:
            focus = ["Podocytes"] + focus
        elif "Podocytes" in focus:
            focus = ["Podocytes"] + [c for c in focus if c != "Podocytes"]
        if "Proximal_tubule" in present_cts and "Proximal_tubule" not in focus:
            focus = ["Proximal_tubule"] + focus
        elif "Proximal_tubule" in focus:
            focus = ["Proximal_tubule"] + [c for c in focus if c != "Proximal_tubule"]
        focus = focus[:7]

        for ct in focus:
            plot_shared_diverging(
                ora,
                primary,
                ct,
                DIRS["fig_kidney"] / f"{primary}__{ct}_shared_kidney_diverging.png",
                ontology,
                ontology_transport,
            )
            print(f"  wrote shared kidney panel {primary}/{ct}", flush=True)

        if has_podo:
            plot_podocyte_protocol_pathways(
                kid, primary, DIRS["fig_kidney"] / f"{primary}__Podocytes_protocol_kidney_ora.png"
            )
        plot_protocol_driver_heatmap(
            kid, primary, DIRS["fig_kidney"] / f"{primary}_protocol_specific_kidney_heatmap.png"
        )

        for ct in ["Proximal_tubule", "Distal_tubule", "S1", "S2"]:
            old = DIRS["fig_kidney"] / f"{primary}__{ct}_transport_diverging.png"
            if old.exists():
                old.unlink()

    gsea_kid = None
    gsea = None
    gsea_path = DIRS["tab_gsea"] / "gsea_all.csv"
    if gsea_path.exists():
        gsea = pd.read_csv(gsea_path)
        if "Term" in gsea.columns:
            mask = gsea["Term"].astype(str).map(lambda t: is_kidney(t, ontology))
            gsea_kid = gsea.loc[mask & (gsea["FDR"] <= FDR_GSEA)].copy()
            gsea_kid.to_csv(DIRS["tab_kidney"] / "gsea_kidney_filtered.csv", index=False)

    # Pairwise-protocol kidney heatmaps (ΔNES): all CTs + Podocytes + PT
    if gsea is not None and "Term" in gsea.columns:
        for primary in PRIMARIES:
            present_cts = set(
                gsea.loc[gsea["primary"] == primary, "cell_type"].astype(str).unique()
            )
            _cleanup_old_pairwise_figures(DIRS["fig_kidney"], primary)
            for ct_opt, tag in [
                (None, "all"),
                ("Podocytes", "Podocytes"),
                ("Proximal_tubule", "Proximal_tubule"),
            ]:
                if ct_opt is not None and ct_opt not in present_cts:
                    continue
                fname = (
                    f"{primary}_protocol_pairwise_kidney_heatmap.png"
                    if ct_opt is None
                    else f"{primary}__{tag}_protocol_pairwise_kidney_heatmap.png"
                )
                out_pw = DIRS["fig_kidney"] / fname
                if plot_protocol_pairwise_kidney_heatmap(
                    gsea, primary, out_pw, ontology, ontology_transport, cell_type=ct_opt
                ):
                    print(f"  wrote pairwise heatmap {out_pw.name}", flush=True)

    write_insight(kid, gsea_kid)
    print("Kidney vs-primary pathway summary done.", flush=True)


if __name__ == "__main__":
    main()
