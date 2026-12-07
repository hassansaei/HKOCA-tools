#!/usr/bin/env python
"""Pairwise protocol DEG on organoid pseudobulks (edgeR QLF)."""
from __future__ import annotations

import json
import subprocess
import sys
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lib_config import (  # noqa: E402
    DEG_FDR,
    DEG_LFC,
    DIRS,
    EDGER_R,
    MIN_CELLS_PB,
    MIN_COUNTS_PB,
    MIN_REPLICATES,
    PAIRWISE,
    PATHS,
    PROTOCOLS_3,
    RSCRIPT,
    TARGET_CELLTYPES,
    apply_fig_style,
    ensure_dirs,
    merge_protocol,
)

apply_fig_style()


def load_organoid_pb(cell_type: str) -> tuple[pd.DataFrame, pd.DataFrame] | tuple[None, None]:
    d = PATHS["pb_root"] / cell_type
    cpath = d / "organoid_counts.tsv"
    mpath = d / "organoid_meta.tsv"
    if not cpath.exists() or not mpath.exists():
        return None, None
    counts = pd.read_csv(cpath, sep="\t", index_col=0)
    meta = pd.read_csv(mpath, sep="\t")
    meta["sample"] = meta["sample"].astype(str)
    shared = [s for s in meta["sample"] if s in counts.columns]
    counts = counts[shared]
    meta = meta.set_index("sample").loc[shared].reset_index()
    meta["protocol"] = meta["diff_protocol"].map(merge_protocol)
    meta["age_val"] = pd.to_numeric(meta.get("age_days"), errors="coerce")
    return counts, meta


def filter_qc(meta: pd.DataFrame) -> pd.DataFrame:
    m = meta.copy()
    m = m[m["protocol"].isin(PROTOCOLS_3)]
    m = m[m["n_cells"] >= MIN_CELLS_PB]
    m = m[m["total_counts"] >= MIN_COUNTS_PB]
    return m


def run_edger(counts: pd.DataFrame, meta: pd.DataFrame, outdir: Path) -> dict:
    outdir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="proto_deg_") as td:
        td = Path(td)
        cpath = td / "counts.tsv"
        mpath = td / "meta.tsv"
        counts.to_csv(cpath, sep="\t")
        meta_out = meta[["sample", "group", "age_val", "n_cells", "med_genes"]].copy()
        meta_out.to_csv(mpath, sep="\t", index=False)
        cmd = [
            str(RSCRIPT),
            str(EDGER_R),
            str(cpath),
            str(mpath),
            str(outdir),
            str(DEG_LFC),
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        (outdir / "edger_stdout.txt").write_text(proc.stdout or "")
        (outdir / "edger_stderr.txt").write_text(proc.stderr or "")
        if proc.returncode != 0:
            raise RuntimeError(
                f"edgeR failed (rc={proc.returncode}):\n{proc.stderr[-2000:]}"
            )
    design = json.loads((outdir / "design.json").read_text())
    return design


def plot_deg_counts(summary: pd.DataFrame, out_png: Path) -> None:
    if summary.empty:
        return
    cts = summary["cell_type"].unique().tolist()
    contrasts = [c for c, _, _ in PAIRWISE]
    x = np.arange(len(cts))
    width = 0.25
    fig, ax = plt.subplots(figsize=(max(10, 1.1 * len(cts)), 5.5))
    for i, contrast in enumerate(contrasts):
        sub = summary[summary["contrast"] == contrast].set_index("cell_type")
        ups = [int(sub.loc[ct, "n_sig_up"]) if ct in sub.index else 0 for ct in cts]
        dns = [int(sub.loc[ct, "n_sig_down"]) if ct in sub.index else 0 for ct in cts]
        tot = [u + d for u, d in zip(ups, dns)]
        ax.bar(x + (i - 1) * width, tot, width=width, label=contrast.replace("_", " "))
    ax.set_xticks(x)
    ax.set_xticklabels([c.replace("_", "\n") for c in cts], fontsize=11)
    ax.set_ylabel(f"Significant DEGs (|logFC|>{DEG_LFC}, FDR<{DEG_FDR})", fontsize=14)
    ax.set_title("Pairwise protocol DEGs (organoid-only)", fontsize=16)
    ax.legend(frameon=False, fontsize=11)
    fig.tight_layout()
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)

    fig2, axes = plt.subplots(1, 3, figsize=(15.5, max(4.5, 0.45 * len(cts) + 1.8)), sharey=True)
    for ax, contrast in zip(axes, contrasts):
        sub = summary[summary["contrast"] == contrast].set_index("cell_type")
        ups = np.array([int(sub.loc[ct, "n_sig_up"]) if ct in sub.index else 0 for ct in cts])
        dns = np.array([int(sub.loc[ct, "n_sig_down"]) if ct in sub.index else 0 for ct in cts])
        y = np.arange(len(cts))
        ax.barh(y, ups, color="#D62728", label="Up in first", height=0.35)
        ax.barh(y - 0.35, -dns, color="#1F77B4", label="Up in second", height=0.35)
        ax.axvline(0, color="black", lw=0.8)
        ax.set_title(contrast.replace("_", " "), fontsize=13)
        ax.set_xlabel("DEGs", fontsize=12)
        ax.set_xlim(-400, 400)
        ax.set_xticks([-400, -200, 0, 200, 400])
        ax.set_xticklabels(["400", "200", "0", "200", "400"], fontsize=11)
    axes[0].set_yticks(np.arange(len(cts)))
    axes[0].set_yticklabels([c.replace("_", " ") for c in cts], fontsize=11)
    handles, labels = axes[0].get_legend_handles_labels()
    fig2.legend(
        handles,
        labels,
        frameon=False,
        fontsize=11,
        loc="center left",
        bbox_to_anchor=(1.01, 0.5),
        borderaxespad=0.0,
    )
    fig2.suptitle("Protocol DEGs by contrast", fontsize=15, y=1.02)
    fig2.tight_layout(rect=(0, 0, 0.88, 1))
    fig2.savefig(
        out_png.with_name("deg_up_down_by_contrast.png"),
        dpi=300,
        bbox_inches="tight",
        pad_inches=0.25,
    )
    plt.close(fig2)


def main() -> None:
    ensure_dirs()
    summary_rows = []
    top_rows = []

    for ct in TARGET_CELLTYPES:
        counts, meta = load_organoid_pb(ct)
        if counts is None:
            print(f"[skip] no pseudobulk for {ct}", flush=True)
            continue
        meta = filter_qc(meta)
        print(
            f"\n=== {ct} === samples/protocol after QC: "
            f"{meta['protocol'].value_counts().to_dict()}",
            flush=True,
        )

        for contrast, query_p, ctrl_p in PAIRWISE:
            m_q = meta[meta["protocol"] == query_p]
            m_c = meta[meta["protocol"] == ctrl_p]
            if len(m_q) < MIN_REPLICATES or len(m_c) < MIN_REPLICATES:
                print(
                    f"  {contrast}: skip (n_query={len(m_q)}, n_ctrl={len(m_c)})",
                    flush=True,
                )
                continue

            m_use = pd.concat([m_q, m_c], axis=0)
            m_use = m_use.copy()
            m_use["group"] = np.where(m_use["protocol"] == query_p, "Query", "Control")
            samples = m_use["sample"].tolist()
            c_use = counts[samples]

            outdir = DIRS["tab_deg"] / ct / contrast
            try:
                info = run_edger(c_use, m_use, outdir)
            except Exception as e:
                print(f"  {contrast}: FAILED — {e}", flush=True)
                continue

            summary_rows.append(
                {
                    "cell_type": ct,
                    "contrast": contrast,
                    "query": query_p,
                    "control": ctrl_p,
                    "n_query": info["n_query"],
                    "n_control": info["n_control"],
                    "n_genes_tested": info["n_genes_tested"],
                    "n_sig": info["n_sig"],
                    "n_sig_up": info["n_sig_up"],
                    "n_sig_down": info["n_sig_down"],
                }
            )
            print(
                f"  {contrast}: tested={info['n_genes_tested']} "
                f"sig={info['n_sig']} (up={info['n_sig_up']}, down={info['n_sig_down']})",
                flush=True,
            )

            sig_path = outdir / "deg_sig.tsv"
            if sig_path.exists():
                sig = pd.read_csv(sig_path, sep="\t")
                if len(sig):
                    top = sig.reindex(sig["logFC"].abs().sort_values(ascending=False).index).head(25)
                    top = top.copy()
                    top["cell_type"] = ct
                    top["contrast"] = contrast
                    top_rows.append(top)

    summary = pd.DataFrame(summary_rows)
    summary.to_csv(DIRS["tab_deg"] / "deg_pairwise_summary.csv", index=False)
    if top_rows:
        pd.concat(top_rows, ignore_index=True).to_csv(
            DIRS["tab_deg"] / "deg_pairwise_top25.csv", index=False
        )

    plot_deg_counts(summary, DIRS["fig_deg"] / "deg_counts_by_celltype_contrast.png")

    lines = [
        "# Protocol vs protocol DE — insight summary",
        "",
        "Organoid-only pairwise edgeR QLF among Morizane / Takasato / Freedman.",
        "Positive logFC = higher in the **first** protocol of the contrast name.",
        "",
        f"Thresholds: FDR < {DEG_FDR}, |log2FC| > {DEG_LFC}; "
        f"≥{MIN_REPLICATES} samples/side after QC.",
        "",
        "## DEG counts",
        "",
    ]
    if not summary.empty:
        lines.append("```")
        lines.append(summary.to_string(index=False))
        lines.append("```")
    else:
        lines.append("_No contrasts completed._")
    (DIRS["tab_deg"] / "00_insight_summary.md").write_text("\n".join(lines) + "\n")
    print("\nDone DE.", flush=True)


if __name__ == "__main__":
    main()
