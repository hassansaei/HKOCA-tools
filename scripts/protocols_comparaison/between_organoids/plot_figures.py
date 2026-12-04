#!/usr/bin/env python
"""Between-organoid figures from tables/ → figures/."""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Ellipse

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "_lib"))
sys.path.insert(0, str(HERE / "_lib" / "vendor"))

import journal_style  # noqa: E402
from lib_config import (  # noqa: E402
    DIRS,
    PROTOCOLS_3,
    apply_fig_style,
    ensure_dirs,
)
from protocol_colors import protocol_color, protocol_color_map  # noqa: E402
import _orig_composition as comp  # noqa: E402
import _orig_deg as deg  # noqa: E402

journal_style.apply()
apply_fig_style()

PROTOCOL_LABEL = {
    "Morizane_modified": "Morizane modified",
    "Morizane": "Morizane",
    "Takasato": "Takasato",
    "Takasato_modified": "Takasato modified",
    "Freedman": "Freedman",
    "Garreta_suspension": "Garreta suspension",
    "Low": "Low",
    "Hybrid_Takasato_Morizane": "Hybrid Takasato Morizane",
    "Hybrid_Takasato_Uchimura": "Hybrid Takasato Uchimura",
    "Vanslambrouck_2022": "Vanslambrouck 2022",
    "Uchimura": "Uchimura",
}


def _pretty_proto(p: str) -> str:
    return PROTOCOL_LABEL.get(str(p), str(p).replace("_", " "))


def plot_balance() -> None:
    csv = DIRS["tab_balance"] / "stroma_vs_nephron_by_dataset_protocol.csv"
    ell_path = DIRS["tab_balance"] / "stroma_vs_nephron_domain_ellipses.csv"
    if not csv.exists():
        raise SystemExit(f"Missing {csv}; run run_analysis.py first")
    df = pd.read_csv(csv)
    ell = pd.read_csv(ell_path) if ell_path.exists() else pd.DataFrame()

    fig, ax = plt.subplots(figsize=(12.5, 9.0), dpi=300)

    domain_handles = []
    for _, r in ell.iterrows():
        ax.add_patch(
            Ellipse(
                xy=(float(r["cx"]), float(r["cy"])),
                width=float(r["width"]),
                height=float(r["height"]),
                angle=float(r["angle"]),
                facecolor=str(r["color"]),
                edgecolor=str(r["color"]),
                linewidth=2.2,
                alpha=0.14,
                zorder=1,
            )
        )
        ax.add_patch(
            Ellipse(
                xy=(float(r["cx"]), float(r["cy"])),
                width=float(r["width"]),
                height=float(r["height"]),
                angle=float(r["angle"]),
                facecolor="none",
                edgecolor=str(r["color"]),
                linewidth=2.5,
                alpha=0.85,
                zorder=2,
            )
        )
        domain_handles.append(
            mpatches.Patch(
                facecolor=str(r["color"]),
                edgecolor=str(r["color"]),
                alpha=0.35,
                label=f"{r['name']} domain",
            )
        )

    protocols = sorted(df["Protocol"].astype(str).unique())
    cmap = protocol_color_map(protocols)
    point_handles = []
    for proto in protocols:
        g = df[df["Protocol"] == proto]
        h = ax.scatter(
            g["Nephron_pct"],
            g["Stromal_pct"],
            s=220,
            color=cmap.get(proto, protocol_color(proto)),
            edgecolors="white",
            linewidths=0.8,
            alpha=0.95,
            zorder=4,
            label=_pretty_proto(proto),
        )
        point_handles.append(h)

    ax.set_xlabel("Nephron proportion (%)", fontsize=18)
    ax.set_ylabel("Stromal proportion (%)", fontsize=18)
    ax.set_title("Nephron versus stromal proportions", fontsize=20, pad=14)
    ax.set_xlim(-2, 102)
    ax.set_ylim(-2, 102)
    ax.grid(True, linestyle=":", alpha=0.45, zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(labelsize=14)

    leg1 = ax.legend(
        handles=point_handles,
        title="Differentiation protocol",
        title_fontsize=13,
        fontsize=12,
        loc="upper left",
        bbox_to_anchor=(1.02, 1.0),
        frameon=True,
        edgecolor="#CCCCCC",
    )
    ax.add_artist(leg1)
    if domain_handles:
        ax.legend(
            handles=domain_handles,
            title="Protocol domains",
            title_fontsize=13,
            fontsize=12,
            loc="upper left",
            bbox_to_anchor=(1.02, 0.42),
            frameon=True,
            edgecolor="#CCCCCC",
        )

    journal_style.demote_bold_text_artists(fig)
    out = DIRS["fig_balance"] / "stroma_vs_nephron_by_dataset_protocol.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Wrote {out}", flush=True)


def plot_mean_stacked_with_pct(frac: pd.DataFrame, out_png: Path) -> None:
    mean_f = (
        frac.groupby(["protocol", "Level_2"], observed=True)["fraction"]
        .mean()
        .reset_index()
    )
    mat = mean_f.pivot(index="protocol", columns="Level_2", values="fraction").reindex(
        PROTOCOLS_3
    ).fillna(0.0)
    order = mat.mean(axis=0).sort_values(ascending=False).index.tolist()
    mat = mat[order]

    fig, ax = plt.subplots(figsize=(10, 5.5))
    bottom = np.zeros(len(PROTOCOLS_3))
    cmap = plt.cm.tab20(np.linspace(0, 1, len(order)))
    x = np.arange(len(PROTOCOLS_3))
    for i, ct in enumerate(order):
        vals = mat[ct].to_numpy(dtype=float)
        ax.bar(x, vals, bottom=bottom, label=ct.replace("_", " "), color=cmap[i], width=0.65)
        for j, v in enumerate(vals):
            if v > 0.10:
                ax.text(
                    x[j],
                    bottom[j] + v / 2.0,
                    f"{100.0 * v:.0f}%",
                    ha="center",
                    va="center",
                    fontsize=10,
                    color="white" if v > 0.18 else "#111111",
                )
        bottom += vals
    ax.set_xticks(x)
    ax.set_xticklabels(PROTOCOLS_3, fontsize=12)
    ax.set_ylabel("Mean cell-type fraction", fontsize=14)
    ax.set_xlabel("Protocol", fontsize=14)
    ax.set_title("Organoid Level_2 composition by protocol", fontsize=16)
    ax.set_ylim(0, 1.02)
    ax.legend(
        loc="center left",
        bbox_to_anchor=(1.02, 0.5),
        fontsize=10,
        frameon=False,
        ncol=1,
    )
    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {out_png}", flush=True)


def plot_composition() -> None:
    frac = pd.read_csv(DIRS["tab_comp"] / "sample_level2_fractions.csv")
    tests = pd.read_csv(DIRS["tab_comp"] / "anova_composition_by_level2.csv")
    elig_path = DIRS["tab_comp"] / "eligible_sample_level2_fractions.csv"
    elig = pd.read_csv(elig_path) if elig_path.exists() else comp.eligible_fractions(
        frac, comp.MIN_CELLS_PER_TYPE
    )
    plot_mean_stacked_with_pct(
        frac, DIRS["fig_comp"] / "mean_composition_stacked_by_protocol.png"
    )
    comp.plot_fraction_boxplots(
        elig, tests, DIRS["fig_comp"] / "fraction_boxplots_by_protocol.png"
    )
    print(f"Wrote {DIRS['fig_comp'] / 'fraction_boxplots_by_protocol.png'}", flush=True)


def plot_deg() -> None:
    summary = pd.read_csv(DIRS["tab_deg"] / "deg_pairwise_summary.csv")
    deg.plot_deg_counts(summary, DIRS["fig_deg"] / "deg_counts_by_celltype_contrast.png")
    print(f"Wrote DEG figures under {DIRS['fig_deg']}", flush=True)


def main() -> None:
    ensure_dirs()
    plot_balance()
    plot_composition()
    plot_deg()
    print("Figures done → figures/", flush=True)


if __name__ == "__main__":
    main()
