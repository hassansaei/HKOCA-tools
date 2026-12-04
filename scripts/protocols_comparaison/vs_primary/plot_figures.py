#!/usr/bin/env python
"""Pairwise ΔNES heatmaps from tables/ """
from __future__ import annotations

import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "_lib"))

from l2_display_names import pretty_l2  # noqa: E402
from lib_config import DIRS, apply_fig_style, ensure_dirs  # noqa: E402

apply_fig_style()


def clean_term(term: str, max_len: int = 58) -> str:
    s = re.sub(r"^\[.*?\]\s*", "", str(term))
    s = re.sub(r"\s*\(GO:\d+\)$", "", s)
    return s[: max_len - 1] + "…" if len(s) > max_len else s


def plot_one(piv: pd.DataFrame, primary: str, cell_type: str, out_png: Path) -> None:
    vmax = max(float(np.nanmax(np.abs(piv.to_numpy(dtype=float)))), 1.0)
    title = f"{pretty_l2(cell_type)}: protocol contrasts vs {primary} (ΔNES)"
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
    ax.set_yticklabels([clean_term(t, 58) for t in piv.index], fontsize=12, rotation=0)
    ax.set_xticklabels(list(piv.columns), fontsize=12, rotation=25, ha="right")
    ax.set_title(title, fontsize=16)
    ax.set_xlabel("")
    ax.set_ylabel("")
    cbar = ax.collections[0].colorbar
    if cbar is not None:
        cbar.ax.tick_params(labelsize=12)
        cbar.set_label("ΔNES\n(red = 1st protocol higher)", fontsize=12)
    fig.subplots_adjust(right=0.88)
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.3)
    plt.close(fig)


def main() -> None:
    ensure_dirs()
    for p in DIRS["fig_pairwise"].glob("*.csv"):
        p.unlink()

    csvs = sorted(DIRS["tab_pairwise"].glob("*_protocol_pairwise_kidney_heatmap.csv"))
    if not csvs:
        raise SystemExit(f"No matrices in {DIRS['tab_pairwise']}; run run_analysis.py first")
    for csv in csvs:
        piv = pd.read_csv(csv, index_col=0)
        stem = csv.name.replace("_protocol_pairwise_kidney_heatmap.csv", "")
        parts = stem.split("__", 1)
        if len(parts) != 2:
            continue
        primary, cell_type = parts
        out = DIRS["fig_pairwise"] / f"{stem}_protocol_pairwise_kidney_heatmap.png"
        plot_one(piv, primary, cell_type, out)
        print(f"Wrote {out.name}", flush=True)
    print(f"Figures done → {DIRS['fig_pairwise']}", flush=True)


if __name__ == "__main__":
    main()
