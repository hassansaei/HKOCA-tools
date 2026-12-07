#!/usr/bin/env python3
"""Dataset-level nephron vs stromal balance table builders."""
from __future__ import annotations

import socket
import sys
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from anndata._io.specs import read_elem
from scipy.interpolate import splprep, splev
from scipy.spatial import ConvexHull

ROOT = Path("/data-master/pure-workspace/labss/hmami/atlas_shortcut_new_start")
sys.path.insert(0, str(Path(__file__).resolve().parent / "vendor"))
import journal_style  # noqa: E402
from protocol_colors import (  # noqa: E402
    DIFF_PROTOCOL_COLORS,
    protocol_color,
    protocol_color_map,
)

journal_style.apply()

PANEL = (
    ROOT
    / "panels-reannotated"
    / "category_04_protocol_comparison"
    / "01_protocol_balance_scatter"
)
FIG_DIR = PANEL / "figure"
TAB_DIR = PANEL / "table"
METADATA_CSV = ROOT / "metadata.csv"
ANNOTATED = ROOT / "panels-reannotated" / "objects" / "annotated_reannotated.h5ad"

FIGSIZE = (20, 14)
DOT_SIZE = 500
DPI = 300
FS_AXIS = 35
FS_TITLE = 35
FS_TICK = 35
FS_LEGEND = 25
FS_LEGEND_TITLE = 25
FS_ANNOT = 11

CLASSICAL_TAKASATO_DATASET_MARKERS = (
    "celrep_2020_108514",
    "s41467_019_13382",
    "s41563_020_00853",
    "s41592_018_0253",
    "d10_1101_505396",
    "1101_505396",
)


def _refuse_login_node() -> None:
    host = socket.gethostname().split(".")[0]
    if host == "master" or host.startswith("login"):
        raise SystemExit(
            f"Refusing atlas I/O on login host '{host}'. Run on a compute node."
        )


def _dataset_is_classical_takasato(dataset: str) -> bool:
    name = str(dataset)
    return any(m in name for m in CLASSICAL_TAKASATO_DATASET_MARKERS)


def split_takasato_for_scatter(df: pd.DataFrame) -> pd.DataFrame:
    """Label classical Takasato datasets as Takasato (vs Takasato_modified)."""
    out = df.copy()
    prot = out["Protocol"].astype(str)
    is_tm = prot.str.lower().eq("takasato_modified") | prot.str.lower().eq("takasato")
    classical = out["Dataset"].map(_dataset_is_classical_takasato)
    out.loc[is_tm & classical, "Protocol"] = "Takasato"
    out.loc[is_tm & ~classical, "Protocol"] = "Takasato_modified"
    return out


def _is_morizane_family(protocol: str) -> bool:
    p = str(protocol).lower()
    return (
        "morizane" in p
        or "hybrid_takasato_morizane" in p
        or p == "vanslambrouck_2022"
    )


def short_dataset_label(name: str) -> str:
    text = str(name).strip()
    for suffix in ("_cleaned", "_harmonized_singlets_filtered", "_annotated"):
        if text.endswith(suffix):
            text = text[: -len(suffix)]
    return text


def normalize_sample_id(sid: str) -> str:
    return str(sid).strip().replace(".", "_")


def build_dataset_balance_table() -> pd.DataFrame:
    """Nephron/stromal % per dataset_id; protocol = mode(diff_protocol)."""
    meta = pd.read_csv(METADATA_CSV)
    need = {"sample_id", "study", "dataset_id", "diff_protocol"}
    missing = need - set(meta.columns)
    if missing:
        raise KeyError(f"metadata.csv missing columns {sorted(missing)}: {METADATA_CSV}")

    meta = meta.copy()
    meta["sample_id"] = meta["sample_id"].astype(str).map(normalize_sample_id)
    meta["study"] = meta["study"].astype(str)
    meta["dataset_id"] = meta["dataset_id"].astype(str)
    meta["diff_protocol"] = meta["diff_protocol"].astype(str)

    sample_meta = (
        meta.drop_duplicates("sample_id")
        .set_index("sample_id")[["dataset_id", "study", "diff_protocol"]]
    )

    ds_rows = []
    for ds_id, g in sample_meta.groupby("dataset_id", observed=True):
        study_label = str(g["study"].mode().iat[0])
        protocol = str(g["diff_protocol"].mode().iat[0])
        ds_rows.append(
            {
                "dataset_id": str(ds_id),
                "Dataset": study_label,
                "Protocol": protocol,
                "n_samples": int(g.index.nunique()),
            }
        )
    ds_meta = pd.DataFrame(ds_rows).set_index("dataset_id")

    hybrid_mask = ds_meta["Dataset"].eq("d10_1016_j_stem_2018_10_010")
    if hybrid_mask.any():
        ds_meta.loc[hybrid_mask, "Protocol"] = "Hybrid_Takasato_Morizane"

    with h5py.File(ANNOTATED, "r") as f:
        obs = read_elem(f["obs"])[["sample_id", "Level_1"]].copy()
    obs["sample_id"] = obs["sample_id"].astype(str).map(normalize_sample_id)
    obs["Level_1"] = obs["Level_1"].astype(str)
    obs["dataset_id"] = obs["sample_id"].map(sample_meta["dataset_id"].to_dict())

    n_unmap = int(obs["dataset_id"].isna().sum())
    if n_unmap:
        print(
            f"Dropping {n_unmap:,} cells whose sample_id is not in metadata.csv dataset_id map"
        )
    obs = obs.dropna(subset=["dataset_id"]).copy()
    obs["dataset_id"] = obs["dataset_id"].astype(str)

    records: list[dict] = []
    for ds_id, g in obs.groupby("dataset_id", observed=True):
        if ds_id not in ds_meta.index:
            continue
        total = len(g)
        if total == 0:
            continue
        counts = g["Level_1"].value_counts()
        nephron = int(counts.get("Nephron", 0))
        stromal = int(counts.get("Stromal_cells", counts.get("Stromal", 0)))
        info = ds_meta.loc[ds_id]
        records.append(
            {
                "dataset_id": str(ds_id),
                "Dataset": str(info["Dataset"]),
                "Protocol": str(info["Protocol"]),
                "Nephron_pct": (nephron / total) * 100.0,
                "Stromal_pct": (stromal / total) * 100.0,
                "Total_Cells": int(total),
                "n_samples": int(info["n_samples"]),
            }
        )

    out = pd.DataFrame(records)
    out["_ds_num"] = pd.to_numeric(out["dataset_id"], errors="coerce")
    out = out.sort_values(["_ds_num", "Dataset"]).drop(columns="_ds_num").reset_index(drop=True)
    print(f"Datasets from metadata.csv: {len(ds_meta)}; plotted with cells: {len(out)}")
    return out


def draw_smooth_organic_cloud(
    ax, df: pd.DataFrame, color: str, label_text: str, pad: float = 5.0
) -> None:
    if len(df) < 3:
        print(f"SKIP cloud '{label_text}': need >=3 points, got {len(df)}")
        return
    points = df[["Nephron_pct", "Stromal_pct"]].to_numpy(dtype=float)
    hull = ConvexHull(points)
    hull_points = points[hull.vertices]
    hull_points = np.vstack([hull_points, hull_points[0]])

    cx, cy = float(np.mean(points[:, 0])), float(np.mean(points[:, 1]))
    padded_points = []
    for p in hull_points:
        vec = p - np.array([cx, cy])
        norm = float(np.linalg.norm(vec))
        padded_p = p + (vec / norm) * pad if norm > 0 else p
        padded_points.append(padded_p)
    padded_points = np.asarray(padded_points, dtype=float)

    x, y = padded_points[:, 0], padded_points[:, 1]
    tck, _ = splprep([x, y], s=0, per=True)
    u_new = np.linspace(0, 1, 200)
    smooth_x, soft_y = splev(u_new, tck)
    smooth_vertices = np.column_stack([smooth_x, soft_y])

    ax.add_patch(
        mpatches.Polygon(
            smooth_vertices,
            closed=True,
            facecolor=color,
            edgecolor=color,
            lw=1.5,
            ls="-",
            alpha=0.12,
            zorder=1,
            label=f"{label_text} Domain",
        )
    )
    ax.add_patch(
        mpatches.Polygon(
            smooth_vertices,
            closed=True,
            facecolor="none",
            edgecolor=color,
            lw=8,
            alpha=0.35,
            zorder=2,
        )
    )


def render_protocol_balance_scatter(
    df_plot: pd.DataFrame,
    out_png: Path,
    *,
    with_dataset_labels: bool = False,
) -> None:
    df_plot = split_takasato_for_scatter(df_plot)
    protocol_cmap = protocol_color_map(sorted(df_plot["Protocol"].astype(str).unique()))
    fig, ax = plt.subplots(figsize=FIGSIZE, dpi=DPI)

    takasato_core = df_plot[
        (df_plot["Protocol"].str.lower() == "takasato")
        | (df_plot["Protocol"].str.lower().str.contains("hybrid_takasato_uchimura"))
    ]
    morizane_core_filtered = df_plot[
        df_plot["Protocol"].map(_is_morizane_family)
        & (~df_plot["Dataset"].str.contains("2022_04_009"))
        & (~df_plot["Dataset"].str.contains("2021_12_010"))
    ]
    print(
        "Protocols after Takasato split:\n",
        df_plot["Protocol"].value_counts().to_string(),
    )
    print(
        f"Clouds: Takasato n={len(takasato_core)}, Morizane n={len(morizane_core_filtered)}"
    )

    cloud_takasato = DIFF_PROTOCOL_COLORS["Takasato"]
    cloud_morizane = DIFF_PROTOCOL_COLORS["Morizane_modified"]
    draw_smooth_organic_cloud(ax, takasato_core, cloud_takasato, "Classical Takasato")
    draw_smooth_organic_cloud(ax, morizane_core_filtered, cloud_morizane, "Morizane Axis Core")

    for proto, group in df_plot.groupby("Protocol"):
        ax.scatter(
            group["Nephron_pct"],
            group["Stromal_pct"],
            color=protocol_cmap.get(proto, protocol_color(proto)),
            label=proto,
            s=DOT_SIZE,
            alpha=0.95,
            edgecolors="white",
            linewidths=0.9,
            zorder=4,
        )

    if with_dataset_labels:
        from adjustText import adjust_text

        texts = []
        for _, row in df_plot.iterrows():
            texts.append(
                ax.text(
                    float(row["Nephron_pct"]),
                    float(row["Stromal_pct"]),
                    short_dataset_label(row["Dataset"]),
                    fontsize=FS_ANNOT,
                    fontweight="normal",
                    color="#111111",
                    ha="center",
                    va="center",
                    zorder=5,
                    bbox=dict(
                        boxstyle="round,pad=0.15",
                        facecolor="white",
                        edgecolor="none",
                        alpha=0.75,
                    ),
                )
            )
        adjust_text(
            texts,
            ax=ax,
            arrowprops=dict(
                arrowstyle="-", color="#555555", lw=0.7, alpha=0.8, shrinkA=4, shrinkB=4
            ),
            expand_points=(1.5, 1.7),
            force_points=(0.55, 0.75),
            force_text=(0.65, 0.85),
            lim=500,
        )

    ax.set_xlabel(
        "Nephron Lineage Proportion (%)",
        fontweight="normal",
        fontsize=FS_AXIS,
        labelpad=10,
    )
    ax.set_ylabel(
        "Stromal Lineage Proportion (%)",
        fontweight="normal",
        fontsize=FS_AXIS,
        labelpad=10,
    )
    ax.set_title(
        "Lineage Segregation: Takasato vs. Morizane Protocol Architectures",
        fontsize=FS_TITLE,
        fontweight="normal",
        pad=20,
    )
    ax.set_xlim(-3, 103)
    ax.set_ylim(-3, 103)
    ax.grid(True, linestyle=":", alpha=0.5, zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    leg = ax.legend(
        title="Diff Protocol & Domains",
        title_fontsize=FS_LEGEND_TITLE,
        loc="upper left",
        bbox_to_anchor=(1.02, 1.0),
        frameon=True,
        edgecolor="#CCCCCC",
        fontsize=FS_LEGEND,
    )
    if leg is not None and leg.get_title() is not None:
        leg.get_title().set_fontweight("normal")
    ax.tick_params(axis="both", which="major", labelsize=FS_TICK)
    journal_style.demote_bold_text_artists(fig)

    plt.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=DPI, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved figure: {out_png}")


def main() -> None:
    _refuse_login_node()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    TAB_DIR.mkdir(parents=True, exist_ok=True)

    if not ANNOTATED.exists():
        raise FileNotFoundError(ANNOTATED)
    if not METADATA_CSV.exists():
        raise FileNotFoundError(METADATA_CSV)

    df_raw = build_dataset_balance_table()
    df_plot = split_takasato_for_scatter(df_raw)
    out_csv = TAB_DIR / "Protocol_Balance_Scatter_NephronStromal_by_dataset.csv"
    df_plot.to_csv(out_csv, index=False)
    print(f"Saved table: {out_csv} (n={len(df_plot)})")
    print(
        "Protocol counts (metadata + plot-only Takasato split):\n",
        df_plot["Protocol"].value_counts().to_string(),
    )

    render_protocol_balance_scatter(
        df_plot,
        FIG_DIR / "Protocol_Balance_Scatter_CustomClouds.png",
        with_dataset_labels=False,
    )
    render_protocol_balance_scatter(
        df_plot,
        FIG_DIR / "Protocol_Balance_Scatter_CustomClouds_with_dataset_labels.png",
        with_dataset_labels=True,
    )
    print("Protocol balance scatter DONE")


if __name__ == "__main__":
    main()
