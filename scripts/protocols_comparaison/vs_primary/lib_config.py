"""Paths and constants for clean/vs_primary."""
from __future__ import annotations

from pathlib import Path

WORKSPACE = Path("/data-master/pure-workspace/labss/hmami/atlas_shortcut_new_start")
CLEAN_ROOT = WORKSPACE / "protocol_comparison_hnoca_style" / "clean" / "vs_primary"
VS_PRIMARY = WORKSPACE / "protocol_comparison_hnoca_style" / "vs_primary"

PATHS = {
    "gsea_all": VS_PRIMARY / "tables/gsea/gsea_all.csv",
    "go_obo": WORKSPACE
    / "organoid_vs_primary_atlas/02_differential_expression/pathways/tables/go-basic.obo",
}

DIRS = {
    # Backward-compatible aliases → kidney scope
    "fig_pairwise": CLEAN_ROOT / "figures/pairwise_l2_kidney",
    "tab_pairwise": CLEAN_ROOT / "tables/pairwise_l2_kidney",
    "fig_pairwise_kidney": CLEAN_ROOT / "figures/pairwise_l2_kidney",
    "tab_pairwise_kidney": CLEAN_ROOT / "tables/pairwise_l2_kidney",
    "fig_pairwise_all": CLEAN_ROOT / "figures/pairwise_l2_all",
    "tab_pairwise_all": CLEAN_ROOT / "tables/pairwise_l2_all",
    "tab_docs": CLEAN_ROOT / "tables",
    "logs": CLEAN_ROOT / "logs",
}

PRIMARIES = ["adult", "fetal"]
PROTOCOLS_3 = ["Morizane", "Takasato", "Freedman"]
TARGET_CELLTYPES = [
    "Podocytes",
    "Proximal_tubule",
    "Distal_tubule",
    "PEC-like",
    "Nephron_progenitor_cells",
    "Proliferative_stroma",
    "Proliferative_nephron",
    "S1",
    "S2",
]
DOTPLOT_ORDER_L2 = [
    "Nephron_progenitor_cells",
    "Podocytes",
    "Proximal_tubule",
    "PEC-like",
    "Distal_tubule",
    "LOH",
    "Proliferative_nephron",
    "Proliferative_stroma",
    "S1",
    "S2",
    "S3",
    "Collecting_duct",
    "Endothelial_cells",
    "Muscle_progenitor_cells",
    "Endodermal_cells",
    "Neural_progenitor_cells",
    "Glial_cells",
    "Off_target_cells",
    "undifferentiated_pluripotent_cells",
]

FIG_RC = {
    "font.size": 14,
    "axes.titlesize": 16,
    "axes.labelsize": 14,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12,
    "legend.fontsize": 12,
    "legend.title_fontsize": 13,
    "figure.titlesize": 18,
    "font.weight": "normal",
    "axes.titleweight": "normal",
    "axes.labelweight": "normal",
}


def ensure_dirs() -> None:
    for d in DIRS.values():
        d.mkdir(parents=True, exist_ok=True)


def apply_fig_style() -> None:
    import matplotlib.pyplot as plt

    plt.rcParams.update(FIG_RC)
