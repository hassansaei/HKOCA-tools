"""Paths and constants for clean/between_organoids."""
from __future__ import annotations

import shutil
from pathlib import Path

import h5py
import numpy as np

WORKSPACE = Path("/data-master/pure-workspace/labss/hmami/atlas_shortcut_new_start")
CLEAN_ROOT = WORKSPACE / "protocol_comparison_hnoca_style" / "clean" / "between_organoids"

PATHS = {
    "organoid_counts": WORKSPACE
    / "organoid_on_primary_projection/02_query/organoid_counts_shared.h5ad",
    "annotated": WORKSPACE / "panels-reannotated" / "objects" / "annotated_reannotated.h5ad",
    "metadata_csv": WORKSPACE / "metadata.csv.bak_datasetid_20261117_122912",
    "pb_root": WORKSPACE / "organoid_vs_primary_hnoca_style/tables/pseudobulk",
}

DIRS = {
    "fig_balance": CLEAN_ROOT / "figures/balance",
    "tab_balance": CLEAN_ROOT / "tables/balance",
    "fig_comp": CLEAN_ROOT / "figures/composition",
    "tab_comp": CLEAN_ROOT / "tables/composition",
    "fig_deg": CLEAN_ROOT / "figures/deg",
    "tab_deg": CLEAN_ROOT / "tables/deg",
    "logs": CLEAN_ROOT / "logs",
}

PROTOCOLS_3 = ["Morizane", "Takasato", "Freedman"]
PROTOCOL_COLORS = {
    "Morizane": "#0072B2",
    "Takasato": "#D55E00",
    "Freedman": "#009E73",
}
PAIRWISE = [
    ("Morizane_vs_Takasato", "Morizane", "Takasato"),
    ("Morizane_vs_Freedman", "Morizane", "Freedman"),
    ("Takasato_vs_Freedman", "Takasato", "Freedman"),
]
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
MIN_CELLS_PB = 10
MIN_COUNTS_PB = 1000
MIN_REPLICATES = 3
DEG_FDR = 0.05
DEG_LFC = 0.25

_RSCRIPT = shutil.which("Rscript")
if _RSCRIPT is None:
    cand = Path("/data-master/pure-workspace/hmami/conda_envs/atlas/bin/Rscript")
    RSCRIPT = cand if cand.exists() else Path("Rscript")
else:
    RSCRIPT = Path(_RSCRIPT)
EDGER_R = Path(__file__).resolve().parent / "_lib" / "r" / "edger_qlf_two_groups.R"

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


def merge_protocol(proto: str) -> str:
    p = str(proto).strip()
    if p in ("Morizane", "Morizane_modified"):
        return "Morizane"
    if p in ("Takasato", "Takasato_modified"):
        return "Takasato"
    if p == "Freedman":
        return "Freedman"
    return "Other"


def _dec(x) -> str:
    if isinstance(x, (bytes, np.bytes_)):
        return x.decode()
    return str(x)


def read_h5_obs_col(f: h5py.File, key: str) -> np.ndarray:
    g = f["obs"]
    if key in g and isinstance(g[key], h5py.Dataset):
        return np.array([_dec(x) for x in g[key][:]])
    if key in g and "categories" in g[key] and "codes" in g[key]:
        cats = np.array([_dec(x) for x in g[key]["categories"][:]])
        codes = g[key]["codes"][:]
        return cats[codes.astype(int)]
    raise KeyError(key)
