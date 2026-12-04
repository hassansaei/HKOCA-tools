"""Shared config and helpers for nephron moscot OT → CellRank DPT → figures."""
from __future__ import annotations

import os
import socket
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

WORKSPACE = Path("/data-master/pure-workspace/labss/hmami/atlas_shortcut_new_start")
CLEAN = WORKSPACE / "pseudotime_hnoca_style" / "clean"

ATLAS_H5AD = (
    WORKSPACE
    / "reannotation"
    / "scpoli_integrated_leiden_res2.0_clean_reannotated.h5ad"
)

CKPT_DIR = CLEAN / "checkpoints"
OBJ_DIR = CLEAN / "objects"
FIG_DIR = CLEAN / "figures"
TAB_DIR = CLEAN / "tables"
DRIVER_FIG = FIG_DIR / "driver_genes"
DRIVER_TAB = TAB_DIR / "driver_genes"
LOG_DIR = CLEAN / "logs"

LATENT_KEY = "X_emb"
UMAP_KEY = "X_umap_scpoli"
LEVEL1_KEY = "Level_1"
LEVEL2_KEY = "Level_2"

ROOT_LEVEL2 = "Nephron_progenitor_cells"
ROOT_AGE_MIN = 7.0
ROOT_AGE_MAX = 13.0

AGE_BINS = [-0.1, 6, 13, 20, 27, 35, 50]
AGE_BIN_LABELS = [6, 13, 20, 27, 35, 50]

MAX_PER_BIN = 10_000
MAX_ROOTS_IN_OT = 8_000
SEED = 1729
N_NEIGHBORS = 30
DPI = 300

SOLVE_KW = dict(
    epsilon=5e-2,
    tau_a=0.95,
    tau_b=0.95,
    scale_cost="mean",
    batch_size=2048,
    threshold=1e-2,
    max_iterations=2000,
)

LEVEL2_COLOR_MAP = {
    "Nephron_progenitor_cells": "#081D58",
    "Proliferative_nephron": "#00C49A",
    "Podocytes": "#225EA8",
    "Proximal_tubule": "#1D91C0",
    "PEC-like": "#146A8F",
    "LOH": "#008080",
    "Distal_tubule": "#00BFFF",
}

L2_DISPLAY = {
    "Nephron_progenitor_cells": "NPC",
    "Proliferative_nephron": "Prolif. nephron",
    "Podocytes": "Podocytes",
    "PEC-like": "PEC-like",
    "Proximal_tubule": "PT",
    "LOH": "LOH",
    "Distal_tubule": "DT",
}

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
    for p in (CKPT_DIR, OBJ_DIR, FIG_DIR, TAB_DIR, DRIVER_FIG, DRIVER_TAB, LOG_DIR):
        p.mkdir(parents=True, exist_ok=True)


def apply_fig_style() -> None:
    import matplotlib.pyplot as plt

    plt.rcParams.update(FIG_RC)
    plt.rcParams["savefig.dpi"] = DPI
    plt.rcParams["figure.dpi"] = DPI


def pretty_l2(name: str) -> str:
    s = str(name)
    return L2_DISPLAY.get(s, s.replace("_", " "))


def save_fig(fig, path: Path) -> None:
    import matplotlib.pyplot as plt

    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=DPI, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"WROTE {path}")


def refuse_login() -> None:
    host = socket.gethostname().split(".")[0].lower()
    if host in {"master", "login"} or host.startswith("login") or host.startswith("master"):
        raise SystemExit(f"Refuse on login node ({host}). Use sbatch.")


def ensure_short_tmpdir() -> None:
    """CellRank Manager() AF_UNIX sockets need a short TMPDIR (<~108 chars)."""
    job = os.environ.get("SLURM_JOB_ID", str(os.getpid()))
    short = f"/tmp/pt_{os.environ.get('USER', 'hmami')}_{job}"
    os.makedirs(short, exist_ok=True)
    os.environ["TMPDIR"] = short
    os.environ["TEMP"] = short
    os.environ["TMP"] = short
    tempfile.tempdir = short
    print(f"TMPDIR={short} (len={len(short)})")


def age_days_from_series(series: pd.Series) -> pd.Series:
    num = series.astype(str).str.extract(r"(\d+)", expand=False)
    return pd.to_numeric(num, errors="coerce")


def assign_binned_ages(age_days: pd.Series) -> pd.Series:
    binned = pd.cut(
        age_days.astype(float),
        bins=AGE_BINS,
        labels=AGE_BIN_LABELS,
    )
    return pd.to_numeric(binned, errors="coerce")


def is_root_mask(obs: pd.DataFrame) -> np.ndarray:
    ages = obs["Age_days"].to_numpy(dtype=float)
    return (
        obs[LEVEL2_KEY].astype(str).eq(ROOT_LEVEL2).to_numpy()
        & np.isfinite(ages)
        & (ages >= ROOT_AGE_MIN)
        & (ages <= ROOT_AGE_MAX)
    )


def prepare_obs(adata) -> None:
    if "Age_days" not in adata.obs.columns:
        if "Age" not in adata.obs.columns:
            raise SystemExit("Need obs['Age'] or obs['Age_days']")
        adata.obs["Age_days"] = age_days_from_series(adata.obs["Age"])
    adata.obs["binned_ages"] = assign_binned_ages(adata.obs["Age_days"])
    adata.obs["is_root"] = is_root_mask(adata.obs)


def subset_nephron(adata):
    """Keep Nephron cells with finite age bins; mark NPC d7–d13 roots."""
    prepare_obs(adata)
    has_age = np.isfinite(adata.obs["Age_days"].to_numpy())
    has_bin = np.isfinite(adata.obs["binned_ages"].to_numpy())
    keep = (
        has_age
        & has_bin
        & adata.obs[LEVEL1_KEY].astype(str).eq("Nephron").to_numpy()
    )
    n = int(keep.sum())
    print(f"nephron keep {n:,} / {adata.n_obs:,}")
    print("binned_ages:\n", adata.obs.loc[keep, "binned_ages"].value_counts().sort_index())
    n_root = int(adata.obs.loc[keep, "is_root"].sum())
    print(f"roots ({ROOT_LEVEL2} d{ROOT_AGE_MIN:g}–d{ROOT_AGE_MAX:g}): {n_root:,}")
    if n_root < 50:
        raise SystemExit(f"Too few root cells ({n_root})")
    return adata[keep].copy()


def subsample_for_ot(adata, rng: np.random.Generator):
    """Cap cells per age bin; preferentially keep NPC d7–d13 roots."""
    root_ids = adata.obs_names[adata.obs["is_root"].to_numpy()].astype(str).tolist()
    if len(root_ids) > MAX_ROOTS_IN_OT:
        root_ids = rng.choice(root_ids, size=MAX_ROOTS_IN_OT, replace=False).tolist()
    take: set[str] = set(root_ids)
    for b, g in adata.obs.groupby("binned_ages", observed=True):
        idx = g.index.astype(str).to_numpy()
        already = np.array([i for i in idx if i in take], dtype=str)
        remain = np.array([i for i in idx if i not in take], dtype=str)
        n_slot = max(0, MAX_PER_BIN - len(already))
        if len(remain) > n_slot:
            remain = rng.choice(remain, size=n_slot, replace=False)
        take.update(already.tolist())
        take.update(remain.tolist())
        print(
            f"  bin={b}: kept {len(already) + len(remain):,} / {len(g):,} "
            f"(roots in bin={len(already):,})"
        )
    out = adata[list(take)].copy()
    print(
        f"OT working set: {out.n_obs:,} · roots: {int(out.obs['is_root'].sum()):,}"
    )
    return out


def pick_iroot(adata) -> int:
    """Youngest NPC at the progenitor-pole tip on UMAP / latent."""
    mask = adata.obs["is_root"].to_numpy()
    idx = np.flatnonzero(mask)
    if idx.size == 0:
        raise SystemExit("No root cells for iroot")

    ages = adata.obs["Age_days"].to_numpy(dtype=float)
    age_root = ages[idx]
    age_min = float(np.nanmin(age_root))
    young = idx[np.isfinite(age_root) & (age_root <= age_min)]
    if young.size < 10:
        thr = float(np.nanpercentile(age_root[np.isfinite(age_root)], 5))
        young = idx[np.isfinite(age_root) & (age_root <= thr)]
        age_min = thr
    if young.size == 0:
        young = idx

    if UMAP_KEY in adata.obsm:
        xy = np.asarray(adata.obsm[UMAP_KEY], dtype=np.float64)
        coord_name = UMAP_KEY
    elif "X_diffmap" in adata.obsm and np.asarray(adata.obsm["X_diffmap"]).shape[1] >= 3:
        xy = np.asarray(adata.obsm["X_diffmap"], dtype=np.float64)[:, 1:3]
        coord_name = "X_diffmap[:,1:3]"
    else:
        emb = np.asarray(adata.obsm[LATENT_KEY], dtype=np.float64)
        xy = emb[:, :2]
        coord_name = f"{LATENT_KEY}[:,:2]"

    root_xy = xy[idx]
    mu = root_xy.mean(axis=0)
    xc = root_xy - mu
    _, _, vt = np.linalg.svd(xc, full_matrices=False)
    direction = vt[0].copy()

    non = np.flatnonzero(~mask)
    if non.size:
        diff_mu = xy[non].mean(axis=0)
        if float(np.dot(direction, diff_mu - mu)) > 0:
            direction = -direction

    scores = (xy[young] - mu) @ direction
    tip = int(young[int(np.argmax(scores))])
    print(
        f"iroot tip: Age_days≤{age_min:g} among roots (n_young={young.size:,}); "
        f"pole={coord_name}; score_max={float(scores.max()):.4f}"
    )
    return tip


def get_symmetric_transition_matrix(transition_matrix):
    sym_mat = (transition_matrix + transition_matrix.T) / 2
    row_sums = sym_mat.sum(axis=1).A1
    sym_mat.data = sym_mat.data / row_sums[sym_mat.nonzero()[0]]
    return sym_mat


def problem_path() -> Path:
    return CKPT_DIR / "TemporalProblem.pkl"


def ot_working_path() -> Path:
    return OBJ_DIR / "nephron_ot_working.h5ad"


def velocity_path() -> Path:
    return OBJ_DIR / "nephron_nOT_velocity_pull.h5ad"


def neighbors_path() -> Path:
    return OBJ_DIR / "nephron_nOT_velocity_neighbors.h5ad"


def dpt_path() -> Path:
    return OBJ_DIR / "nephron_nOT_cellrank_dpt.h5ad"


def fullscope_pt_path() -> Path:
    return TAB_DIR / "nephron_fullscope_dpt_pseudotime.tsv.gz"


def cells_table_path() -> Path:
    return TAB_DIR / "nephron_cells_with_dpt.tsv.gz"
