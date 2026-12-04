"""Paths and helpers for local organoid → primary scANVI projection."""
from __future__ import annotations

import gc
import json
import logging
import os
import sys
from pathlib import Path
from typing import Iterable

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

SEED = 20261123
CHUNK_SIZE = 2000

WORKSPACE = Path("/data-master/pure-workspace/labss/hmami/atlas_shortcut_new_start")
ROOT = WORKSPACE / "organoid_vs_primary_atlas"
SECTION = ROOT / "00_reference_umaps"
PROJ = SECTION / "projection"

# Prefer local copies; fall back to workspace raw sources when missing.
_FETAL_LOCAL = SECTION / "inputs" / "fetal"
_FETAL_WS = WORKSPACE / "fetal_new_3_datasets"


def _prefer(*candidates: Path) -> Path:
    for p in candidates:
        if p.exists():
            return p
    return candidates[0]


PATHS = {
    "adult": WORKSPACE / "fetal_adult" / "Single_cell_human_kidney_cell_atlas.h5ad",
    "fetal_int": _prefer(
        SECTION / "objects" / "fetal_weeks_9_17_harmony_integrated.h5ad",
        _FETAL_WS / "integrated_weeks_9_17" / "fetal_weeks_9_17_harmony_integrated.h5ad",
    ),
    "stewart": _prefer(_FETAL_LOCAL / "stewart.h5ad", _FETAL_WS / "stewart.h5ad"),
    "tran": _prefer(_FETAL_LOCAL / "tran.h5ad", _FETAL_WS / "tran.h5ad"),
    "hochane": _prefer(_FETAL_LOCAL / "hochane.h5ad", _FETAL_WS / "hochane.h5ad"),
    "org_counts": WORKSPACE / "panels-reannotated" / "objects" / "annotated_reannotated.h5ad",
    "org_labels": WORKSPACE
    / "reannotation"
    / "scpoli_integrated_leiden_res2.0_clean_reannotated_final.h5ad",
}

OUT = {
    "gene_space": PROJ / "00_gene_space",
    "reference": PROJ / "01_reference",
    "query": PROJ / "02_query",
    "models": PROJ / "03_models",
    "projection": PROJ / "04_projection",
    "results": PROJ / "05_results",
    "figures": PROJ / "06_figures",
    "logs": PROJ / "logs",
}

# Shared gene list produced by 00_build_gene_space.py (not an external input).
GENE_SPACE_PATH = OUT["gene_space"] / "gene_space.tsv"

KNN_K = WKNN_K = 100
RANDOM_SEED = SEED

# Paper hyperparameters
SCVI_PARAMS = dict(
    n_latent=20,
    n_layers=2,
    n_hidden=256,
    use_layer_norm="both",
    use_batch_norm="none",
    encode_covariates=True,
    dropout_rate=0.2,
    gene_likelihood="nb",
)
SCVI_TRAIN = dict(max_epochs=500, early_stopping=True, batch_size=1024)
SCANVI_TRAIN = dict(
    max_epochs=100,
    early_stopping=True,
    n_samples_per_label=100,
    batch_size=1024,
)
QUERY_TRAIN = dict(
    max_epochs=100,
    early_stopping=True,
    batch_size=1024,
    plan_kwargs={"weight_decay": 0.0},
)
UNLABELED_CATEGORY = "_unlabeled_query_"


def ensure_dirs() -> None:
    ensure_cache_dirs()
    for d in OUT.values():
        d.mkdir(parents=True, exist_ok=True)
    (OUT["figures"] / "adult").mkdir(parents=True, exist_ok=True)
    (OUT["figures"] / "fetal").mkdir(parents=True, exist_ok=True)


def ensure_cache_dirs() -> None:
    mpl = Path("/tmp/mpl_hmami")
    numba = Path("/tmp/numba_hmami")
    mpl.mkdir(parents=True, exist_ok=True)
    numba.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("MPLCONFIGDIR", str(mpl))
    os.environ.setdefault("NUMBA_CACHE_DIR", str(numba))


class _FlushStreamHandler(logging.StreamHandler):
    def emit(self, record):
        super().emit(record)
        self.flush()


class _FlushFileHandler(logging.FileHandler):
    def emit(self, record):
        super().emit(record)
        self.flush()


def setup_logging(name: str, log_file: Path | None = None) -> logging.Logger:
    ensure_dirs()
    os.environ.setdefault("PYTHONUNBUFFERED", "1")
    try:
        sys.stdout.reconfigure(line_buffering=True)  # type: ignore[attr-defined]
    except Exception:
        pass

    logger = logging.getLogger(name)
    if logger.handlers:
        return logger
    logger.setLevel(logging.INFO)
    fmt = logging.Formatter("%(asctime)s | %(levelname)s | %(message)s")
    sh = _FlushStreamHandler(sys.stdout)
    sh.setFormatter(fmt)
    logger.addHandler(sh)
    if log_file is None:
        log_file = OUT["logs"] / f"{name}.log"
    log_file.parent.mkdir(parents=True, exist_ok=True)
    fh = _FlushFileHandler(log_file, mode="a")
    fh.setFormatter(fmt)
    logger.addHandler(fh)
    return logger


def setup_logger(name: str, log_file: Path | None = None) -> logging.Logger:
    return setup_logging(name, log_file)


def save_json(data: dict, path: Path) -> None:
    def convert(value):
        if isinstance(value, (np.integer,)):
            return int(value)
        if isinstance(value, (np.floating,)):
            return float(value)
        if isinstance(value, (np.bool_,)):
            return bool(value)
        if isinstance(value, Path):
            return str(value)
        if isinstance(value, (set, tuple)):
            return list(value)
        return str(value)

    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, default=convert))


def require_file(path: Path, label: str) -> None:
    if not path.exists():
        raise FileNotFoundError(f"{label} not found: {path}")


def clean_names(values: Iterable) -> list[str]:
    cleaned = []
    for value in values:
        if pd.isna(value):
            cleaned.append("")
        else:
            cleaned.append(str(value).strip())
    return cleaned


def make_unique_symbol_index(symbols: Iterable) -> tuple[list[str], list[int]]:
    """Keep the first occurrence of each non-empty symbol, preserving order."""
    seen = set()
    unique_symbols = []
    indices = []
    for i, symbol in enumerate(clean_names(symbols)):
        if not symbol or symbol.lower() in {"nan", "none", "na"}:
            continue
        if symbol not in seen:
            seen.add(symbol)
            unique_symbols.append(symbol)
            indices.append(i)
    return unique_symbols, indices


def as_csr(matrix):
    if sp.issparse(matrix):
        return matrix.tocsr().astype(np.float32, copy=False)
    return sp.csr_matrix(np.asarray(matrix, dtype=np.float32))


def extract_backed_counts(
    source,
    row_indices,
    column_indices,
    output_var_names,
    label,
    logger: logging.Logger | None = None,
    chunk_size: int = CHUNK_SIZE,
    layer_key: str = "counts",
):
    """Extract counts from a backed AnnData without fancy-indexing the object."""
    log = logger or logging.getLogger("extract")

    if layer_key not in source.layers:
        raise KeyError(
            f"{label}: missing layer '{layer_key}'. "
            f"Available: {list(source.layers.keys())}"
        )

    count_layer = source.layers[layer_key]
    row_indices = np.asarray(row_indices, dtype=np.int64)
    column_indices = np.asarray(column_indices, dtype=np.int64)

    row_mask = np.zeros(source.n_obs, dtype=bool)
    row_mask[row_indices] = True

    matrix_chunks = []
    obs_chunks = []
    n_selected = len(row_indices)
    n_extracted = 0

    for start in range(0, source.n_obs, chunk_size):
        stop = min(start + chunk_size, source.n_obs)
        local_rows = np.flatnonzero(row_mask[start:stop])
        if len(local_rows) == 0:
            continue

        log.info(
            "%s: rows %s-%s; selected %s/%s",
            label,
            f"{start:,}",
            f"{stop:,}",
            f"{n_extracted:,}",
            f"{n_selected:,}",
        )

        chunk_counts = as_csr(count_layer[start:stop, :])
        chunk_counts = chunk_counts[local_rows, :][:, column_indices]
        global_rows = start + local_rows
        chunk_obs = source.obs.iloc[global_rows].copy()

        matrix_chunks.append(chunk_counts)
        obs_chunks.append(chunk_obs)
        n_extracted += len(local_rows)
        del chunk_counts, chunk_obs
        gc.collect()

    if n_extracted != n_selected:
        raise RuntimeError(
            f"{label}: extracted {n_extracted} cells, expected {n_selected}."
        )

    log.info("%s: concatenating %d chunks.", label, len(matrix_chunks))
    X = sp.vstack(matrix_chunks, format="csr", dtype=np.float32)
    obs = pd.concat(obs_chunks, axis=0)
    var = pd.DataFrame(index=pd.Index(output_var_names, name="gene_symbol"))
    result = ad.AnnData(X=X, obs=obs, var=var)
    result.layers["counts"] = result.X.copy()
    log.info("%s: extraction completed: %s", label, result.shape)

    del matrix_chunks, obs_chunks, X, obs
    gc.collect()
    return result


def checkpoint_valid(path: Path, required_obs: list[str] | None = None) -> bool:
    if not path.exists():
        return False
    try:
        adata = ad.read_h5ad(path, backed="r")
        ok = adata.n_obs > 0 and adata.n_vars > 0
        if ok and required_obs:
            ok = all(c in adata.obs.columns for c in required_obs)
        if hasattr(adata, "file") and adata.file is not None:
            adata.file.close()
        return bool(ok)
    except Exception:
        return False


def load_shared_symbols() -> list[str]:
    """Gene order for scVI mapping from projection/00_gene_space/gene_space.tsv.

    Run ``00_build_gene_space.py`` first. Same ~9k adult∩fetal∩organoid list
    for both atlases.
    """
    require_file(
        GENE_SPACE_PATH,
        "gene_space.tsv (run 00_build_gene_space.py first)",
    )
    gs = pd.read_csv(GENE_SPACE_PATH, sep="\t")
    if "symbol" not in gs.columns:
        raise KeyError(f"{GENE_SPACE_PATH} missing 'symbol' column")
    symbols, _ = make_unique_symbol_index(gs["symbol"].tolist())
    return symbols
