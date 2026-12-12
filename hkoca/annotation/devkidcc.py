"""DevKidCC kidney cell classification (KidneyRegeneration/DevKidCC) via Rscript."""

from __future__ import annotations

import logging
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from hkoca.conda_env import ENV_INTEGRATION, r_env_for_rscript, resolve_env_prefix

logger = logging.getLogger("hkoca.annotation")

PLOT_COLUMNS = ("DKCC_LineageID", "DKCC")


def script_path() -> Path:
    return Path(__file__).resolve().parent / "r" / "devkidcc_annotate.R"


def find_rscript() -> str:
    """Rscript from HKOCA_DEVKIDCC_ENV (default hkoca_integration), else PATH."""
    env_name = os.environ.get("HKOCA_DEVKIDCC_ENV", "").strip() or ENV_INTEGRATION
    prefix = resolve_env_prefix(env_name, "Rscript")
    if prefix is not None:
        return str(prefix / "bin" / "Rscript")
    exe = shutil.which("Rscript")
    if exe is None:
        raise FileNotFoundError(
            f"Rscript not found for DevKidCC. Create conda env '{env_name}' with DevKidCC "
            "installed, or set HKOCA_DEVKIDCC_ENV."
        )
    return exe


def run_devkidcc(adata, *, threshold: float = 0.7, work_dir: Path | str | None = None) -> pd.DataFrame:
    """Classify cells with DevKidCC; returns per-cell labels indexed by obs_names.

    Uses ``layers['counts']`` when present, otherwise ``X``. Non-integer input is
    passed to DevKidCC as already log-normalized data.
    """
    import scipy.io
    import scipy.sparse as sp

    x = sp.csr_matrix(adata.layers["counts"] if "counts" in adata.layers else adata.X)
    sample = x.data[:100_000]
    log_normalized = bool(sample.size) and not np.allclose(sample, np.round(sample))
    if log_normalized:
        logger.warning("DevKidCC input is not integer counts; treating it as log-normalized.")

    if work_dir is not None:
        Path(work_dir).mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="hkoca_devkidcc_", dir=work_dir) as tmp:
        tmp_dir = Path(tmp)
        scipy.io.mmwrite(str(tmp_dir / "matrix.mtx"), x.T.tocoo())
        (tmp_dir / "features.tsv").write_text("\n".join(map(str, adata.var_names)) + "\n")
        (tmp_dir / "barcodes.tsv").write_text("\n".join(map(str, adata.obs_names)) + "\n")
        out_csv = tmp_dir / "devkidcc.csv"

        rscript = find_rscript()
        cmd = [
            rscript,
            str(script_path()),
            "--input_dir",
            str(tmp_dir),
            "--output_csv",
            str(out_csv),
            "--threshold",
            str(threshold),
        ]
        if log_normalized:
            cmd.append("--log_normalized")
        logger.info("Running DevKidCC: %s", " ".join(cmd))
        proc = subprocess.run(cmd, env=r_env_for_rscript(rscript))
        if proc.returncode != 0 or not out_csv.is_file():
            raise RuntimeError(f"DevKidCC failed (exit code {proc.returncode}).")
        result = pd.read_csv(out_csv, index_col="cell")

    result.index = result.index.astype(str)
    return result.rename(columns=lambda c: c if c.startswith("DKCC") else f"DKCC_{c}")


def add_devkidcc_labels(adata, *, threshold: float = 0.7, work_dir: Path | str | None = None) -> pd.DataFrame:
    """Run DevKidCC and store its columns in ``adata.obs`` (DKCC, DKCC_LineageID, ...)."""
    labels = run_devkidcc(adata, threshold=threshold, work_dir=work_dir)
    for col in labels.columns:
        values = labels[col].reindex(adata.obs_names)
        if pd.api.types.is_numeric_dtype(values):
            adata.obs[col] = values.to_numpy()
        else:
            adata.obs[col] = pd.Categorical(values.fillna("unassigned").astype(str).to_numpy())
    adata.uns["devkidcc_threshold"] = float(threshold)
    logger.info("Added DevKidCC columns: %s", ", ".join(labels.columns))
    return labels
