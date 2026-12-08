#!/usr/bin/env python3
"""Create panels-reannotated/objects/annotated_reannotated.h5ad.

Reads (read-only):
  - annotated_leiden_res2.0_clean.h5ad (all genes)
  - reannotation/scpoli_integrated_leiden_res2.0_clean_reannotated.h5ad (updated Level_1/2/3 + seed103 UMAP)

Overlays by barcode (obs_names):
  - Level_1, Level_2, Level_3, Level_3_latest
  - reannotation_changed, reannotation_rule, nephron_c2_subcluster
  - obsm['X_umap'], obsm['X_umap_scpoli']
"""
from __future__ import annotations

from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd

ROOT = Path("/data-master/pure-workspace/labss/hmami/atlas_shortcut_new_start")
ANN = ROOT / "annotated_leiden_res2.0_clean.h5ad"
REAN = ROOT / "reannotation" / "scpoli_integrated_leiden_res2.0_clean_reannotated.h5ad"
OUT = ROOT / "panels-reannotated" / "objects" / "annotated_reannotated.h5ad"


def main() -> None:
    print(f"Reading reannotated metadata from {REAN} (backed)...")
    rb = ad.read_h5ad(REAN, backed="r")
    r_bc = rb.obs_names.astype(str).to_numpy()
    cols = [
        "Level_1", "Level_2", "Level_3", "Level_3_latest",
        "reannotation_changed", "reannotation_rule", "nephron_c2_subcluster",
    ]
    r_obs = rb.obs[[c for c in cols if c in rb.obs.columns]].copy()
    r_umap = np.asarray(rb.obsm["X_umap_scpoli"], dtype=np.float32)
    rb.file.close()

    print(f"Reading full-gene annotated object from {ANN}...")
    ann = ad.read_h5ad(ANN)
    a_bc = ann.obs_names.astype(str).to_numpy()
    if len(a_bc) != len(r_bc):
        raise ValueError(f"Cell count mismatch: ann={len(a_bc)} vs rean={len(r_bc)}")

    if np.array_equal(a_bc, r_bc):
        idx = np.arange(len(a_bc), dtype=np.int64)
    else:
        pos = {b: i for i, b in enumerate(r_bc)}
        idx = np.fromiter((pos[b] for b in a_bc), dtype=np.int64, count=len(a_bc))

    for c in r_obs.columns:
        vals = r_obs[c].iloc[idx].to_numpy()
        if pd.api.types.is_bool_dtype(r_obs[c]):
            ann.obs[c] = vals.astype(bool)
        else:
            ann.obs[c] = pd.Categorical(vals.astype(str))

    xy = r_umap[idx]
    ann.obsm["X_umap_scpoli"] = xy
    ann.obsm["X_umap"] = xy
    ann.uns["reannotation_source"] = str(REAN)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    print(f"Writing {OUT} shape={ann.shape} ...")
    ann.write_h5ad(OUT)
    print("DONE")


if __name__ == "__main__":
    main()
