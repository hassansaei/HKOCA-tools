#!/usr/bin/env python3
"""Build annotated_leiden_res2.0_clean.h5ad for the clean scPoli retrain.

Steps (barcode-level; no SnapSeed redo):
  1) Load annotated_leiden_res2.0.h5ad
  2) Drop study == d10_1016_j_stem_2021_12_010
  3) Remap c18_upper barcodes → Nephron / Nephron_progenitor_cells
     (membership from seed99 c18 two-part KMeans split)
  4) Write NEW object under integration_scpoli_leiden_res2.0_clean/objects/
     plus audit tables. Never overwrites the source annotated object.
"""
from __future__ import annotations

import json
import logging
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

ROOT = Path(
    "/data-master/pure-workspace/labss/hmami/atlas_shortcut/"
    "integration_scpoli_leiden_res2.0_clean"
)
SRC = Path(
    "/data-master/pure-workspace/labss/hmami/atlas_shortcut/"
    "annotation_leiden_res2.0/objects/annotated_leiden_res2.0.h5ad"
)
C18_MEMB = Path(
    "/data-master/pure-workspace/labss/hmami/atlas_shortcut/"
    "integration_scpoli_leiden_res2.0_seed99/tables/cluster18_two_parts/"
    "cluster18_two_parts_membership.csv"
)
OUT = ROOT / "objects" / "annotated_leiden_res2.0_clean.h5ad"
DROP_STUDY = "d10_1016_j_stem_2021_12_010"
CLUSTER_KEY = "leiden_scpoli_res2.0"


def main() -> None:
    for d in (ROOT / "objects", ROOT / "tables", ROOT / "logs", ROOT / "reports"):
        d.mkdir(parents=True, exist_ok=True)

    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s - %(levelname)s - %(message)s",
        handlers=[
            logging.StreamHandler(sys.stdout),
            logging.FileHandler(ROOT / "logs" / "build_clean_annotated.log"),
        ],
    )
    log = logging.getLogger("build_clean")

    if OUT.exists():
        raise SystemExit(f"Refusing overwrite: {OUT}")

    log.info("Loading source %s", SRC)
    adata = ad.read_h5ad(SRC)
    n0 = adata.n_obs
    log.info("source n_obs=%s n_vars=%s", n0, adata.n_vars)

    if "study" not in adata.obs:
        raise SystemExit("Missing obs['study']")
    study = adata.obs["study"].astype(str)
    n_drop = int((study == DROP_STUDY).sum())
    if n_drop == 0:
        # try substring match for safety
        hit = study.str.contains("2021_12_010", regex=False)
        raise SystemExit(
            f"No cells with study=={DROP_STUDY!r}. "
            f"contains('2021_12_010') n={int(hit.sum())}. "
            f"unique studies sample={sorted(study.unique())[:5]}..."
        )

    keep = study != DROP_STUDY
    adata = adata[keep].copy()
    n1 = adata.n_obs
    log.info("Dropped study %s: %s cells → remaining %s", DROP_STUDY, n_drop, n1)

    # Audit dropped composition
    # (reload study mask from a light table if needed : already counted)
    pd.DataFrame(
        {
            "step": ["source", "after_drop_study"],
            "n_cells": [n0, n1],
            "n_dropped_study": [0, n_drop],
        }
    ).to_csv(ROOT / "tables" / "clean_cell_counts_steps.csv", index=False)

    # c18_upper → NPC
    memb = pd.read_csv(C18_MEMB)
    upper = set(memb.loc[memb["part"].astype(str) == "c18_upper", "barcode"].astype(str))
    lower = set(memb.loc[memb["part"].astype(str) == "c18_lower", "barcode"].astype(str))
    names = adata.obs_names.astype(str)
    in_upper = np.asarray(names.isin(upper), dtype=bool)
    in_lower = np.asarray(names.isin(lower), dtype=bool)
    n_upper = int(in_upper.sum())
    n_lower = int(in_lower.sum())
    n_upper_missing = len(upper) - n_upper  # dropped with study or absent
    log.info(
        "c18_upper present=%s (membership=%s, missing_after_drop=%s); c18_lower present=%s",
        n_upper,
        len(upper),
        n_upper_missing,
        n_lower,
    )

    # Backup prior labels
    for col in ("Level_1", "Level_2", "Level_3", "Level_3_latest"):
        if col in adata.obs:
            adata.obs[f"{col}_before_clean"] = adata.obs[col].astype(str)

    adata.obs["c18_part_clean"] = "not_c18"
    adata.obs.loc[in_upper, "c18_part_clean"] = "c18_upper"
    adata.obs.loc[in_lower, "c18_part_clean"] = "c18_lower"

    # Apply remap only to remaining upper cells
    adata.obs["Level_1"] = adata.obs["Level_1"].astype(str)
    adata.obs["Level_2"] = adata.obs["Level_2"].astype(str)
    if "Level_3" in adata.obs:
        adata.obs["Level_3"] = adata.obs["Level_3"].astype(str)
    if "Level_3_latest" in adata.obs:
        adata.obs["Level_3_latest"] = adata.obs["Level_3_latest"].astype(str)

    before_l2 = adata.obs.loc[in_upper, "Level_2"].value_counts().to_dict()
    adata.obs.loc[in_upper, "Level_1"] = "Nephron"
    adata.obs.loc[in_upper, "Level_2"] = "Nephron_progenitor_cells"
    if "Level_3" in adata.obs:
        adata.obs.loc[in_upper, "Level_3"] = "Nephron_progenitor_cells"
    if "Level_3_latest" in adata.obs:
        adata.obs.loc[in_upper, "Level_3_latest"] = "Nephron_progenitor_cells"

    log.info("c18_upper Level_2 before remap: %s", before_l2)
    log.info(
        "c18_upper after remap Level_1/2: %s / %s",
        adata.obs.loc[in_upper, "Level_1"].unique().tolist(),
        adata.obs.loc[in_upper, "Level_2"].unique().tolist(),
    )

    # Categoricals
    for col in ("Level_1", "Level_2", "Level_3", "Level_3_latest", "c18_part_clean"):
        if col in adata.obs:
            adata.obs[col] = pd.Categorical(adata.obs[col].astype(str))

    # Composition tables
    for key in ("Level_1", "Level_2", "Level_3"):
        if key not in adata.obs:
            continue
        vc = adata.obs[key].astype(str).value_counts()
        pd.DataFrame({"n_cells": vc, "pct": (vc / adata.n_obs * 100).round(3)}).to_csv(
            ROOT / "tables" / f"clean_cells_per_{key}.csv"
        )
    pd.crosstab(adata.obs["Level_1"].astype(str), adata.obs["Level_2"].astype(str)).to_csv(
        ROOT / "tables" / "clean_Level1_x_Level2.csv"
    )

    # Sanity: dropped study absent; hierarchy
    if (adata.obs["study"].astype(str) == DROP_STUDY).any():
        raise SystemExit("Drop failed : study still present")
    bad = (
        adata.obs.groupby(adata.obs["Level_2"].astype(str), observed=False)["Level_1"]
        .apply(lambda s: set(map(str, s)))
    )
    multi = {k: v for k, v in bad.items() if len(v) > 1}
    if multi:
        raise SystemExit(f"Hierarchy broken Level_2→Level_1: {multi}")

    meta = {
        "source_annotated": str(SRC),
        "output": str(OUT),
        "dropped_study": DROP_STUDY,
        "n_source": n0,
        "n_dropped_study": n_drop,
        "n_clean": int(adata.n_obs),
        "c18_membership_csv": str(C18_MEMB),
        "c18_upper_remapped_to": "Nephron / Nephron_progenitor_cells",
        "n_c18_upper_remapped": n_upper,
        "n_c18_lower_kept_as_S2": n_lower,
        "n_c18_upper_missing_after_drop": n_upper_missing,
        "note": (
            "Labels kept barcode-level except c18_upper remap. "
            "Old leiden_scpoli_res2.0 kept for provenance only : "
            "do not reuse as annotation map after retrain."
        ),
    }
    (ROOT / "tables" / "clean_build_meta.json").write_text(
        json.dumps(meta, indent=2), encoding="utf-8"
    )
    adata.uns["annotation_leiden_res2.0_clean"] = meta

    log.info("Writing %s", OUT)
    adata.write_h5ad(OUT, compression="gzip")
    log.info("DONE n_obs=%s", adata.n_obs)
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
