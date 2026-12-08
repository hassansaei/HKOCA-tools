#!/usr/bin/env python3
"""Remap c18 S2 remnant → Proliferative_stroma on CLEAN objects.

Targets barcodes from hub investigate membership
(leiden==18 & Level_2==S2 after prior clean remap).

Updates (in place, with backup columns):
  - objects/annotated_leiden_res2.0_clean.h5ad
  - objects/scpoli_integrated_leiden_res2.0_clean.h5ad

Level_1 stays Stromal_cells; Level_2 / Level_3 / Level_3_latest → Proliferative_stroma.
Does NOT retrain scPoli. Does NOT touch seed99 / annotation_leiden_res2.0 sources.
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
HUB = Path(
    "/data-master/pure-workspace/labss/hmami/atlas_shortcut/"
    "integration_scpoli_leiden_res2.0_clean_hub_investigate"
)
MEMB = HUB / "tables" / "membership_c18_S2_remnant.csv"
ANNOTATED = ROOT / "objects" / "annotated_leiden_res2.0_clean.h5ad"
INTEGRATED = ROOT / "objects" / "scpoli_integrated_leiden_res2.0_clean.h5ad"

NEW_L1 = "Stromal_cells"
NEW_L2 = "Proliferative_stroma"
BACKUP_SUFFIX = "_before_c18remnant_to_prolif"


def _setup_log() -> logging.Logger:
    (ROOT / "logs").mkdir(parents=True, exist_ok=True)
    (ROOT / "tables").mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s - %(levelname)s - %(message)s",
        handlers=[
            logging.StreamHandler(sys.stdout),
            logging.FileHandler(ROOT / "logs" / "remap_c18_s2_remnant_to_prolif.log"),
        ],
    )
    return logging.getLogger("remap_c18_remnant")


def _apply(adata: ad.AnnData, barcodes: set[str], log: logging.Logger, tag: str) -> dict:
    names = adata.obs_names.astype(str)
    mask = np.asarray(names.isin(barcodes), dtype=bool)
    n = int(mask.sum())
    missing = len(barcodes) - n
    log.info("[%s] target barcodes present=%s missing=%s", tag, n, missing)
    if n == 0:
        raise SystemExit(f"[{tag}] no target barcodes found")

    for col in ("Level_1", "Level_2", "Level_3", "Level_3_latest"):
        if col in adata.obs:
            bcol = f"{col}{BACKUP_SUFFIX}"
            if bcol not in adata.obs:
                adata.obs[bcol] = adata.obs[col].astype(str)

    before = {
        "Level_1": adata.obs.loc[mask, "Level_1"].astype(str).value_counts().to_dict()
        if "Level_1" in adata.obs
        else {},
        "Level_2": adata.obs.loc[mask, "Level_2"].astype(str).value_counts().to_dict()
        if "Level_2" in adata.obs
        else {},
        "Level_3": adata.obs.loc[mask, "Level_3"].astype(str).value_counts().to_dict()
        if "Level_3" in adata.obs
        else {},
    }
    log.info("[%s] BEFORE among targets: %s", tag, before)

    l2 = adata.obs.loc[mask, "Level_2"].astype(str)
    non_s2 = int((l2 != "S2").sum())
    if non_s2:
        log.warning("[%s] %s target cells are not Level_2==S2 (will still remap)", tag, non_s2)

    adata.obs["Level_1"] = adata.obs["Level_1"].astype(str)
    adata.obs["Level_2"] = adata.obs["Level_2"].astype(str)
    adata.obs.loc[mask, "Level_1"] = NEW_L1
    adata.obs.loc[mask, "Level_2"] = NEW_L2
    if "Level_3" in adata.obs:
        adata.obs["Level_3"] = adata.obs["Level_3"].astype(str)
        adata.obs.loc[mask, "Level_3"] = NEW_L2
    if "Level_3_latest" in adata.obs:
        adata.obs["Level_3_latest"] = adata.obs["Level_3_latest"].astype(str)
        adata.obs.loc[mask, "Level_3_latest"] = NEW_L2

    flag = "c18_s2_remnant_to_prolif"
    if flag not in adata.obs:
        adata.obs[flag] = False
    adata.obs[flag] = adata.obs[flag].astype(bool)
    adata.obs.loc[mask, flag] = True

    for col in ("Level_1", "Level_2", "Level_3", "Level_3_latest"):
        if col in adata.obs:
            adata.obs[col] = pd.Categorical(adata.obs[col].astype(str))

    after = {
        "Level_1": adata.obs.loc[mask, "Level_1"].astype(str).value_counts().to_dict(),
        "Level_2": adata.obs.loc[mask, "Level_2"].astype(str).value_counts().to_dict(),
    }
    if "Level_3" in adata.obs:
        after["Level_3"] = adata.obs.loc[mask, "Level_3"].astype(str).value_counts().to_dict()
    log.info("[%s] AFTER among targets: %s", tag, after)

    if "leiden_scpoli_res2.0" in adata.obs:
        m18 = adata.obs["leiden_scpoli_res2.0"].astype(str) == "18"
        vc18 = adata.obs.loc[m18, "Level_2"].astype(str).value_counts().to_dict()
        log.info("[%s] Leiden 18 Level_2 after remap: %s", tag, vc18)
        if "S2" in vc18:
            raise SystemExit(f"[{tag}] S2 still present in Leiden 18: {vc18}")

    return {
        "n_remapped": n,
        "n_missing_from_membership": missing,
        "before": before,
        "after": after,
    }


def _write_compositions(adata: ad.AnnData, prefix: str) -> None:
    for key in ("Level_1", "Level_2", "Level_3"):
        if key not in adata.obs:
            continue
        vc = adata.obs[key].astype(str).value_counts()
        pd.DataFrame({"n_cells": vc, "pct": (vc / adata.n_obs * 100).round(3)}).to_csv(
            ROOT / "tables" / f"{prefix}_cells_per_{key}.csv"
        )
    if "Level_1" in adata.obs and "Level_2" in adata.obs:
        pd.crosstab(
            adata.obs["Level_1"].astype(str), adata.obs["Level_2"].astype(str)
        ).to_csv(ROOT / "tables" / f"{prefix}_Level1_x_Level2.csv")


def main() -> None:
    log = _setup_log()
    if not MEMB.exists():
        raise SystemExit(f"Missing membership: {MEMB}")
    memb = pd.read_csv(MEMB)
    barcodes = set(memb["barcode"].astype(str))
    log.info("Membership barcodes: %s from %s", len(barcodes), MEMB)

    meta: dict = {
        "membership_csv": str(MEMB),
        "n_membership": len(barcodes),
        "remap_to": {"Level_1": NEW_L1, "Level_2": NEW_L2, "Level_3": NEW_L2},
        "note": (
            "c18 S2 remnant → Proliferative_stroma. "
            "scPoli latent was trained with prior labels; obs labels updated for viz/downstream. "
            "No scPoli retrain in this step."
        ),
    }

    log.info("Loading annotated %s", ANNOTATED)
    ann = ad.read_h5ad(ANNOTATED)
    meta["annotated"] = _apply(ann, barcodes, log, "annotated")
    _write_compositions(ann, "clean")
    log.info("Writing annotated %s", ANNOTATED)
    ann.write_h5ad(ANNOTATED, compression="gzip")
    del ann

    log.info("Loading integrated %s", INTEGRATED)
    integ = ad.read_h5ad(INTEGRATED)
    meta["integrated"] = _apply(integ, barcodes, log, "integrated")
    _write_compositions(integ, "integrated")
    log.info("Writing integrated %s", INTEGRATED)
    integ.write_h5ad(INTEGRATED, compression="gzip")
    del integ

    audit = memb.copy()
    audit["Level_2_after"] = NEW_L2
    audit["Level_1_after"] = NEW_L1
    audit_path = ROOT / "tables" / "c18_s2_remnant_to_prolif_membership.csv"
    audit.to_csv(audit_path, index=False)
    log.info("saved %s", audit_path)

    meta_path = ROOT / "tables" / "c18_s2_remnant_to_prolif_meta.json"
    meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")
    log.info("saved %s", meta_path)
    print(json.dumps(meta, indent=2))
    log.info("DONE remap")


if __name__ == "__main__":
    main()
