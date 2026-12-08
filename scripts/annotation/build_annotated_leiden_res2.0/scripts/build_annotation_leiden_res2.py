#!/usr/bin/env python3
"""Build a NEW annotated concatenated h5ad from Leiden res=2.0 manual L1/L2.

- Reads cluster labels from the scPoli integrated object (barcodes).
- Applies manual Level_1 / Level_2 map.
- Runs SnapSeed AUROC ONLY for Level_3 under each Level_2 umbrella
  (subtypes from snapseed_markers_v5.yaml).
- Off_target: Level_1=Level_2=Off_target_cells; subtypes → Level_3.
- Writes ONLY under annotation_leiden_res2.0/ (never overwrites prior annotation).

Source counts object (read-only):
  annotation_snapseed_v5/annotated_snapseed_v5_leiden_res1.0.h5ad
"""
from __future__ import annotations

import argparse
import gc
import logging
import os
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import yaml

ROOT = Path("/data-master/pure-workspace/labss/hmami/atlas_shortcut/annotation_leiden_res2.0")
DEFAULT_MAP = ROOT / "config" / "leiden_res2.0_manual_L1_L2.yaml"
DEFAULT_MARKERS = Path(
    "/data-master/pure-workspace/labss/hmami/atlas_shortcut/markers/snapseed_markers_v5.yaml"
)
DEFAULT_COUNTS = Path(
    "/data-master/pure-workspace/labss/hmami/atlas_shortcut/annotation_snapseed_v5/"
    "annotated_snapseed_v5_leiden_res1.0.h5ad"
)
DEFAULT_INTEGRATED = Path(
    "/data-master/pure-workspace/labss/hmami/atlas_shortcut/integration_scpoli/objects/"
    "scpoli_integrated_snapseed_v5_leiden_res1.0.h5ad"
)
OUT_H5AD = ROOT / "objects" / "annotated_leiden_res2.0.h5ad"


def ensure_snapseed_auroc():
    """Import snapseed AUROC path; install jax CPU if missing (watchdog may have removed it)."""
    try:
        import jax  # noqa: F401
    except ImportError:
        import subprocess

        # Pin jax to last release compatible with numpy==1.26.4 (atlas env).
        env = os.environ.copy()
        env.setdefault(
            "PIP_CONSTRAINT",
            "/data-master/pure-workspace/hmami/conda_envs/atlas/pip-constraints.txt",
        )
        subprocess.check_call(
            [sys.executable, "-m", "pip", "install", "-q", "jax==0.7.1", "jaxlib==0.7.1"],
            env=env,
        )
        import jax  # noqa: F401
    # Prefer annotate() without relying on snapseed.__init__ (may pull unused deps).
    from snapseed.annotate import annotate

    return annotate


def load_manual_map(path: Path) -> tuple[str, dict[str, tuple[str, str]]]:
    """Return cluster_key and cluster_id(str) -> (Level_1, Level_2)."""
    with open(path, encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    cluster_key = cfg["cluster_key"]
    mapping: dict[str, tuple[str, str]] = {}
    for l1, l2_dict in cfg["assignments"].items():
        for l2, clusters in l2_dict.items():
            for c in clusters:
                cid = str(c)
                if cid in mapping:
                    raise ValueError(f"Cluster {cid} mapped twice")
                mapping[cid] = (str(l1), str(l2))
    return cluster_key, mapping


def find_subtypes(markers_tree: dict, level2: str) -> dict | None:
    """Return subtype dict under Level_2 name anywhere in the tree, else None."""

    def walk(node: dict):
        if not isinstance(node, dict):
            return None
        for name, body in node.items():
            if not isinstance(body, dict):
                continue
            if name == level2 and "subtypes" in body and body["subtypes"]:
                return body["subtypes"]
            if "subtypes" in body:
                hit = walk(body["subtypes"])
                if hit is not None:
                    return hit
        return None

    # Top-level names can themselves be Level_2 (Off_target_cells)
    if level2 in markers_tree and isinstance(markers_tree[level2], dict):
        if markers_tree[level2].get("subtypes"):
            return markers_tree[level2]["subtypes"]
    return walk(markers_tree)


def assign_level3_snapseed(
    adata: ad.AnnData,
    cluster_key: str,
    markers_tree: dict,
    annotate_fn,
    logger: logging.Logger,
) -> pd.Series:
    """Per Level_2 umbrella, SnapSeed-annotate clusters among Level_3 subtypes."""
    from snapseed.utils import get_markers

    level3 = pd.Series(index=adata.obs_names, dtype=object)
    level3[:] = np.nan

    for l2 in sorted(adata.obs["Level_2"].astype(str).unique()):
        subtypes = find_subtypes(markers_tree, l2)
        mask = adata.obs["Level_2"].astype(str) == l2
        clusters = adata.obs.loc[mask, cluster_key].astype(str).unique().tolist()
        if not subtypes:
            logger.info("Level_2=%s: no YAML subtypes → Level_3 := Level_2", l2)
            level3.loc[mask] = l2
            continue

        marker_dict = get_markers(subtypes)
        present = {
            ct: [g for g in genes if g in adata.var_names]
            for ct, genes in marker_dict.items()
        }
        present = {ct: gs for ct, gs in present.items() if gs}
        if len(present) < 2:
            logger.warning(
                "Level_2=%s: <2 subtype marker sets usable → Level_3 := Level_2", l2
            )
            level3.loc[mask] = l2
            continue

        logger.info(
            "Level_2=%s: SnapSeed Level_3 among %s (clusters=%s)",
            l2,
            list(present.keys()),
            clusters,
        )
        gene_union = sorted({g for gs in present.values() for g in gs})
        # Marker-gene slice only (SnapSeed AUROC needs markers + cluster labels)
        sub = adata[mask, gene_union].copy()
        sub.obs[cluster_key] = sub.obs[cluster_key].astype(str).astype("category")
        layer = "counts" if "counts" in sub.layers else None
        try:
            assignments = annotate_fn(
                sub, present, cluster_key, method="auroc", layer=layer
            )
        except Exception as exc:
            logger.error(
                "SnapSeed failed for Level_2=%s: %s → fallback Level_3=L2", l2, exc
            )
            level3.loc[mask] = l2
            del sub
            gc.collect()
            continue

        ccol = (
            cluster_key
            if cluster_key in assignments.columns
            else assignments.columns[0]
        )
        if "class" not in assignments.columns:
            logger.warning("No class column for %s → Level_3 := Level_2", l2)
            level3.loc[mask] = l2
            del sub
            gc.collect()
            continue
        cl2lab = dict(
            zip(assignments[ccol].astype(str), assignments["class"].astype(str))
        )
        mapped = sub.obs[cluster_key].astype(str).map(cl2lab)
        level3.loc[sub.obs_names] = mapped.values
        safe = "".join(ch if ch.isalnum() or ch in "-_" else "_" for ch in l2)
        assignments.to_csv(
            ROOT / "tables" / f"snapseed_level3_under_{safe}.csv",
            index=False,
        )
        del sub
        gc.collect()

    # any leftover
    level3 = level3.fillna(adata.obs["Level_2"].astype(str))
    return level3.astype(str)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--map", type=Path, default=DEFAULT_MAP)
    parser.add_argument("--markers", type=Path, default=DEFAULT_MARKERS)
    parser.add_argument("--counts-h5ad", type=Path, default=DEFAULT_COUNTS)
    parser.add_argument("--integrated-h5ad", type=Path, default=DEFAULT_INTEGRATED)
    parser.add_argument("--out-h5ad", type=Path, default=OUT_H5AD)
    args = parser.parse_args()

    for d in (ROOT / "objects", ROOT / "tables", ROOT / "logs", ROOT / "figures"):
        d.mkdir(parents=True, exist_ok=True)

    if args.out_h5ad.exists():
        raise SystemExit(
            f"Refusing to overwrite existing {args.out_h5ad}. "
            "Delete/move it first if you want a fresh build."
        )

    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s - %(levelname)s - %(message)s",
        handlers=[
            logging.StreamHandler(sys.stdout),
            logging.FileHandler(ROOT / "logs" / "build_annotation_leiden_res2.log"),
        ],
    )
    logger = logging.getLogger("ann_res2")

    cluster_key, mapping = load_manual_map(args.map)
    expected = set(mapping.keys())
    logger.info("Manual map: %s clusters", len(expected))

    logger.info("Loading cluster labels from integrated: %s", args.integrated_h5ad)
    integ = ad.read_h5ad(args.integrated_h5ad, backed="r")
    if cluster_key not in integ.obs:
        raise SystemExit(f"Missing {cluster_key} in integrated object")
    cl = integ.obs[cluster_key].astype(str)
    present = set(cl.unique())
    missing = expected - present
    extra = present - expected
    if missing:
        raise SystemExit(f"Mapped clusters absent from object: {sorted(missing, key=int)}")
    if extra:
        raise SystemExit(f"Unmapped clusters in object: {sorted(extra, key=int)}")
    barcode_to_cluster = cl.to_dict()
    integ.file.close()
    del integ
    gc.collect()

    logger.info("Loading full counts annotated object (copy): %s", args.counts_h5ad)
    adata = ad.read_h5ad(args.counts_h5ad)
    # Align barcodes
    common = adata.obs_names.isin(barcode_to_cluster.keys())
    if not bool(common.all()):
        n_miss = int((~common).sum())
        raise SystemExit(
            f"{n_miss} barcodes in counts object missing from integrated cluster map"
        )
    # Preserve old SnapSeed labels as backup columns (do not drop history)
    for col in ("Level_1", "Level_2", "Level_3", "Level_3_latest"):
        if col in adata.obs and f"{col}_snapseed_v5_prev" not in adata.obs:
            adata.obs[f"{col}_snapseed_v5_prev"] = adata.obs[col].astype(str)

    adata.obs[cluster_key] = pd.Categorical(
        [barcode_to_cluster[b] for b in adata.obs_names]
    )
    l1 = adata.obs[cluster_key].astype(str).map(lambda c: mapping[c][0])
    l2 = adata.obs[cluster_key].astype(str).map(lambda c: mapping[c][1])
    adata.obs["Level_1"] = pd.Categorical(l1)
    adata.obs["Level_2"] = pd.Categorical(l2)

    # composition tables
    pd.crosstab(adata.obs["Level_1"], adata.obs["Level_2"]).to_csv(
        ROOT / "tables" / "Level1_x_Level2.csv"
    )
    (
        adata.obs.groupby(["Level_1", "Level_2", cluster_key], observed=True)
        .size()
        .rename("n_cells")
        .reset_index()
        .to_csv(ROOT / "tables" / "cells_per_cluster_Level1_Level2.csv", index=False)
    )

    with open(args.markers, encoding="utf-8") as fh:
        markers_tree = yaml.safe_load(fh)

    logger.info("Ensuring SnapSeed/jax for Level_3...")
    annotate_fn = ensure_snapseed_auroc()

    # Expression for snapseed: prefer counts layer
    if "counts" not in adata.layers:
        logger.warning("No layers['counts']; SnapSeed will use .X")

    logger.info("SnapSeed Level_3 under each Level_2 umbrella...")
    l3 = assign_level3_snapseed(adata, cluster_key, markers_tree, annotate_fn, logger)
    adata.obs["Level_3"] = pd.Categorical(l3)

    # Hierarchy hygiene: Off_target L1=L2; fill any holes
    is_ot = adata.obs["Level_1"].astype(str) == "Off_target_cells"
    adata.obs.loc[is_ot, "Level_2"] = "Off_target_cells"

    pd.crosstab(adata.obs["Level_1"].astype(str), adata.obs["Level_3"].astype(str)).to_csv(
        ROOT / "tables" / "Level1_x_Level3.csv"
    )
    pd.crosstab(adata.obs["Level_2"].astype(str), adata.obs["Level_3"].astype(str)).to_csv(
        ROOT / "tables" / "Level2_x_Level3.csv"
    )

    # cell counts
    for key in ("Level_1", "Level_2", "Level_3"):
        vc = adata.obs[key].astype(str).value_counts()
        pd.DataFrame({"n_cells": vc, "pct": (vc / adata.n_obs * 100).round(3)}).to_csv(
            ROOT / "tables" / f"cells_per_{key}.csv"
        )

    adata.uns["annotation_leiden_res2.0"] = {
        "manual_map": str(args.map),
        "markers": str(args.markers),
        "cluster_key": cluster_key,
        "source_counts": str(args.counts_h5ad),
        "source_integrated_clusters": str(args.integrated_h5ad),
        "note": "Level_1/2 manual from Leiden res=2.0; Level_3 via SnapSeed under Level_2 umbrella.",
    }

    logger.info("Writing NEW annotated object: %s", args.out_h5ad)
    adata.write_h5ad(args.out_h5ad, compression="gzip")

    # report
    report = ROOT / "ANNOTATION_REPORT.md"
    lines = [
        "# Annotation from Leiden res=2.0 (manual L1/L2 + SnapSeed L3)",
        "",
        f"- Cells: **{adata.n_obs:,}**",
        f"- Cluster key: `{cluster_key}`",
        f"- Output: `{args.out_h5ad}`",
        f"- Manual map: `{args.map}`",
        "",
        "## Level_1 counts",
        "",
        "```",
        adata.obs["Level_1"].astype(str).value_counts().to_string(),
        "```",
        "",
        "## Level_2 counts",
        "",
        "```",
        adata.obs["Level_2"].astype(str).value_counts().to_string(),
        "```",
        "",
        "## Level_3 counts",
        "",
        "```",
        adata.obs["Level_3"].astype(str).value_counts().to_string(),
        "```",
        "",
        "Source SnapSeed v5 / scPoli objects were **not** overwritten.",
        "",
    ]
    report.write_text("\n".join(lines), encoding="utf-8")
    logger.info("Wrote %s", report)
    logger.info("DONE")


if __name__ == "__main__":
    main()
