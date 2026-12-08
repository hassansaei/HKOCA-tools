#!/usr/bin/env python3
"""Step 02: apply accepted remaps to the post-integration res2.0 atlas.

Input
-----
1. ``scpoli_integrated_leiden_res2.0_clean.h5ad`` (same source as step 01)
2. ``outputs/tables/barcode_leiden1.5_assignments.tsv.gz`` (from step 01)
3. ``cluster_remaps.yaml`` (accepted Level_1/2/3 remaps for Leiden-1.5 pockets)

What this step does
-------------------
For each accepted remap, select barcodes that fall into the corresponding
per-lineage Leiden 1.5 cluster (or Nephron ``2_sub*``), then rewrite
``Level_1`` / ``Level_2`` / ``Level_3`` on a **new** h5ad copy.

The scPoli embedding / model are unchanged. The source integrated file is
never overwritten. 

Output (under ``outputs/``)
---------------------------
- ``objects/scpoli_integrated_leiden_res2.0_clean_reannotated.h5ad``
- ``tables/reannotation_per_barcode.tsv.gz``
- ``tables/reannotation_per_cluster_summary.csv``

Prerequisite: ``python audit/01_cluster_lineages_leiden1.5.py``
"""
from __future__ import annotations

import sys
from datetime import datetime
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import yaml

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from paths import (  # noqa: E402
    CLUSTER_ASSIGNMENTS,
    LEIDEN_RES,
    N_NEIGHBORS,
    OUT_INT,
    OUT_OBJECTS,
    OUT_TABLES,
    PER_BARCODE,
    PER_CLUSTER,
    REMAPS_YAML,
    SEED,
    SRC_INT,
    STEP01_META,
)


def load_remaps() -> list[dict]:
    with open(REMAPS_YAML, encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    remaps = cfg["remaps"]
    # YAML may parse bare cluster ids as ints.
    for r in remaps:
        r["cluster"] = str(r["cluster"])
        r["n_cells_expected"] = int(r["n_cells_expected"])
    return remaps


def apply_remaps(
    lineage_before: np.ndarray,
    leiden: np.ndarray,
    c2_sub: np.ndarray,
    b1: np.ndarray,
    b2: np.ndarray,
    b3: np.ndarray,
    remaps: list[dict],
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, pd.DataFrame]:
    a1 = b1.copy()
    a2 = b2.copy()
    a3 = b3.copy()
    rule = np.full(len(b1), "unchanged", dtype=object)
    rows: list[dict] = []

    for entry in remaps:
        lin = entry["lineage_before"]
        cl = entry["cluster"]
        if cl.startswith("2_sub"):
            sub_id = cl.split("2_sub", 1)[1]
            m = (lineage_before == "Nephron") & (leiden == "2") & (c2_sub == sub_id)
            rule_tag = (
                f"Nephron_c2_sub{sub_id}->{entry['to_Level_1']}/{entry['to_Level_2']}"
            )
        else:
            m = (lineage_before == lin) & (leiden == cl)
            rule_tag = f"{lin}_c{cl}->{entry['to_Level_1']}/{entry['to_Level_2']}"

        n_hit = int(m.sum())
        expected = int(entry["n_cells_expected"])
        delta = n_hit - expected
        rows.append(
            {
                "lineage_before": lin,
                "cluster": cl,
                "n_cells_expected": expected,
                "n_cells_observed": n_hit,
                "n_cells_delta_vs_expected": delta,
                "to_Level_1": entry["to_Level_1"],
                "to_Level_2": entry["to_Level_2"],
                "to_Level_3": entry["to_Level_3"],
                "note": entry.get("note", ""),
            }
        )
        if n_hit == 0:
            print(f"  WARN: {rule_tag} matched 0 cells (expected {expected})")
            continue
        if abs(delta) > max(50, int(0.02 * expected)):
            print(
                f"  WARN: {rule_tag} n={n_hit:,} "
                f"(expected {expected:,}, delta={delta:+,})"
            )
        else:
            print(f"  OK: {rule_tag} n={n_hit:,} (expected {expected:,})")

        a1[m] = entry["to_Level_1"]
        a2[m] = entry["to_Level_2"]
        a3[m] = entry["to_Level_3"]
        rule[m] = rule_tag

    return a1, a2, a3, rule, pd.DataFrame(rows)


def main() -> None:
    if not SRC_INT.exists():
        raise FileNotFoundError(f"Missing source integrated object: {SRC_INT}")
    if not CLUSTER_ASSIGNMENTS.exists():
        raise FileNotFoundError(
            f"Missing step-01 assignments: {CLUSTER_ASSIGNMENTS}\n"
            "Run: python audit/01_cluster_lineages_leiden1.5.py"
        )
    if OUT_INT.exists():
        raise FileExistsError(
            f"Refusing to overwrite existing output: {OUT_INT}\n"
            "Delete or rename it first if you intentionally want to re-run."
        )

    OUT_OBJECTS.mkdir(parents=True, exist_ok=True)
    OUT_TABLES.mkdir(parents=True, exist_ok=True)

    remaps = load_remaps()
    print(f"Loaded {len(remaps)} remaps from {REMAPS_YAML.name}")

    print(f"Loading integrated h5ad: {SRC_INT}")
    adata = ad.read_h5ad(SRC_INT)
    barcodes = adata.obs_names.astype(str).to_numpy()

    assign = pd.read_csv(CLUSTER_ASSIGNMENTS, sep="\t")
    assign["barcode"] = assign["barcode"].astype(str)
    aligned = assign.set_index("barcode").reindex(barcodes)
    if aligned["leiden_res1.5"].isna().any():
        raise ValueError(
            "Step-01 assignments are missing barcodes present in the integrated object."
        )

    lineage_before = aligned["lineage_before"].astype(str).to_numpy()
    leiden = aligned["leiden_res1.5"].astype(str).to_numpy()
    c2_sub = aligned["nephron_c2_subcluster"].astype(str).to_numpy()

    b1 = adata.obs["Level_1"].astype(str).to_numpy()
    b2 = adata.obs["Level_2"].astype(str).to_numpy()
    b3 = adata.obs["Level_3"].astype(str).to_numpy()

    print("Applying accepted cluster remaps …")
    a1, a2, a3, rule, summary = apply_remaps(
        lineage_before, leiden, c2_sub, b1, b2, b3, remaps
    )
    summary.to_csv(PER_CLUSTER, index=False)

    ch1 = b1 != a1
    ch2 = b2 != a2
    ch3 = b3 != a3
    ch_any = ch1 | ch2 | ch3

    adata.obs["Level_1_before_reannotation"] = b1
    adata.obs["Level_2_before_reannotation"] = b2
    adata.obs["Level_3_before_reannotation"] = b3
    if "Level_3_latest" in adata.obs:
        adata.obs["Level_3_latest_before_reannotation"] = adata.obs[
            "Level_3_latest"
        ].astype(str)

    adata.obs["Level_1"] = pd.Categorical(a1)
    adata.obs["Level_2"] = pd.Categorical(a2)
    adata.obs["Level_3"] = pd.Categorical(a3)
    if "Level_3_latest" in adata.obs:
        l3l = adata.obs["Level_3_latest"].astype(str).to_numpy()
        l3l[ch_any] = a3[ch_any]
        adata.obs["Level_3_latest"] = pd.Categorical(l3l)

    adata.obs["reannotation_changed"] = ch_any
    adata.obs["reannotation_rule"] = pd.Categorical(rule)
    adata.obs["lineage_before_leiden1.5"] = pd.Categorical(lineage_before)
    adata.obs["leiden_res1.5_in_lineage"] = pd.Categorical(leiden)
    adata.obs["nephron_c2_subcluster"] = pd.Categorical(c2_sub)

    adata.uns["reannotation_metadata"] = {
        "promoted_at": datetime.now().isoformat(timespec="seconds"),
        "pipeline": "Organization/integration/reannotation",
        "steps": [
            "audit/01_cluster_lineages_leiden1.5.py",
            "02_apply_reannotation.py",
        ],
        "source_integrated_h5ad": str(SRC_INT),
        "output_integrated_h5ad": str(OUT_INT),
        "cluster_assignments": str(CLUSTER_ASSIGNMENTS),
        "remaps_yaml": str(REMAPS_YAML),
        "step01_metadata": str(STEP01_META) if STEP01_META.exists() else None,
        "leiden_params": {
            "resolution": LEIDEN_RES,
            "n_neighbors": N_NEIGHBORS,
            "random_state": SEED,
            "use_rep": "X_emb",
            "scope": "per_Level_1",
        },
        "n_cells_total": int(adata.n_obs),
        "n_cells_changed_L1": int(ch1.sum()),
        "n_cells_changed_L2": int(ch2.sum()),
        "n_cells_changed_L3": int(ch3.sum()),
        "n_cells_changed_any": int(ch_any.sum()),
        "note": (
            "Leiden 1.5 defines remap cell sets only; scPoli X_emb / model "
            "are unchanged. Source integrated h5ad is never overwritten."
        ),
    }

    print(f"Writing reannotated h5ad → {OUT_INT}")
    adata.write_h5ad(OUT_INT, compression="gzip")

    pd.DataFrame(
        {
            "barcode": barcodes,
            "lineage_before": lineage_before,
            "leiden_res1.5_in_lineage": leiden,
            "nephron_c2_subcluster": c2_sub,
            "Level_1_before": b1,
            "Level_2_before": b2,
            "Level_3_before": b3,
            "Level_1_after": a1,
            "Level_2_after": a2,
            "Level_3_after": a3,
            "changed_L1": ch1,
            "changed_L2": ch2,
            "changed_L3": ch3,
            "changed_any": ch_any,
            "reannotation_rule": rule,
        }
    ).to_csv(PER_BARCODE, sep="\t", index=False)

    print(
        f"DONE: L1={ch1.sum():,} L2={ch2.sum():,} L3={ch3.sum():,} "
        f"any={ch_any.sum():,} → {OUT_INT}"
    )


if __name__ == "__main__":
    main()
