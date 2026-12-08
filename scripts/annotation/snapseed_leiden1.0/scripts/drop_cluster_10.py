#!/usr/bin/env python3
"""Drop Leiden cluster 10 from a clustered h5ad."""
from __future__ import annotations

import argparse
from pathlib import Path

import scanpy as sc


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--input",
        default="/data-master/pure-workspace/labss/hmami/atlas_shortcut/annotation_snapseed_v5/clustered_leiden_res1.0.h5ad",
    )
    p.add_argument(
        "--output",
        default="/data-master/pure-workspace/labss/hmami/atlas_shortcut/clustering_res1.0/clustered_leiden_res1.0_drop_c10.h5ad",
    )
    p.add_argument("--cluster-key", default="leiden_res_1.0")
    p.add_argument("--drop", default="10")
    args = p.parse_args()

    adata = sc.read_h5ad(args.input)
    key, drop = args.cluster_key, str(args.drop)
    n0 = adata.n_obs
    keep = adata.obs[key].astype(str) != drop
    n_drop = int((~keep).sum())
    if n_drop == 0:
        raise SystemExit(f"no cells with {key}=={drop}")

    out = adata[keep].copy()
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    out.write_h5ad(args.output, compression="gzip")
    print(f"dropped cluster {drop}: {n_drop:,} cells ({n0:,} → {out.n_obs:,})")
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
