#!/usr/bin/env python3
"""Nephron pseudotime: moscot temporal OT → latent velocity → CellRank DPT.

1. Subset atlas to Nephron, score growth marginals, solve TemporalProblem
2. Convert OT couplings to forward barycentric velocity in X_emb
3. VelocityKernel → symmetrized DPT (root = NPC tip, ~day 7)
4. kNN-propagate DPT from the OT working set onto all Nephron cells
"""
from __future__ import annotations

import argparse
import os
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import numpy as np
import pandas as pd
import scanpy as sc
from moscot.problems.time import TemporalProblem
from sklearn.neighbors import KNeighborsRegressor

SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from lib import (  # noqa: E402
    ATLAS_H5AD,
    LATENT_KEY,
    LEVEL2_KEY,
    N_NEIGHBORS,
    SEED,
    SOLVE_KW,
    TAB_DIR,
    UMAP_KEY,
    cells_table_path,
    dpt_path,
    ensure_dirs,
    ensure_short_tmpdir,
    fullscope_pt_path,
    get_symmetric_transition_matrix,
    neighbors_path,
    ot_working_path,
    pick_iroot,
    prepare_obs,
    problem_path,
    refuse_login,
    subsample_for_ot,
    subset_nephron,
    velocity_path,
)


def run_ot(rng: np.random.Generator) -> None:
    print(f"Loading {ATLAS_H5AD}")
    adata = sc.read_h5ad(ATLAS_H5AD)
    adata.varm = dict()
    if "sample_id" in adata.obs.columns:
        adata.obs["batch"] = adata.obs["sample_id"].astype(str).copy()

    adata = subset_nephron(adata)
    adata_ot = subsample_for_ot(adata, rng)
    adata_ot.obs["binned_ages"] = adata_ot.obs["binned_ages"].astype(float)

    print("Setting up TemporalProblem (moscot)")
    tnp = TemporalProblem(adata_ot)
    tnp = tnp.score_genes_for_marginals(
        gene_set_proliferation="human",
        gene_set_apoptosis="human",
        proliferation_key="prolif",
        apoptosis_key="apoptosis",
    )
    adata_ot.obs["marginals"] = np.exp(
        4.0 * (adata_ot.obs["prolif"] - adata_ot.obs["apoptosis"])
    )
    print(
        "marginals quantiles:",
        adata_ot.obs["marginals"].quantile([0.0, 0.25, 0.5, 0.75, 1.0]).to_dict(),
    )

    tnp = tnp.prepare(
        time_key="binned_ages",
        joint_attr=LATENT_KEY,
        policy="sequential",
        a="marginals",
        b="marginals",
    )
    print("Solving OT …")
    tnp = tnp.solve(**SOLVE_KW)

    out = problem_path()
    tnp.save(str(out), overwrite=True)
    adata_ot.write_h5ad(ot_working_path())
    print(f"WROTE {out}")
    print(f"WROTE {ot_working_path()}")


def forward_barycentric_velocity(solution, X_src: np.ndarray, Y_tgt: np.ndarray) -> np.ndarray:
    T = np.asarray(solution.transport_matrix, dtype=np.float64)
    n_src, n_tgt = X_src.shape[0], Y_tgt.shape[0]
    if T.shape == (n_tgt, n_src):
        T = T.T
    if T.shape != (n_src, n_tgt):
        raise RuntimeError(
            f"transport_matrix shape {T.shape} incompatible with "
            f"n_src={n_src}, n_tgt={n_tgt}"
        )
    T = np.nan_to_num(T, nan=0.0, posinf=0.0, neginf=0.0)
    row = T.sum(axis=1, keepdims=True)
    empty = row[:, 0] <= 0
    row[empty] = 1.0
    future = (T @ Y_tgt) / row
    if empty.any():
        future[empty] = X_src[empty]
    vel = future - X_src
    return np.asarray(np.nan_to_num(vel, nan=0.0, posinf=0.0, neginf=0.0), dtype=np.float32)


def run_velocity() -> None:
    model = problem_path()
    print(f"Loading TemporalProblem {model}")
    tnp = TemporalProblem.load(str(model))

    print(f"Loading OT working AnnData {ot_working_path()}")
    adata = sc.read_h5ad(ot_working_path())
    adata.obs["binned_ages"] = adata.obs["binned_ages"].astype(float)

    latent_dim = int(adata.obsm[LATENT_KEY].shape[1])
    end_time = float(np.nanmax(adata.obs["binned_ages"].to_numpy()))
    velo_list = []
    pairs = list(tnp)
    print(f"OT pairs: {pairs}")

    for src, tgt in pairs:
        solution = tnp[src, tgt].solution
        adata_src = adata[adata.obs["binned_ages"] == float(src), :].copy()
        adata_tgt = adata[adata.obs["binned_ages"] == float(tgt), :].copy()
        if adata_src.n_obs == 0 or adata_tgt.n_obs == 0:
            print(f"  skip empty pair ({src},{tgt})")
            continue

        X_src = np.asarray(adata_src.obsm[LATENT_KEY], dtype=np.float64)
        Y_tgt = np.asarray(adata_tgt.obsm[LATENT_KEY], dtype=np.float64)
        vel = forward_barycentric_velocity(solution, X_src, Y_tgt)
        print(
            f"  pair ({src},{tgt}): src={adata_src.n_obs:,}  "
            f"mean|V|={float(np.linalg.norm(vel, axis=1).mean()):.4f}"
        )

        adata_velo = adata_src[:, :latent_dim].copy()
        adata_velo.layers["velocity"] = vel
        adata_velo.layers["scpoli"] = np.asarray(X_src, dtype=np.float32)
        adata_velo.obsm[LATENT_KEY] = np.asarray(X_src, dtype=np.float32)
        velo_list.append(adata_velo)

        if float(tgt) != end_time:
            continue
        source_tgt = np.asarray(adata_tgt.obsm[LATENT_KEY], dtype=np.float64)
        adata_velo_t = adata_tgt[:, :latent_dim].copy()
        adata_velo_t.layers["velocity"] = np.zeros_like(source_tgt, dtype=np.float32)
        adata_velo_t.layers["scpoli"] = np.asarray(source_tgt, dtype=np.float32)
        adata_velo_t.obsm[LATENT_KEY] = np.asarray(source_tgt, dtype=np.float32)
        velo_list.append(adata_velo_t)
        print(f"  terminal tgt={tgt}: n={adata_tgt.n_obs:,} (velocity=0)")

    if not velo_list:
        raise SystemExit("No velocity objects produced")

    adata_velo_full = ad.concat(velo_list, label="time", index_unique="-")
    adata_velo_full.obsm[LATENT_KEY] = np.asarray(
        adata_velo_full.layers["scpoli"], dtype=np.float32
    )
    out = velocity_path()
    adata_velo_full.write_h5ad(out)
    print(f"WROTE {out}  n={adata_velo_full.n_obs:,}")


def run_dpt(*, skip_neighbors: bool = False):
    import cellrank as cr
    from scanpy.tools._dpt import DPT

    ensure_short_tmpdir()
    if skip_neighbors and neighbors_path().exists():
        print(f"Loading neighbors {neighbors_path()}")
        adata = sc.read_h5ad(neighbors_path())
    else:
        print(f"Loading velocity {velocity_path()}")
        adata = sc.read_h5ad(velocity_path())

    if "is_root" not in adata.obs.columns or "Age_days" not in adata.obs.columns:
        prepare_obs(adata)

    adata.obsm[LATENT_KEY] = np.asarray(adata.layers["scpoli"], dtype=np.float32)
    if not (skip_neighbors and neighbors_path().exists()):
        print(f"Neighbors on {LATENT_KEY} n_neighbors={N_NEIGHBORS}")
        sc.pp.neighbors(adata, use_rep=LATENT_KEY, n_neighbors=N_NEIGHBORS)
        adata.write_h5ad(neighbors_path())
        print(f"WROTE {neighbors_path()}")

    vk = cr.kernels.VelocityKernel(
        adata, xkey="scpoli", vkey="velocity"
    ).compute_transition_matrix(n_jobs=1, show_progress_bar=False)
    _ = cr.kernels.ConnectivityKernel(adata).compute_transition_matrix()
    adata.uns["velocity_graph"] = vk.transition_matrix

    dpt = DPT(adata=adata, neighbors_key="neighbors")
    dpt._transitions_sym = get_symmetric_transition_matrix(adata.uns["velocity_graph"])
    dpt.compute_eigen(n_comps=15, random_state=0)
    adata.obsm["X_diffmap"] = dpt.eigen_basis
    adata.uns["diffmap_evals"] = dpt.eigen_values

    iroot = pick_iroot(adata)
    adata.uns["iroot"] = iroot
    root_obs = adata.obs.iloc[iroot]
    print(
        f"iroot={iroot}  {LEVEL2_KEY}={root_obs.get(LEVEL2_KEY)}  "
        f"Age_days={root_obs.get('Age_days')}  bin={root_obs.get('binned_ages')}"
    )
    sc.tl.dpt(adata)

    adata.obs["pseudotime_ranks"] = adata.obs["dpt_pseudotime"].rank()
    adata.obs["DC1"] = -dpt.eigen_basis[:, 1]
    adata.obs["DC2"] = -dpt.eigen_basis[:, 2]

    out = dpt_path()
    adata.write_h5ad(out)
    cols = [
        c
        for c in [
            "pseudotime_ranks",
            "dpt_pseudotime",
            "DC1",
            "DC2",
            "Age_days",
            "binned_ages",
            "is_root",
            "Level_1",
            "Level_2",
        ]
        if c in adata.obs.columns
    ]
    tsv = TAB_DIR / "nephron_nOT_cellrank_dpt_pseudotime.tsv"
    adata.obs[cols].to_csv(tsv, sep="\t")
    print(f"WROTE {out}")
    print(f"WROTE {tsv}")
    return adata


def propagate_fullscope(adata_ot) -> pd.DataFrame:
    print("Propagating dpt_pseudotime to full Nephron via kNN in X_emb …")
    full = sc.read_h5ad(ATLAS_H5AD)
    full = subset_nephron(full)

    knn = KNeighborsRegressor(n_neighbors=15, weights="distance")
    knn.fit(
        np.asarray(adata_ot.obsm[LATENT_KEY], dtype=np.float32),
        adata_ot.obs["dpt_pseudotime"].to_numpy(dtype=np.float64),
    )
    pt = knn.predict(np.asarray(full.obsm[LATENT_KEY], dtype=np.float32)).astype(
        np.float32
    )
    ot_pt = adata_ot.obs["dpt_pseudotime"]
    overlap = full.obs_names.intersection(adata_ot.obs_names)
    pt_series = pd.Series(pt, index=full.obs_names)
    pt_series.loc[overlap] = ot_pt.reindex(overlap).to_numpy()
    roots = full.obs["is_root"].to_numpy()
    if roots.any():
        pt_series.loc[roots] = float(pt_series.loc[roots].min())

    full.obs["dpt_pseudotime"] = pt_series.to_numpy()
    full.obs["pseudotime_ranks"] = full.obs["dpt_pseudotime"].rank()

    tab = full.obs[
        [
            c
            for c in [
                "sample_id",
                "diff_protocol",
                "Level_1",
                "Level_2",
                "Age_days",
                "binned_ages",
                "is_root",
                "dpt_pseudotime",
                "pseudotime_ranks",
            ]
            if c in full.obs.columns
        ]
    ].copy()
    out_tab = fullscope_pt_path()
    tab.to_csv(out_tab, sep="\t")
    print(f"WROTE {out_tab}  n={len(tab):,}")

    # plotting table with UMAP coords
    if UMAP_KEY in full.obsm:
        xy = np.asarray(full.obsm[UMAP_KEY], dtype=np.float32)
        tab = tab.copy()
        tab["umap_1"] = xy[:, 0]
        tab["umap_2"] = xy[:, 1]
        cells = cells_table_path()
        tab.to_csv(cells, sep="\t")
        print(f"WROTE {cells}")

    if LEVEL2_KEY in full.obs.columns:
        l2 = (
            full.obs.groupby(LEVEL2_KEY, observed=True)["dpt_pseudotime"]
            .agg(n="size", median="median", mean="mean")
            .reset_index()
            .sort_values("median")
        )
        l2_path = TAB_DIR / "nephron_dpt_by_Level2.tsv"
        l2.to_csv(l2_path, sep="\t", index=False)
        print(f"WROTE {l2_path}")

    return tab


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--from-velocity",
        action="store_true",
        help="Skip OT + velocity; start from existing velocity object",
    )
    ap.add_argument(
        "--from-neighbors",
        action="store_true",
        help="Skip OT + velocity + neighbor recompute; resume CellRank/DPT",
    )
    args = ap.parse_args()

    refuse_login()
    ensure_dirs()
    ensure_short_tmpdir()
    os.environ.setdefault("JAX_PLATFORMS", "cpu")
    rng = np.random.default_rng(SEED)

    if not args.from_velocity and not args.from_neighbors:
        run_ot(rng)
        run_velocity()

    if args.from_velocity and not args.from_neighbors:
        if not velocity_path().exists():
            raise FileNotFoundError(velocity_path())

    adata = run_dpt(skip_neighbors=args.from_neighbors)
    propagate_fullscope(adata)
    print("DONE run_pseudotime")


if __name__ == "__main__":
    main()
