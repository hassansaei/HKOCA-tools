#!/usr/bin/env python
"""Train scVI→scANVI on adult and/or fetal reference; map organoids with scArches."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import anndata as ad
import pandas as pd
import scanpy as sc

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lib_projection import (  # noqa: E402
    OUT,
    QUERY_TRAIN,
    SCANVI_TRAIN,
    SCVI_PARAMS,
    SCVI_TRAIN,
    SEED,
    UNLABELED_CATEGORY,
    ensure_cache_dirs,
    save_json,
    setup_logging,
)

ATLAS_CFG = {
    "adult": dict(
        label_key="fine_annotation",
        batch_key="sample_id",
        query_batch_key="sample_id",
        ref_counts="adult_counts_shared.h5ad",
        scvi="adult_scVI",
        scanvi="adult_scANVI",
        mapped="organoid_mapped_adult.h5ad",
        latent="adult_scANVI_latent.h5ad",
    ),
    "fetal": dict(
        label_key="author_annotation",
        batch_key="specimen",
        query_batch_key="sample_id",
        ref_counts="fetal_counts_shared.h5ad",
        scvi="fetal_scVI",
        scanvi="fetal_scANVI",
        mapped="organoid_mapped_fetal.h5ad",
        latent="fetal_scANVI_latent.h5ad",
    ),
}


def train_and_map(
    reference: ad.AnnData,
    query: ad.AnnData,
    label_key: str,
    batch_key: str,
    query_batch_key: str,
    scvi_dir: Path,
    scanvi_dir: Path,
    mapped_path: Path,
    reference_latent_path: Path,
    logger,
    accelerator: str = "auto",
) -> tuple[ad.AnnData, ad.AnnData]:
    import scvi

    scvi.settings.seed = SEED
    scvi.settings.dl_num_workers = 0

    reference = reference.copy()
    query = query.copy()

    reference.obs[batch_key] = reference.obs[batch_key].astype(str).astype("category")
    labels = reference.obs[label_key].astype(str).str.strip()
    bad = labels.isna() | labels.isin(
        ["", "nan", "None", "NA", "NaN", UNLABELED_CATEGORY]
    )
    if int(bad.sum()) > 0:
        logger.info("Dropping %d reference cells with missing %s.", int(bad.sum()), label_key)
        reference = reference[~bad.to_numpy()].copy()
        labels = reference.obs[label_key].astype(str).str.strip()
    reference.obs[label_key] = pd.Categorical(labels)
    logger.info(
        "Reference labels=%s: %d types, %d cells.",
        label_key,
        int(labels.nunique()),
        int(reference.n_obs),
    )

    if "counts" not in reference.layers:
        reference.layers["counts"] = reference.X.copy()
    if "counts" not in query.layers:
        query.layers["counts"] = query.X.copy()

    scvi.model.SCVI.setup_anndata(reference, layer="counts", batch_key=batch_key)

    if (scvi_dir / "model.pt").exists():
        logger.info("Loading existing scVI: %s", scvi_dir)
        scvi_model = scvi.model.SCVI.load(scvi_dir, adata=reference)
    else:
        logger.info("Training scVI: %s", SCVI_PARAMS)
        scvi_model = scvi.model.SCVI(reference, **SCVI_PARAMS)
        scvi_model.train(accelerator=accelerator, **SCVI_TRAIN)
        scvi_dir.mkdir(parents=True, exist_ok=True)
        scvi_model.save(scvi_dir, overwrite=True)

    if (scanvi_dir / "model.pt").exists():
        logger.info("Loading existing scANVI: %s", scanvi_dir)
        scanvi_model = scvi.model.SCANVI.load(scanvi_dir, adata=reference)
    else:
        logger.info("Training scANVI from scVI (labels=%s)", label_key)
        scanvi_model = scvi.model.SCANVI.from_scvi_model(
            scvi_model,
            labels_key=label_key,
            unlabeled_category=UNLABELED_CATEGORY,
        )
        scanvi_model.train(accelerator=accelerator, **SCANVI_TRAIN)
        scanvi_dir.mkdir(parents=True, exist_ok=True)
        scanvi_model.save(scanvi_dir, overwrite=True)

    reference.obsm["X_scANVI"] = scanvi_model.get_latent_representation(reference)
    reference.obs["scANVI_reference_prediction"] = scanvi_model.predict(reference).astype(str)

    if mapped_path.exists():
        mapped = sc.read_h5ad(mapped_path)
        if (
            mapped.n_obs == query.n_obs
            and "X_scANVI" in mapped.obsm
            and "scANVI_predicted_label" in mapped.obs
        ):
            if not reference_latent_path.exists():
                reference.write_h5ad(reference_latent_path, compression="gzip")
            logger.info("Reusing mapped query checkpoint: %s", mapped_path)
            return mapped, reference
        logger.info("Mapped query incomplete; remapping.")

    cats = list(reference.obs[label_key].cat.categories)
    if UNLABELED_CATEGORY not in cats:
        cats = cats + [UNLABELED_CATEGORY]
    query.obs[label_key] = pd.Categorical(
        [UNLABELED_CATEGORY] * query.n_obs, categories=cats
    )
    query.obs[batch_key] = query.obs[query_batch_key].astype(str).astype("category")

    scvi.model.SCANVI.prepare_query_anndata(query, scanvi_model, inplace=True)
    query_model = scvi.model.SCANVI.load_query_data(query, scanvi_model)
    query_model.train(accelerator=accelerator, **QUERY_TRAIN)

    query.obsm["X_scANVI"] = query_model.get_latent_representation(query)
    query.obs["scANVI_predicted_label"] = query_model.predict(query).astype(str)

    mapped_path.parent.mkdir(parents=True, exist_ok=True)
    query.write_h5ad(mapped_path, compression="gzip")
    reference_latent_path.parent.mkdir(parents=True, exist_ok=True)
    reference.write_h5ad(reference_latent_path, compression="gzip")
    save_json(
        {
            "label_key": label_key,
            "batch_key": batch_key,
            "n_ref": int(reference.n_obs),
            "n_query": int(query.n_obs),
            "n_vars": int(reference.n_vars),
            "scvi_params": SCVI_PARAMS,
            "scvi_train": SCVI_TRAIN,
            "scanvi_train": SCANVI_TRAIN,
            "query_train": {k: v for k, v in QUERY_TRAIN.items() if k != "plan_kwargs"},
            "seed": SEED,
        },
        mapped_path.with_suffix(".manifest.json"),
    )
    logger.info("Saved mapped=%s latent=%s", mapped_path, reference_latent_path)
    return query, reference


def run_atlas(atlas: str, logger, accelerator: str = "auto") -> None:
    cfg = ATLAS_CFG[atlas]
    ref_path = OUT["reference"] / cfg["ref_counts"]
    qry_path = OUT["query"] / "organoid_counts_shared.h5ad"
    if not ref_path.exists() or not qry_path.exists():
        raise FileNotFoundError(
            f"Run 00_build_gene_space.py then 01_prepare_references.py "
            f"(missing {ref_path.name} or {qry_path.name})."
        )

    logger.info("=== %s: loading reference + query ===", atlas)
    reference = sc.read_h5ad(ref_path)
    query = sc.read_h5ad(qry_path)
    logger.info("%s shapes ref=%s query=%s", atlas, reference.shape, query.shape)

    mapped, ref_lat = train_and_map(
        reference=reference,
        query=query,
        label_key=cfg["label_key"],
        batch_key=cfg["batch_key"],
        query_batch_key=cfg["query_batch_key"],
        scvi_dir=OUT["models"] / cfg["scvi"],
        scanvi_dir=OUT["models"] / cfg["scanvi"],
        mapped_path=OUT["projection"] / cfg["mapped"],
        reference_latent_path=OUT["reference"] / cfg["latent"],
        logger=logger,
        accelerator=accelerator,
    )
    logger.info("%s done. mapped=%s latent=%s", atlas, mapped.shape, ref_lat.shape)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--atlas",
        choices=("adult", "fetal", "both"),
        default="both",
        help="Which reference to train/map (default: both)",
    )
    ap.add_argument("--accelerator", default="auto")
    args = ap.parse_args()

    ensure_cache_dirs()
    logger = setup_logging("02_train_map")
    atlases = ("adult", "fetal") if args.atlas == "both" else (args.atlas,)
    for atlas in atlases:
        run_atlas(atlas, logger, accelerator=args.accelerator)


if __name__ == "__main__":
    main()
