"""Load adult/fetal reference + organoid latents for wkNN mapping / presence.

Uses objects produced by scripts/00_reference_umaps/projection/ (local scANVI
training + UMAP landing). Does not read sibling-project computed h5ads.
"""
from __future__ import annotations

import h5py
import numpy as np

from lib_config import PATHS, read_h5_obs_col


def _read_latent_umap(path, latent_key="X_scANVI", umap_keys=None):
    umap_keys = umap_keys or ("X_umap_reference", "X_umap", "X_scANVI_umap")
    with h5py.File(path, "r") as f:
        lat = np.asarray(f["obsm"][latent_key][:], dtype=np.float32)
        umap = None
        for key in umap_keys:
            if key in f["obsm"]:
                umap = np.asarray(f["obsm"][key][:], dtype=np.float32)
                break
        if umap is None:
            raise KeyError(f"{path}: missing UMAP keys among {umap_keys}")
    return lat, umap


def load_adult() -> tuple:
    """Return (ref_lat, ref_umap, ref_labels, org_lat, org_l2, label_key)."""
    ref_path = PATHS["adult_umap"]
    if not ref_path.exists():
        ref_path = PATHS["adult_latent"]
    with h5py.File(ref_path, "r") as f:
        ref_lat = np.asarray(f["obsm"]["X_scANVI"][:], dtype=np.float32)
        if "X_umap_reference" in f["obsm"]:
            ref_umap = np.asarray(f["obsm"]["X_umap_reference"][:], dtype=np.float32)
        elif "X_umap" in f["obsm"]:
            ref_umap = np.asarray(f["obsm"]["X_umap"][:], dtype=np.float32)
        else:
            raise KeyError(f"{ref_path}: missing reference UMAP")
        if "broad_annotation" in f["obs"]:
            ref_labels = read_h5_obs_col(f, "broad_annotation")
            label_key = "broad_annotation"
        elif "fine_annotation" in f["obs"]:
            ref_labels = read_h5_obs_col(f, "fine_annotation")
            label_key = "fine_annotation"
        else:
            raise KeyError(f"{ref_path}: missing broad_annotation / fine_annotation")

    org_path = PATHS["org_on_adult"]
    if not org_path.exists():
        org_path = PATHS["org_mapped_adult"]
    with h5py.File(org_path, "r") as fo:
        org_lat = np.asarray(fo["obsm"]["X_scANVI"][:], dtype=np.float32)
        org_l2 = read_h5_obs_col(fo, "Level_2")
    return ref_lat, ref_umap, ref_labels, org_lat, org_l2, label_key


def load_fetal() -> tuple:
    """Return (ref_lat, ref_umap, ref_labels, org_lat, org_l2, label_key)."""
    # Prefer scANVI UMAP from local projection; fall back to Harmony UMAP aligned
    # by integrated_barcode when only latent (no UMAP) is available.
    ref_path = PATHS["fetal_umap"]
    if not ref_path.exists():
        ref_path = PATHS["fetal_latent"]

    with h5py.File(ref_path, "r") as fs:
        scanvi_lat = np.asarray(fs["obsm"]["X_scANVI"][:], dtype=np.float32)
        if "harmonized_celltype" in fs["obs"]:
            scanvi_broad = read_h5_obs_col(fs, "harmonized_celltype")
        elif "author_annotation" in fs["obs"]:
            scanvi_broad = read_h5_obs_col(fs, "author_annotation")
        else:
            raise KeyError(f"{ref_path}: missing harmonized_celltype / author_annotation")

        if "X_umap_reference" in fs["obsm"]:
            ref_umap = np.asarray(fs["obsm"]["X_umap_reference"][:], dtype=np.float32)
        elif "X_umap" in fs["obsm"]:
            ref_umap = np.asarray(fs["obsm"]["X_umap"][:], dtype=np.float32)
        else:
            # Align Harmony UMAP via integrated_barcode
            if "integrated_barcode" not in fs["obs"]:
                raise KeyError(
                    f"{ref_path}: no UMAP and no integrated_barcode for Harmony align"
                )
            scanvi_ibc = read_h5_obs_col(fs, "integrated_barcode")
            with h5py.File(PATHS["fetal_harmony"], "r") as fh:
                harm_bc = read_h5_obs_col(fh, "_index")
                harm_umap = np.asarray(fh["obsm"]["X_umap"][:], dtype=np.float32)
            harm_pos = {b: i for i, b in enumerate(harm_bc)}
            scanvi_to_harm = np.array(
                [harm_pos[b] for b in scanvi_ibc], dtype=np.int64
            )
            ref_umap = harm_umap[scanvi_to_harm]

    org_path = PATHS["org_on_fetal"]
    if not org_path.exists():
        org_path = PATHS["org_mapped_fetal"]
    with h5py.File(org_path, "r") as fo:
        org_lat = np.asarray(fo["obsm"]["X_scANVI"][:], dtype=np.float32)
        org_l2 = read_h5_obs_col(fo, "Level_2")
    return scanvi_lat, ref_umap, scanvi_broad, org_lat, org_l2, "harmonized_celltype"
