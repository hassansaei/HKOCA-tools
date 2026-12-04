#!/usr/bin/env python
"""Build adult / fetal / organoid count objects on a shared gene-symbol order.

Gene list from ``00_build_gene_space.py`` (projection/00_gene_space/gene_space.tsv):
  adult ∩ Stewart ∩ Hochane ∩ Tran ∩ organoid (~9k genes)

Checkpoints (resume if valid):
  01_reference/adult_counts_shared.h5ad
  01_reference/fetal_counts_shared.h5ad
  02_query/organoid_counts_shared.h5ad
"""
from __future__ import annotations

import gc
import os
import sys
import time
import traceback
from pathlib import Path

# Unbuffered stdout/stderr before any logging setup
os.environ["PYTHONUNBUFFERED"] = "1"

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lib_projection import (  # noqa: E402
    GENE_SPACE_PATH,
    OUT,
    PATHS,
    SEED,
    as_csr,  # used by _remap_counts_to_shared
    checkpoint_valid,
    clean_names,
    extract_backed_counts,
    load_shared_symbols,
    make_unique_symbol_index,
    require_file,
    save_json,
    setup_logging,
)

logger = setup_logging("01_prepare_references")


def _dec(x):
    if isinstance(x, (bytes, np.bytes_)):
        return x.decode()
    return str(x)


def _read_strings(group_or_ds):
    if isinstance(group_or_ds, h5py.Group) and "categories" in group_or_ds:
        cats = [_dec(x) for x in group_or_ds["categories"][:]]
        codes = group_or_ds["codes"][:]
        out = np.empty(codes.shape[0], dtype=object)
        for i, c in enumerate(codes):
            out[i] = cats[c] if c >= 0 else "NA"
        return out
    arr = group_or_ds[:]
    if arr.dtype.kind in "SUO":
        return np.array([_dec(x) for x in arr])
    return arr


def _var_index(f):
    if "_index" in f["var"]:
        return np.array([_dec(x) for x in f["var"]["_index"][:]])
    return np.array([_dec(x) for x in f["var"]["gene_symbol"][:]])


def _obs_index(f):
    return np.array([_dec(x) for x in f["obs"]["_index"][:]])


def _iter_csr_chunks(h5, group, chunk=20000):
    g = h5[group]
    indptr = g["indptr"]
    indices = g["indices"]
    data = g["data"]
    n = indptr.shape[0] - 1
    ip_all = indptr[:]
    for start in range(0, n, chunk):
        end = min(n, start + chunk)
        a = int(ip_all[start])
        b = int(ip_all[end])
        ind = indices[a:b]
        dat = data[a:b]
        local = ip_all[start : end + 1] - a
        yield start, end, ind, dat, local


def _collapse_row(indices, data, gmap, n_genes):
    gi = gmap[indices]
    m = gi >= 0
    if not np.any(m):
        return None
    gi = gi[m]
    d = data[m].astype(np.float64, copy=False)
    summed = np.bincount(gi, weights=d, minlength=n_genes)
    nz = np.flatnonzero(summed)
    if len(nz) == 0:
        return None
    return nz.astype(np.int32), summed[nz].astype(np.float32)


def load_fetal_label_table():
    """Integrated fetal annotations keyed by source barcode (prefix stripped)."""
    with h5py.File(PATHS["fetal_int"], "r") as f:
        idx = _obs_index(f)
        author = _read_strings(f["obs"]["author_annotation"])
        harm = _read_strings(f["obs"]["harmonized_celltype"])
        week = f["obs"]["week"][:].astype(float)
        dataset = _read_strings(f["obs"]["dataset"])
    rows = {}
    for i, bc in enumerate(idx):
        ds = str(dataset[i])
        prefix = ds + "_"
        if not bc.startswith(prefix):
            continue
        src = bc[len(prefix) :]
        rows[src] = {
            "integrated_barcode": bc,
            "author_annotation": str(author[i]),
            "harmonized_celltype": str(harm[i]),
            "week": float(week[i]),
            "dataset": ds,
        }
    return rows


def fetal_source_meta():
    meta = {}
    with h5py.File(PATHS["stewart"], "r") as f:
        idx = _obs_index(f)
        donor = _read_strings(f["obs"]["donor_id"])
        for i, bc in enumerate(idx):
            meta[bc] = {"specimen": str(donor[i]), "source": "Stewart"}
    with h5py.File(PATHS["hochane"], "r") as f:
        idx = _obs_index(f)
        donor = _read_strings(f["obs"]["donor_id"])
        for i, bc in enumerate(idx):
            meta[bc] = {"specimen": str(donor[i]), "source": "Hochane"}
    with h5py.File(PATHS["tran"], "r") as f:
        idx = _obs_index(f)
        week = _read_strings(f["obs"]["week"])
        for i, bc in enumerate(idx):
            w = str(week[i])
            meta[bc] = {"specimen": "Tran_" + w, "source": "Tran"}
    return meta


def build_symbol_maps(shared_symbols: list[str]):
    """Map adult ensembl / fetal source columns onto shared symbol positions."""
    sym_index = {s: i for i, s in enumerate(shared_symbols)}
    n = len(shared_symbols)

    # Adult: var_names = ensembl, symbols column
    with h5py.File(PATHS["adult"], "r") as f:
        ens = _var_index(f)
        sym = _read_strings(f["var"]["symbols"])
    adult_gmap = np.full(len(ens), -1, dtype=np.int32)
    ens_to_sym = {}
    for i, (e, s) in enumerate(zip(ens, sym)):
        s = str(s).strip()
        if s in sym_index and s not in ens_to_sym.values():
            # first occurrence of symbol wins (matches make_unique_symbol_index)
            pass
        j = sym_index.get(s)
        if j is not None and adult_gmap[i] < 0:
            # only first column mapping to a shared symbol position
            if not any(adult_gmap == j):
                adult_gmap[i] = j
                ens_to_sym[str(e)] = s

    # Rebuild adult map carefully: unique symbols → first ensembl column
    adult_gmap = np.full(len(ens), -1, dtype=np.int32)
    taken = set()
    for i, s in enumerate(clean_names(sym)):
        j = sym_index.get(s)
        if j is None or j in taken:
            continue
        adult_gmap[i] = j
        taken.add(j)
        ens_to_sym[str(ens[i])] = s

    # Stewart / Hochane: ensembl var + gene_symbol
    def ensembl_gmap(path):
        with h5py.File(path, "r") as f:
            var = _var_index(f)
            if "gene_symbol" in f["var"]:
                symbols = _read_strings(f["var"]["gene_symbol"])
            else:
                symbols = np.array([ens_to_sym.get(str(e), "") for e in var])
        gmap = np.full(len(var), -1, dtype=np.int32)
        taken = set()
        for i, s in enumerate(clean_names(symbols)):
            j = sym_index.get(s)
            if j is None or j in taken:
                # also try ensembl→symbol via adult map
                if j is None:
                    s2 = ens_to_sym.get(str(var[i]), "")
                    j = sym_index.get(s2)
                if j is None or j in taken:
                    continue
            gmap[i] = j
            taken.add(j)
        return gmap

    # Tran: symbols as var_names
    with h5py.File(PATHS["tran"], "r") as f:
        tran_var = _var_index(f)
    tran_gmap = np.full(len(tran_var), -1, dtype=np.int32)
    taken = set()
    for i, s in enumerate(clean_names(tran_var)):
        j = sym_index.get(s)
        if j is None or j in taken:
            continue
        tran_gmap[i] = j
        taken.add(j)

    # Organoid: symbols as var_names
    with h5py.File(PATHS["org_counts"], "r") as f:
        org_var = _var_index(f)
    org_gmap = np.full(len(org_var), -1, dtype=np.int32)
    taken = set()
    for i, s in enumerate(clean_names(org_var)):
        j = sym_index.get(s)
        if j is None or j in taken:
            continue
        org_gmap[i] = j
        taken.add(j)

    stewart_gmap = ensembl_gmap(PATHS["stewart"])
    hochane_gmap = ensembl_gmap(PATHS["hochane"])
    maps = {
        "adult": adult_gmap,
        "stewart": stewart_gmap,
        "hochane": hochane_gmap,
        "tran": tran_gmap,
        "organoid": org_gmap,
        "n_genes": n,
        "n_mapped": {
            "adult": int((adult_gmap >= 0).sum()),
            "stewart": int((stewart_gmap >= 0).sum()),
            "hochane": int((hochane_gmap >= 0).sum()),
            "tran": int((tran_gmap >= 0).sum()),
            "organoid": int((org_gmap >= 0).sum()),
        },
    }
    return maps


def _extract_h5_csr_selected(
    path: Path,
    group: str,
    keep_mask: np.ndarray,
    gmap: np.ndarray,
    n_genes: str | int,
    obs_builder,
    label: str,
    chunk: int = 20000,
) -> ad.AnnData:
    """Stream selected rows from an h5 CSR into a shared-gene CSR AnnData."""
    n_genes = int(n_genes)
    rows_i, rows_j, rows_v = [], [], []
    obs_rows = []
    r = 0
    t0 = time.time()
    with h5py.File(path, "r") as f:
        for start, end, ind, dat, local in _iter_csr_chunks(f, group, chunk=chunk):
            for i, row in enumerate(range(start, end)):
                if not keep_mask[row]:
                    continue
                a = int(local[i])
                b = int(local[i + 1])
                collapsed = _collapse_row(ind[a:b], dat[a:b], gmap, n_genes)
                meta = obs_builder(row)
                if collapsed is not None:
                    nz_i, nz_v = collapsed
                    rows_i.append(np.full(len(nz_i), r, dtype=np.int32))
                    rows_j.append(nz_i)
                    rows_v.append(nz_v)
                else:
                    # empty row still kept for metadata integrity
                    pass
                obs_rows.append(meta)
                r += 1
            if (end // chunk) % 5 == 0:
                logger.info(
                    "%s: scanned %d kept %d (%.0fs)",
                    label,
                    end,
                    r,
                    time.time() - t0,
                )

    logger.info("%s: DONE kept %d cells in %.0fs", label, r, time.time() - t0)
    if r == 0:
        raise RuntimeError(f"{label}: no cells extracted")

    if rows_i:
        X = sp.csr_matrix(
            (
                np.concatenate(rows_v),
                (np.concatenate(rows_i), np.concatenate(rows_j)),
            ),
            shape=(r, n_genes),
            dtype=np.float32,
        )
    else:
        X = sp.csr_matrix((r, n_genes), dtype=np.float32)

    obs = pd.DataFrame(obs_rows)
    obs.index = [f"{label}_{i}" for i in range(r)]
    return X, obs


def _remap_counts_to_shared(adata: ad.AnnData, shared_symbols: list[str], label: str) -> ad.AnnData:
    """Reorder/pad counts matrix to shared_symbols gene order (CSR index remap).

    Avoids fancy column-indexing of the full matrix (too slow/RAM-heavy for ~850k cells).
    """
    n_obs = adata.n_obs
    n_genes = len(shared_symbols)
    shared_pos = {s: i for i, s in enumerate(shared_symbols)}
    col_lookup = np.asarray(
        [shared_pos.get(str(s), -1) for s in adata.var_names], dtype=np.int32
    )
    n_present = int((col_lookup >= 0).sum())
    logger.info(
        "%s gene remap: %d/%d source cols map into shared (%d shared missing→0)",
        label,
        n_present,
        n_genes,
        n_genes - n_present,
    )
    sys.stdout.flush()

    X_src = as_csr(adata.layers["counts"] if "counts" in adata.layers else adata.X)
    if n_present == n_genes and X_src.shape[1] == n_genes and list(adata.var_names) == shared_symbols:
        X_full = X_src
    elif n_present == 0:
        X_full = sp.csr_matrix((n_obs, n_genes), dtype=np.float32)
    else:
        # Drop nnz whose source column is unmapped, then remap column indices.
        t0 = time.time()
        mapped = col_lookup[X_src.indices]
        keep = mapped >= 0
        if keep.all():
            new_indices = mapped
            new_data = X_src.data.astype(np.float32, copy=False)
            new_indptr = X_src.indptr
        else:
            # rebuild indptr after dropping unmapped nnz
            new_data = X_src.data[keep].astype(np.float32, copy=False)
            new_indices = mapped[keep]
            row_keep = np.add.reduceat(keep.astype(np.int32), X_src.indptr[:-1])
            # handle empty trailing rows if last indptr equals len
            if len(row_keep) < n_obs:
                row_keep = np.pad(row_keep, (0, n_obs - len(row_keep)))
            new_indptr = np.empty(n_obs + 1, dtype=np.int32)
            new_indptr[0] = 0
            np.cumsum(row_keep, out=new_indptr[1:])
        X_full = sp.csr_matrix(
            (new_data, new_indices, new_indptr),
            shape=(n_obs, n_genes),
            dtype=np.float32,
        )
        logger.info("%s CSR remap done in %.1fs (nnz=%d)", label, time.time() - t0, X_full.nnz)
        sys.stdout.flush()

    out = ad.AnnData(
        X=X_full,
        obs=adata.obs.copy(),
        var=pd.DataFrame(index=pd.Index(shared_symbols, name="gene_symbol")),
    )
    # Share matrix to avoid doubling peak RAM on ~600k-cell adult.
    out.layers["counts"] = X_full
    return out


def prepare_adult(shared_symbols: list[str], adult_gmap: np.ndarray) -> ad.AnnData:
    out = OUT["reference"] / "adult_counts_shared.h5ad"
    if checkpoint_valid(
        out, ["fine_annotation", "sample_id", "donor_id"]
    ):
        # Backed-only check — avoid loading ~600k cells just to discard them.
        adata = sc.read_h5ad(out, backed="r")
        ok = list(adata.var_names) == shared_symbols and "counts" in adata.layers
        shape = adata.shape
        try:
            adata.file.close()
        except Exception:
            pass
        if ok:
            logger.info("Validated adult checkpoint (backed): %s", shape)
            return None
        logger.info("Adult checkpoint gene mismatch; rebuilding.")

    # Always extract from the raw HCKA atlas (no precomputed sibling-project objects).
    # Stream from backed mode in chunks — loading 599k cells fully OOMs on login node.
    require_file(PATHS["adult"], "adult HCKA")
    logger.info("Opening adult HCKA (backed): %s", PATHS["adult"])
    source = sc.read_h5ad(PATHS["adult"], backed="r")
    logger.info("Adult backed n_obs=%s n_vars=%s", source.n_obs, source.n_vars)

    disease = source.obs["disease"].astype(str).str.strip().str.lower()
    condition = (
        source.obs["sampled_site_condition"].astype(str).str.strip().str.lower()
    )
    keep = (
        disease.eq("normal") & condition.isin(["healthy", "adjacent"])
    ).to_numpy()
    labels = source.obs["fine_annotation"].astype(str).str.strip()
    keep &= ~labels.isin(["", "nan", "None", "NA", "NaN"])
    selected = np.flatnonzero(keep)
    logger.info(
        "Adult cells selected (normal + healthy/adjacent): %s",
        f"{len(selected):,}",
    )
    sys.stdout.flush()

    n_genes = len(shared_symbols)
    col_for_shared = np.full(n_genes, -1, dtype=np.int64)
    for col, j in enumerate(adult_gmap):
        if j >= 0 and col_for_shared[j] < 0:
            col_for_shared[j] = col
    present = col_for_shared >= 0
    present_cols = col_for_shared[present]
    present_names = [shared_symbols[i] for i in np.flatnonzero(present)]

    ref = extract_backed_counts(
        source=source,
        row_indices=selected,
        column_indices=present_cols,
        output_var_names=present_names,
        label="Adult HCKA",
        logger=logger,
        chunk_size=2000,
    )
    try:
        source.file.close()
    except Exception:
        pass
    ref = _remap_counts_to_shared(ref, shared_symbols, "Adult HCKA pad")

    keep_cols = [
        c
        for c in [
            "fine_annotation",
            "broad_annotation",
            "sample_id",
            "donor_id",
            "disease",
            "sampled_site_condition",
            "sex--cell_ontology_term",
            "assay",
            "reference_condition",
            "age_range",
            "Age",
            "age",
        ]
        if c in ref.obs.columns
    ]
    ref.obs = ref.obs[keep_cols].copy()
    ref.obs["fine_annotation"] = ref.obs["fine_annotation"].astype(str)
    if "sample_id" not in ref.obs.columns and "batch" in ref.obs.columns:
        ref.obs["sample_id"] = ref.obs["batch"].astype(str)
    ref.obs["sample_id"] = ref.obs["sample_id"].astype(str)
    if "donor_id" in ref.obs.columns:
        ref.obs["donor_id"] = ref.obs["donor_id"].astype(str)
    if "sampled_site_condition" in ref.obs.columns:
        ref.obs["reference_condition"] = (
            ref.obs["sampled_site_condition"].astype(str).str.lower()
        )
    ref.var["gene_symbol"] = shared_symbols
    ref.uns["reference_selection"] = {
        "disease": "normal",
        "sampled_site_condition": ["healthy", "adjacent"],
        "n_cells": int(ref.n_obs),
        "n_genes": int(ref.n_vars),
        "seed": SEED,
        "source": "extracted_from_raw_HCKA",
    }
    ref.write_h5ad(out, compression="gzip")
    logger.info("Saved adult: %s %s", out, ref.shape)
    sys.stdout.flush()
    return ref


def prepare_fetal(shared_symbols: list[str], maps: dict) -> ad.AnnData:
    out = OUT["reference"] / "fetal_counts_shared.h5ad"
    if checkpoint_valid(
        out, ["author_annotation", "harmonized_celltype", "specimen", "dataset"]
    ):
        adata = sc.read_h5ad(out, backed="r")
        ok = list(adata.var_names) == shared_symbols and "counts" in adata.layers
        shape = adata.shape
        try:
            adata.file.close()
        except Exception:
            pass
        if ok:
            logger.info("Validated fetal checkpoint (backed): %s", shape)
            return None
        logger.info("Fetal checkpoint gene mismatch; rebuilding.")

    for k in ("fetal_int", "stewart", "tran", "hochane"):
        require_file(PATHS[k], k)

    flab = load_fetal_label_table()
    fmeta = fetal_source_meta()
    logger.info("Fetal integrated labelled barcodes: %d", len(flab))

    n_genes = len(shared_symbols)
    all_X = []
    all_obs = []

    sources = [
        ("Stewart", PATHS["stewart"], "raw/X", maps["stewart"]),
        ("Tran", PATHS["tran"], "layers/counts", maps["tran"]),
        ("Hochane", PATHS["hochane"], "raw/X", maps["hochane"]),
    ]

    for source_name, path, group, gmap in sources:
        with h5py.File(path, "r") as f:
            idx = _obs_index(f)
        keep = np.zeros(len(idx), dtype=bool)
        for i, bc in enumerate(idx):
            if bc in flab and flab[bc]["dataset"] == source_name:
                keep[i] = True
        n_keep = int(keep.sum())
        logger.info("%s: %d/%d cells in integrated weeks 9–17", source_name, n_keep, len(idx))

        def obs_builder(row, _idx=idx, _src=source_name):
            bc = _idx[row]
            lab = flab[bc]
            meta = fmeta.get(bc, {"specimen": "NA", "source": _src})
            return {
                "source_barcode": bc,
                "integrated_barcode": lab["integrated_barcode"],
                "author_annotation": lab["author_annotation"],
                "harmonized_celltype": lab["harmonized_celltype"],
                "week": lab["week"],
                "dataset": lab["dataset"],
                "specimen": str(meta.get("specimen", "NA")),
            }

        X, obs = _extract_h5_csr_selected(
            path=path,
            group=group,
            keep_mask=keep,
            gmap=gmap,
            n_genes=n_genes,
            obs_builder=obs_builder,
            label=f"Fetal_{source_name}",
        )
        all_X.append(X)
        all_obs.append(obs)
        del X, obs
        gc.collect()

    X = sp.vstack(all_X, format="csr", dtype=np.float32)
    obs = pd.concat(all_obs, axis=0, ignore_index=True)
    obs.index = [f"fetal_{i}" for i in range(len(obs))]
    var = pd.DataFrame(
        {"gene_symbol": shared_symbols},
        index=pd.Index(shared_symbols, name="gene_symbol"),
    )
    fetal = ad.AnnData(X=X, obs=obs, var=var)
    fetal.layers["counts"] = fetal.X.copy()
    fetal.uns["reference_selection"] = {
        "weeks": "9-17",
        "datasets": ["Stewart", "Tran", "Hochane"],
        "label_key": "author_annotation",
        "batch_key": "specimen",
        "n_cells": int(fetal.n_obs),
        "n_genes": int(fetal.n_vars),
        "seed": SEED,
    }
    fetal.write_h5ad(out, compression="gzip")
    logger.info("Saved fetal: %s %s", out, fetal.shape)
    return fetal


def prepare_organoid(shared_symbols: list[str], org_gmap: np.ndarray) -> ad.AnnData:
    out = OUT["query"] / "organoid_counts_shared.h5ad"
    if checkpoint_valid(out, ["Level_1", "Level_2", "Level_3", "sample_id"]):
        adata = sc.read_h5ad(out, backed="r")
        ok = list(adata.var_names) == shared_symbols and "counts" in adata.layers
        shape = adata.shape
        try:
            adata.file.close()
        except Exception:
            pass
        if ok:
            logger.info("Validated organoid checkpoint (backed): %s", shape)
            return None
        logger.info("Organoid checkpoint gene mismatch; rebuilding.")

    require_file(PATHS["org_counts"], "organoid counts")
    require_file(PATHS["org_labels"], "organoid labels")

    # Labels by barcode (same order expected; match explicitly)
    with h5py.File(PATHS["org_labels"], "r") as fl:
        lab_bc = _obs_index(fl)
        level1 = _read_strings(fl["obs"]["Level_1"])
        level2 = _read_strings(fl["obs"]["Level_2"])
        level3 = _read_strings(fl["obs"]["Level_3"])
        sample_lab = (
            _read_strings(fl["obs"]["sample_id"])
            if "sample_id" in fl["obs"]
            else None
        )
    lab_map = {
        bc: {
            "Level_1": str(level1[i]),
            "Level_2": str(level2[i]),
            "Level_3": str(level3[i]),
            "sample_id_labels": str(sample_lab[i]) if sample_lab is not None else None,
        }
        for i, bc in enumerate(lab_bc)
    }

    n_genes = len(shared_symbols)
    col_for_shared = np.full(n_genes, -1, dtype=np.int64)
    for col, j in enumerate(org_gmap):
        if j >= 0 and col_for_shared[j] < 0:
            col_for_shared[j] = col
    present = col_for_shared >= 0
    present_cols = col_for_shared[present]
    present_names = [shared_symbols[i] for i in np.flatnonzero(present)]
    logger.info(
        "Organoid genes present: %d/%d", int(present.sum()), n_genes
    )

    source = sc.read_h5ad(PATHS["org_counts"], backed="r")
    all_rows = np.arange(source.n_obs, dtype=np.int64)
    query = extract_backed_counts(
        source=source,
        row_indices=all_rows,
        column_indices=present_cols,
        output_var_names=present_names,
        label="Organoid",
        logger=logger,
    )
    # barcodes from counts object
    with h5py.File(PATHS["org_counts"], "r") as fc:
        count_bc = _obs_index(fc)
    source.file.close()

    if list(query.var_names) != shared_symbols:
        logger.info("Padding organoid genes to shared order via CSR remap…")
        query = _remap_counts_to_shared(query, shared_symbols, "Organoid pad")

    # Attach labels by barcode (vectorized where possible)
    if len(count_bc) != query.n_obs:
        raise RuntimeError(
            f"Barcode length {len(count_bc)} != n_obs {query.n_obs}"
        )
    logger.info("Attaching organoid Level_1/2/3 labels for %d cells (vectorized)…", query.n_obs)
    sys.stdout.flush()
    t_lab = time.time()
    lab_df = pd.DataFrame.from_dict(lab_map, orient="index")
    lab_df.index = lab_df.index.astype(str)
    bc_s = pd.Index(np.asarray(count_bc, dtype=object).astype(str), name="barcode")
    aligned = lab_df.reindex(bc_s)
    n_miss = int(aligned["Level_1"].isna().sum()) if "Level_1" in aligned.columns else len(bc_s)
    if n_miss:
        logger.warning("Organoid barcodes missing labels: %d", n_miss)
        aligned["Level_1"] = aligned["Level_1"].fillna("NA")
        aligned["Level_2"] = aligned["Level_2"].fillna("NA")
        aligned["Level_3"] = aligned["Level_3"].fillna("NA")

    if "sample_id" in query.obs.columns:
        sample_fallback = query.obs["sample_id"].astype(str).to_numpy()
    else:
        sample_fallback = np.full(query.n_obs, "NA", dtype=object)
    if "sample_id_labels" in aligned.columns:
        sid = aligned["sample_id_labels"].astype(object).to_numpy()
        miss_sid = pd.isna(sid) | (sid.astype(str) == "None")
        sid = np.where(miss_sid, sample_fallback, sid.astype(str))
    else:
        sid = sample_fallback

    query.obs["Level_1"] = pd.Categorical(aligned["Level_1"].astype(str).to_numpy())
    query.obs["Level_2"] = pd.Categorical(aligned["Level_2"].astype(str).to_numpy())
    query.obs["Level_3"] = pd.Categorical(aligned["Level_3"].astype(str).to_numpy())
    query.obs["sample_id"] = pd.Categorical(sid.astype(str))
    query.obs["barcode"] = np.asarray(count_bc, dtype=object)
    query.obs.index = pd.Index(np.asarray(count_bc, dtype=object), name="barcode")
    query.var["gene_symbol"] = shared_symbols
    logger.info("Label attach done in %.1fs", time.time() - t_lab)
    sys.stdout.flush()

    logger.info("Writing organoid checkpoint (no gzip; %s)…", query.shape)
    sys.stdout.flush()
    query.write_h5ad(out, compression=None)
    logger.info("Saved organoid: %s %s", out, query.shape)
    sys.stdout.flush()
    return query


def main():
    t0 = time.time()
    np.random.seed(SEED)

    source_keys = (
        "adult",
        "fetal_int",
        "stewart",
        "tran",
        "hochane",
        "org_counts",
        "org_labels",
    )
    for key in source_keys:
        require_file(PATHS[key], key)
    require_file(
        GENE_SPACE_PATH,
        "gene_space.tsv (run 00_build_gene_space.py first)",
    )

    shared = load_shared_symbols()
    logger.info("Shared gene symbols (gene_space.tsv): %d", len(shared))
    sys.stdout.flush()

    maps = build_symbol_maps(shared)
    logger.info("Gene mapping counts: %s", maps["n_mapped"])
    save_json(
        {
            "n_shared_symbols": len(shared),
            "n_mapped": maps["n_mapped"],
            "gene_space": str(GENE_SPACE_PATH),
            "seed": SEED,
        },
        OUT["logs"] / "01_prepare_gene_map.json",
    )

    adult = prepare_adult(shared, maps["adult"])
    if adult is not None:
        del adult
    gc.collect()

    fetal = prepare_fetal(shared, maps)
    if fetal is not None:
        del fetal
    gc.collect()

    organoid = prepare_organoid(shared, maps["organoid"])
    if organoid is not None:
        del organoid
    gc.collect()

    shapes = {
        "adult": str(OUT["reference"] / "adult_counts_shared.h5ad"),
        "fetal": str(OUT["reference"] / "fetal_counts_shared.h5ad"),
        "organoid": str(OUT["query"] / "organoid_counts_shared.h5ad"),
        "n_genes": len(shared),
        "elapsed_sec": time.time() - t0,
    }
    for key, path in [
        ("adult_shape", OUT["reference"] / "adult_counts_shared.h5ad"),
        ("fetal_shape", OUT["reference"] / "fetal_counts_shared.h5ad"),
        ("organoid_shape", OUT["query"] / "organoid_counts_shared.h5ad"),
    ]:
        a = ad.read_h5ad(path, backed="r")
        shapes[key] = [int(a.n_obs), int(a.n_vars)]
        a.file.close()

    save_json(shapes, OUT["logs"] / "01_prepare_manifest.json")
    logger.info("Prepare complete in %.0fs: %s", time.time() - t0, shapes)
    sys.stdout.flush()


if __name__ == "__main__":
    try:
        main()
    except Exception:
        crash = OUT["logs"] / "01_prepare_crash.log"
        crash.write_text(traceback.format_exc())
        logger.exception("Prepare crashed; traceback in %s", crash)
        raise
