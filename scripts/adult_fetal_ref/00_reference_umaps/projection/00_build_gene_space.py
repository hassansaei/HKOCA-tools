#!/usr/bin/env python
"""Build the shared gene space for local scVI / scANVI mapping.

Computes the three-way Ensembl/symbol intersection used for adult, fetal, and
organoid count remapping (~9k genes):

  adult ∩ Stewart ∩ Hochane ∩ Tran ∩ organoid


Outputs:
  00_gene_space/gene_space.tsv
  00_gene_space/gene_space_manifest.json
"""
from __future__ import annotations

import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lib_projection import (  # noqa: E402
    GENE_SPACE_PATH,
    OUT,
    PATHS,
    SEED,
    clean_names,
    ensure_dirs,
    make_unique_symbol_index,
    require_file,
    save_json,
    setup_logging,
)

logger = setup_logging("00_build_gene_space")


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


def build_symbol_to_ensembl() -> tuple[dict[str, str], list[str], set[str]]:
    """Map symbol → Ensembl using adult / Stewart / Hochane; drop ambiguous."""
    sym2: dict[str, set[str]] = {}

    def add(sym: str, ens: str, allowed: set[str] | None = None):
        sym = str(sym).strip()
        ens = str(ens).strip()
        if not sym or sym.lower() in {"nan", "none", "na"}:
            return
        if not ens or ens.lower() in {"nan", "none", "na"}:
            return
        if allowed is not None and ens not in allowed:
            return
        sym2.setdefault(sym, set()).add(ens)

    with h5py.File(PATHS["adult"], "r") as f:
        ens = _var_index(f)
        adult_set = set(ens.tolist())
        sym = _read_strings(f["var"]["symbols"])
        for e, s in zip(ens, sym):
            add(str(s), str(e), adult_set)

    for key in ("stewart", "hochane"):
        with h5py.File(PATHS[key], "r") as f:
            ens = _var_index(f)
            if "gene_symbol" not in f["var"]:
                continue
            sym = _read_strings(f["var"]["gene_symbol"])
            for e, s in zip(ens, sym):
                add(str(s), str(e), None)

    ambiguous = sorted(s for s, v in sym2.items() if len(v) > 1)
    clean = {s: next(iter(v)) for s, v in sym2.items() if len(v) == 1}
    return clean, ambiguous, adult_set


def gene_space(sym2ens: dict[str, str]) -> tuple[list[str], list[str], dict]:
    """Ensembl IDs present in adult ∩ Stewart ∩ Hochane ∩ Tran ∩ organoid."""
    with h5py.File(PATHS["adult"], "r") as f:
        adult = set(_var_index(f).tolist())
    with h5py.File(PATHS["stewart"], "r") as f:
        stewart = set(_var_index(f).tolist()) & adult
    with h5py.File(PATHS["hochane"], "r") as f:
        hochane = set(_var_index(f).tolist()) & adult
    with h5py.File(PATHS["tran"], "r") as f:
        tran_sym = _var_index(f)
        tran = {sym2ens[s] for s in clean_names(tran_sym) if s in sym2ens}
    with h5py.File(PATHS["org_counts"], "r") as f:
        org_sym = _var_index(f)
        org = {sym2ens[s] for s in clean_names(org_sym) if s in sym2ens}

    shared_ens = sorted(adult & stewart & hochane & tran & org)

    # Prefer adult symbol labels for the shared Ensembl set
    ens2sym = {e: s for s, e in sym2ens.items()}
    with h5py.File(PATHS["adult"], "r") as f:
        ens = _var_index(f)
        sym = _read_strings(f["var"]["symbols"])
        for e, s in zip(ens, sym):
            ens2sym[str(e)] = str(s)

    symbols = [ens2sym.get(e, e) for e in shared_ens]
    # Keep first occurrence if any symbol collision remains
    symbols, keep_idx = make_unique_symbol_index(symbols)
    shared_ens = [shared_ens[i] for i in keep_idx]

    stats = {
        "n_adult": len(adult),
        "n_stewart_in_adult": len(stewart),
        "n_hochane_in_adult": len(hochane),
        "n_tran_mapped": len(tran),
        "n_organoid_mapped": len(org),
        "n_shared": len(shared_ens),
        "n_organoid_var": int(len(org_sym)),
        "n_tran_var": int(len(tran_sym)),
    }
    return shared_ens, symbols, stats


def main() -> None:
    ensure_dirs()
    OUT["gene_space"].mkdir(parents=True, exist_ok=True)

    for key in ("adult", "stewart", "hochane", "tran", "org_counts"):
        require_file(PATHS[key], key)

    sym2ens, ambiguous, _adult_set = build_symbol_to_ensembl()
    logger.info(
        "Symbol map: %d unique; %d ambiguous dropped",
        len(sym2ens),
        len(ambiguous),
    )

    shared_ens, symbols, gstats = gene_space(sym2ens)
    logger.info("Shared genes (adult∩fetal-sources∩organoid): %d %s", len(symbols), gstats)

    out_tsv = GENE_SPACE_PATH
    pd.DataFrame(
        {
            "ensembl": shared_ens,
            "symbol": symbols,
        }
    ).to_csv(out_tsv, sep="\t", index=False)
    logger.info("Wrote %s (%d genes)", out_tsv, len(symbols))

    manifest = {
        "seed": SEED,
        "method": (
            "Three-way intersection: adult ∩ Stewart ∩ Hochane ∩ Tran ∩ organoid "
            "(unique symbols; ambiguous dropped). Same gene order for adult and "
            "fetal scANVI prepare/train."
        ),
        "ambiguous_symbols_dropped": ambiguous,
        "n_ambiguous_dropped": len(ambiguous),
        "n_shared_genes": len(symbols),
        "gene_stats": gstats,
        "gene_space": str(out_tsv),
        "sources": {
            k: str(PATHS[k])
            for k in ("adult", "stewart", "hochane", "tran", "org_counts")
        },
    }
    save_json(manifest, OUT["gene_space"] / "gene_space_manifest.json")
    save_json(manifest, OUT["logs"] / "00_build_gene_space_manifest.json")
    logger.info("Gene space ready: %d genes → %s", len(symbols), out_tsv)


if __name__ == "__main__":
    main()
