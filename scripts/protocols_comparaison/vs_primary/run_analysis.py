#!/usr/bin/env python
"""Protocol pairwise ΔNES vs adult/fetal primary"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "_lib"))

from kidney_utils import (  # noqa: E402
    FDR_GSEA,
    PAIRWISE_PROTOCOLS,
    kidney_go_ids,
    protocol_nes_kidney,
    transport_go_ids,
)
from lib_config import (  # noqa: E402
    DIRS,
    DOTPLOT_ORDER_L2,
    PATHS,
    PRIMARIES,
    PROTOCOLS_3,
    TARGET_CELLTYPES,
    ensure_dirs,
)


def compute_pairwise_matrix(
    gsea: pd.DataFrame,
    primary: str,
    cell_type: str,
    ontology: set[str],
    ontology_transport: set[str],
    top_terms: int = 40,
) -> pd.DataFrame | None:
    nes_cache: dict[str, pd.Series] = {}
    fdr_cache: dict[str, pd.Series] = {}
    for proto in PROTOCOLS_3:
        nes, fdr = protocol_nes_kidney(
            gsea, primary, cell_type, proto, ontology, ontology_transport
        )
        nes_cache[proto] = nes
        fdr_cache[proto] = fdr

    col_data: dict[str, dict[str, float]] = {lab: {} for lab, _, _ in PAIRWISE_PROTOCOLS}
    all_terms: set[str] = set()
    for lab, a, b in PAIRWISE_PROTOCOLS:
        sa, sb = nes_cache[a], nes_cache[b]
        fa, fb = fdr_cache[a], fdr_cache[b]
        for t in set(sa.index) | set(sb.index):
            f_a = float(fa.get(t, np.nan))
            f_b = float(fb.get(t, np.nan))
            ok = (np.isfinite(f_a) and f_a <= FDR_GSEA) or (
                np.isfinite(f_b) and f_b <= FDR_GSEA
            )
            if not ok:
                continue
            diff = float(sa.get(t, 0.0) - sb.get(t, 0.0))
            if diff == 0.0:
                continue
            col_data[lab][t] = diff
            all_terms.add(t)

    if not all_terms:
        return None
    piv = pd.DataFrame(
        {lab: pd.Series(col_data[lab]) for lab, _, _ in PAIRWISE_PROTOCOLS}
    ).fillna(0.0)
    piv["score"] = piv.abs().max(axis=1)
    piv = piv.sort_values("score", ascending=False).head(top_terms).drop(columns=["score"])
    if piv.empty or (piv.abs().to_numpy() == 0).all():
        return None
    return piv


def main() -> None:
    ensure_dirs()
    for p in DIRS["fig_pairwise"].glob("*.csv"):
        p.unlink()

    gsea_path = PATHS["gsea_all"]
    if not gsea_path.exists():
        raise SystemExit(f"Missing GSEA table: {gsea_path}")
    gsea = pd.read_csv(gsea_path)
    ontology = kidney_go_ids(PATHS["go_obo"])
    ontology_transport = transport_go_ids(PATHS["go_obo"])

    n_ok = 0
    for primary in PRIMARIES:
        present = set(gsea.loc[gsea["primary"] == primary, "cell_type"].astype(str))
        cts = [c for c in DOTPLOT_ORDER_L2 if c in present]
        cts += [c for c in TARGET_CELLTYPES if c in present and c not in cts]
        print(f"=== {primary}: {len(cts)} L2 types ===", flush=True)
        for ct in cts:
            safe = ct.replace("/", "-")
            piv = compute_pairwise_matrix(
                gsea, primary, ct, ontology, ontology_transport
            )
            if piv is None:
                print(f"  skip {primary}/{ct}", flush=True)
                continue
            out = DIRS["tab_pairwise"] / f"{primary}__{safe}_protocol_pairwise_kidney_heatmap.csv"
            piv.to_csv(out)
            print(f"  wrote {out.name}", flush=True)
            n_ok += 1
    print(f"Analysis done: {n_ok} matrices → {DIRS['tab_pairwise']}", flush=True)


if __name__ == "__main__":
    main()
