#!/usr/bin/env python
"""Between-organoid analysis: balance, composition, pairwise DEG → tables/."""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "_lib"))
sys.path.insert(0, str(HERE / "_lib" / "vendor"))

from lib_config import (  # noqa: E402
    DEG_FDR,
    DEG_LFC,
    DIRS,
    MIN_REPLICATES,
    PAIRWISE,
    PATHS,
    TARGET_CELLTYPES,
    WORKSPACE,
    ensure_dirs,
)
import _orig_balance as bal  # noqa: E402
import _orig_composition as comp  # noqa: E402
import _orig_deg as deg  # noqa: E402

bal.METADATA_CSV = PATHS["metadata_csv"]
bal.ANNOTATED = PATHS["annotated"]
bal.FIG_DIR = DIRS["fig_balance"]
bal.TAB_DIR = DIRS["tab_balance"]

ELLIPSE_SRC = (
    WORKSPACE
    / "panels-reannotated"
    / "category_04_protocol_comparison"
    / "01_protocol_balance_scatter"
    / "table"
    / "stroma_vs_nephron_domain_ellipses.csv"
)


def run_balance() -> None:
    print("=== 1/3 balance (nephron vs stroma) ===", flush=True)
    if os.environ.get("ALLOW_LOGIN_NODE", "1") != "1":
        bal._refuse_login_node()
    df_plot = bal.split_takasato_for_scatter(bal.build_dataset_balance_table())
    out = DIRS["tab_balance"] / "stroma_vs_nephron_by_dataset_protocol.csv"
    df_plot.to_csv(out, index=False)
    if ELLIPSE_SRC.exists():
        pd.read_csv(ELLIPSE_SRC).to_csv(
            DIRS["tab_balance"] / "stroma_vs_nephron_domain_ellipses.csv", index=False
        )
    print(f"  wrote {out.name} (n={len(df_plot)})", flush=True)


def run_composition() -> None:
    print("=== 2/3 composition ===", flush=True)
    frac = comp.sample_fractions(comp.load_obs())
    frac.to_csv(DIRS["tab_comp"] / "sample_level2_fractions.csv", index=False)
    elig = comp.eligible_fractions(frac, comp.MIN_CELLS_PER_TYPE)
    elig.to_csv(DIRS["tab_comp"] / "eligible_sample_level2_fractions.csv", index=False)
    tests = comp.anova_tests(elig)
    tests.to_csv(DIRS["tab_comp"] / "anova_composition_by_level2.csv", index=False)
    print(f"  fractions={len(frac)}  ANOVA types={len(tests)}", flush=True)


def run_deg() -> None:
    print("=== 3/3 pairwise protocol DEG ===", flush=True)
    summary_rows, top_rows = [], []
    for ct in TARGET_CELLTYPES:
        counts, meta = deg.load_organoid_pb(ct)
        if counts is None:
            print(f"  [skip] no PB for {ct}", flush=True)
            continue
        meta = deg.filter_qc(meta)
        print(f"  {ct}: {meta['protocol'].value_counts().to_dict()}", flush=True)
        for contrast, query_p, ctrl_p in PAIRWISE:
            m_q = meta[meta["protocol"] == query_p]
            m_c = meta[meta["protocol"] == ctrl_p]
            if len(m_q) < MIN_REPLICATES or len(m_c) < MIN_REPLICATES:
                continue
            m_use = pd.concat([m_q, m_c], axis=0).copy()
            m_use["group"] = np.where(m_use["protocol"] == query_p, "Query", "Control")
            outdir = DIRS["tab_deg"] / ct / contrast
            try:
                info = deg.run_edger(counts[m_use["sample"].tolist()], m_use, outdir)
            except Exception as exc:  # noqa: BLE001
                print(f"    {contrast}: FAILED {exc}", flush=True)
                continue
            summary_rows.append(
                {
                    "cell_type": ct,
                    "contrast": contrast,
                    "query": query_p,
                    "control": ctrl_p,
                    "n_query": info["n_query"],
                    "n_control": info["n_control"],
                    "n_genes_tested": info["n_genes_tested"],
                    "n_sig": info["n_sig"],
                    "n_sig_up": info["n_sig_up"],
                    "n_sig_down": info["n_sig_down"],
                }
            )
            sig_path = outdir / "deg_sig.tsv"
            if sig_path.exists():
                sig = pd.read_csv(sig_path, sep="\t")
                if len(sig):
                    top = sig.reindex(
                        sig["logFC"].abs().sort_values(ascending=False).index
                    ).head(25).copy()
                    top["cell_type"] = ct
                    top["contrast"] = contrast
                    top_rows.append(top)
            print(
                f"    {contrast}: sig={info['n_sig']} "
                f"(up={info['n_sig_up']}, down={info['n_sig_down']})",
                flush=True,
            )
    summary = pd.DataFrame(summary_rows)
    summary.to_csv(DIRS["tab_deg"] / "deg_pairwise_summary.csv", index=False)
    if top_rows:
        pd.concat(top_rows, ignore_index=True).to_csv(
            DIRS["tab_deg"] / "deg_pairwise_top25.csv", index=False
        )
    (DIRS["tab_deg"] / "00_insight_summary.md").write_text(
        f"Pairwise protocol DEG. FDR<{DEG_FDR}, |logFC|>{DEG_LFC}. "
        "Positive logFC = higher in the first protocol of the contrast.\n"
    )


def main() -> None:
    ensure_dirs()
    run_balance()
    run_composition()
    run_deg()
    print("Analysis done → tables/", flush=True)


if __name__ == "__main__":
    main()
