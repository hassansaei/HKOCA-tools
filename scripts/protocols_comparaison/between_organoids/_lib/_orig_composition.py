#!/usr/bin/env python
"""Level_2 composition across Morizane / Takasato / Freedman (ANOVA + plots)."""
from __future__ import annotations

import sys
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lib_config import (  # noqa: E402
    DIRS,
    PATHS,
    PROTOCOL_COLORS,
    PROTOCOLS_3,
    apply_fig_style,
    ensure_dirs,
    merge_protocol,
    read_h5_obs_col,
)

apply_fig_style()

MIN_CELLS_PER_TYPE = 50
PAIR_LEVELS = [(0, 1), (1, 2), (0, 2)]
PANEL_ORDER = [
    "Nephron_progenitor_cells",
    "Podocytes",
    "Proximal_tubule",
    "S1",
    "S2",
    "S3",
    "Distal_tubule",
    "LOH",
    "Collecting_duct",
    "PEC-like",
    "Proliferative_nephron",
    "Proliferative_stroma",
    "Off_target_cells",
    "Endothelial_cells",
]


def load_obs() -> pd.DataFrame:
    with h5py.File(PATHS["organoid_counts"], "r") as f:
        df = pd.DataFrame(
            {
                "sample_id": read_h5_obs_col(f, "sample_id"),
                "Level_2": read_h5_obs_col(f, "Level_2"),
                "diff_protocol": read_h5_obs_col(f, "diff_protocol"),
            }
        )
    df["protocol"] = df["diff_protocol"].map(merge_protocol)
    df = df[df["protocol"].isin(PROTOCOLS_3)].copy()
    return df


def sample_fractions(df: pd.DataFrame) -> pd.DataFrame:
    counts = (
        df.groupby(["sample_id", "protocol", "Level_2"], observed=True)
        .size()
        .rename("n_cells")
        .reset_index()
    )
    tot = counts.groupby("sample_id")["n_cells"].transform("sum")
    counts["fraction"] = counts["n_cells"] / tot
    return counts


def eligible_fractions(frac: pd.DataFrame, min_cells: int = MIN_CELLS_PER_TYPE) -> pd.DataFrame:
    return frac.loc[frac["n_cells"] >= min_cells].copy()


def _bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order]
    adj = np.empty(n, dtype=float)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        val = ranked[i] * n / (i + 1)
        prev = min(prev, val)
        adj[order[i]] = prev
    return np.clip(adj, 0, 1)


def _p_to_stars(p: float) -> str:
    if not np.isfinite(p):
        return "ns"
    if p < 1e-4:
        return "****"
    if p < 1e-3:
        return "***"
    if p < 1e-2:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def _group_vals(elig: pd.DataFrame, ct: str) -> dict[str, np.ndarray]:
    return {
        p: elig.loc[
            (elig["Level_2"] == ct) & (elig["protocol"] == p), "fraction"
        ].to_numpy(dtype=float)
        for p in PROTOCOLS_3
    }


def anova_tests(elig: pd.DataFrame) -> pd.DataFrame:
    types = sorted(elig["Level_2"].unique())
    rows = []
    for ct in types:
        vals = _group_vals(elig, ct)
        groups = [vals[p] for p in PROTOCOLS_3 if len(vals[p]) >= 2]
        if len(groups) < 2:
            continue
        fstat, pval = stats.f_oneway(*groups)
        means = {
            f"mean_{p}": float(np.mean(vals[p])) if len(vals[p]) else np.nan
            for p in PROTOCOLS_3
        }
        row = {
            "Level_2": ct,
            "F": float(fstat),
            "pvalue": float(pval),
            "n_Morizane": int(len(vals["Morizane"])),
            "n_Takasato": int(len(vals["Takasato"])),
            "n_Freedman": int(len(vals["Freedman"])),
            **means,
        }
        pair_p = _tukey_pairwise(vals)
        for (i, j), p_ij in pair_p.items():
            a, b = PROTOCOLS_3[i], PROTOCOLS_3[j]
            row[f"p_{a}_vs_{b}"] = float(p_ij)
        rows.append(row)
    out = pd.DataFrame(rows)
    if len(out):
        out["padj"] = _bh_fdr(out["pvalue"].to_numpy(dtype=float))
        out = out.sort_values("padj")
    return out


def _tukey_pairwise(vals: dict[str, np.ndarray]) -> dict[tuple[int, int], float]:
    usable = [p for p in PROTOCOLS_3 if len(vals[p]) >= 2]
    if len(usable) < 2:
        return {}
    try:
        from statsmodels.stats.multicomp import pairwise_tukeyhsd

        y = np.concatenate([vals[p] for p in usable])
        g = np.concatenate([[p] * len(vals[p]) for p in usable])
        tukey = pairwise_tukeyhsd(y, g, alpha=0.05)
        df = pd.DataFrame(
            data=tukey._results_table.data[1:],
            columns=tukey._results_table.data[0],
        )
        res: dict[tuple[int, int], float] = {}
        for _, r in df.iterrows():
            g1, g2 = str(r["group1"]), str(r["group2"])
            if g1 not in PROTOCOLS_3 or g2 not in PROTOCOLS_3:
                continue
            i, j = PROTOCOLS_3.index(g1), PROTOCOLS_3.index(g2)
            if i > j:
                i, j = j, i
            res[(i, j)] = float(r["p-adj"])
        return res
    except Exception:
        raw = {}
        for i, j in PAIR_LEVELS:
            a, b = PROTOCOLS_3[i], PROTOCOLS_3[j]
            if len(vals[a]) < 2 or len(vals[b]) < 2:
                continue
            _, p = stats.ttest_ind(vals[a], vals[b], equal_var=False)
            raw[(i, j)] = float(p)
        if not raw:
            return {}
        keys = list(raw.keys())
        adj = _bh_fdr(np.array([raw[k] for k in keys], dtype=float))
        return {k: float(adj[t]) for t, k in enumerate(keys)}


def plot_mean_stacked(frac: pd.DataFrame, out_png: Path) -> None:
    mean_f = (
        frac.groupby(["protocol", "Level_2"], observed=True)["fraction"]
        .mean()
        .reset_index()
    )
    mat = mean_f.pivot(index="protocol", columns="Level_2", values="fraction").reindex(
        PROTOCOLS_3
    )
    mat = mat.fillna(0.0)
    order = mat.mean(axis=0).sort_values(ascending=False).index.tolist()
    mat = mat[order]

    fig, ax = plt.subplots(figsize=(10, 5))
    bottom = np.zeros(len(PROTOCOLS_3))
    cmap = plt.cm.tab20(np.linspace(0, 1, len(order)))
    for i, ct in enumerate(order):
        vals = mat[ct].to_numpy()
        ax.bar(PROTOCOLS_3, vals, bottom=bottom, label=ct, color=cmap[i], width=0.65)
        bottom += vals
    ax.set_ylabel("Mean cell-type fraction", fontsize=14)
    ax.set_xlabel("Protocol", fontsize=14)
    ax.set_title("Organoid Level_2 composition by protocol", fontsize=16)
    ax.set_ylim(0, 1.02)
    ax.legend(
        loc="center left",
        bbox_to_anchor=(1.02, 0.5),
        fontsize=10,
        frameon=False,
        ncol=1,
    )
    fig.tight_layout()
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)


def _annotate_pairwise(ax, data: list[np.ndarray], pair_p: dict[tuple[int, int], float]) -> None:
    finite = [d for d in data if len(d)]
    if not finite:
        ax.set_ylim(0, 1)
        return
    y_max = max(float(np.max(d)) for d in finite)
    span = max(y_max, 1e-3)

    sig_pairs = []
    for i, j in PAIR_LEVELS:
        p = pair_p.get((i, j), np.nan)
        stars = _p_to_stars(p)
        if stars == "ns":
            continue
        if len(data[i]) < 2 or len(data[j]) < 2:
            continue
        sig_pairs.append((i, j, stars))

    n_br = len(sig_pairs)
    head = 0.10 + 0.09 * max(n_br, 0)
    top = y_max * (1.0 + head) if y_max > 0 else head
    ax.set_ylim(0.0, top)

    if not sig_pairs:
        return

    step = (top - y_max) / (n_br + 1.35)
    h = step * 0.22
    for k, (i, j, stars) in enumerate(sig_pairs):
        x1, x2 = i + 1, j + 1
        yy = y_max + step * (k + 0.55)
        ax.plot([x1, x1, x2, x2], [yy, yy + h, yy + h, yy], lw=1.15, c="0.15")
        ax.text(
            (x1 + x2) / 2,
            yy + h,
            stars,
            ha="center",
            va="bottom",
            fontsize=12,
            fontstyle="normal",
            fontweight="normal",
        )


def _order_panels(top: list[str]) -> list[str]:
    preferred = [ct for ct in PANEL_ORDER if ct in top]
    rest = [ct for ct in top if ct not in preferred]
    return preferred + rest


def plot_fraction_boxplots(elig: pd.DataFrame, tests: pd.DataFrame, out_png: Path) -> None:
    if len(tests):
        ok = tests[
            (tests["n_Morizane"] >= 2)
            & (tests["n_Takasato"] >= 2)
            & (tests["n_Freedman"] >= 2)
        ].copy()
        if ok.empty:
            ok = tests[
                (tests[["n_Morizane", "n_Takasato", "n_Freedman"]] >= 2).sum(axis=1) >= 2
            ].copy()
        top = ok.sort_values("padj").head(8)["Level_2"].tolist()
        focus = _order_panels(top)
    else:
        focus = (
            elig.groupby("Level_2")["fraction"]
            .mean()
            .sort_values(ascending=False)
            .head(8)
            .index.tolist()
        )

    n = len(focus)
    ncols = 4
    nrows = int(np.ceil(max(n, 1) / ncols))
    fig, axes = plt.subplots(
        nrows,
        ncols,
        figsize=(5.0 * ncols, 5.2 * nrows),
        squeeze=False,
    )

    test_rows = tests.set_index("Level_2") if len(tests) else pd.DataFrame()

    for i, ct in enumerate(focus):
        ax = axes[i // ncols][i % ncols]
        data = [
            elig.loc[
                (elig["Level_2"] == ct) & (elig["protocol"] == p), "fraction"
            ].to_numpy(dtype=float)
            for p in PROTOCOLS_3
        ]
        xticklabels = [f"{p}\n(n={len(data[j])})" for j, p in enumerate(PROTOCOLS_3)]

        bp = ax.boxplot(
            data,
            tick_labels=xticklabels,
            patch_artist=True,
            showfliers=False,
            widths=0.55,
        )
        for patch, p in zip(bp["boxes"], PROTOCOLS_3):
            patch.set_facecolor(PROTOCOL_COLORS[p])
            patch.set_alpha(0.75)
            patch.set_linewidth(1.0)
        for whisker in bp["whiskers"]:
            whisker.set_linewidth(1.0)
        for med in bp["medians"]:
            med.set_color("0.15")
            med.set_linewidth(1.2)

        rng = np.random.default_rng(0)
        for j, _p in enumerate(PROTOCOLS_3):
            y = data[j]
            if len(y):
                ax.scatter(
                    np.full(len(y), j + 1) + rng.normal(0, 0.05, len(y)),
                    y,
                    s=18,
                    color="0.15",
                    alpha=0.45,
                    zorder=3,
                    linewidths=0,
                )

        pair_p: dict[tuple[int, int], float] = {}
        if ct in test_rows.index:
            row = test_rows.loc[ct]
            for ii, jj in PAIR_LEVELS:
                a, b = PROTOCOLS_3[ii], PROTOCOLS_3[jj]
                col = f"p_{a}_vs_{b}"
                if col in row.index and pd.notna(row[col]):
                    pair_p[(ii, jj)] = float(row[col])

        ax.set_title(ct.replace("_", " "), fontsize=14, pad=8)
        ax.set_ylabel("Fraction", fontsize=12)
        ax.tick_params(axis="x", labelsize=11)
        ax.tick_params(axis="y", labelsize=11)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        _annotate_pairwise(ax, data, pair_p)

    for j in range(i + 1, nrows * ncols):
        axes[j // ncols][j % ncols].axis("off")

    fig.suptitle("Sample-level cell-type fractions by protocol", fontsize=16, y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.97), h_pad=2.2, w_pad=1.4)
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    ensure_dirs()
    print("Loading organoid obs (3 major protocols)…", flush=True)
    df = load_obs()
    print(
        f"  cells={len(df):,}  samples={df['sample_id'].nunique()}  "
        f"protocols={df['protocol'].value_counts().to_dict()}",
        flush=True,
    )
    frac = sample_fractions(df)
    frac.to_csv(DIRS["tab_comp"] / "sample_level2_fractions.csv", index=False)

    elig = eligible_fractions(frac, MIN_CELLS_PER_TYPE)
    print(
        f"  eligible sample×type rows (≥{MIN_CELLS_PER_TYPE} cells): {len(elig):,}",
        flush=True,
    )

    tests = anova_tests(elig)
    tests.to_csv(DIRS["tab_comp"] / "anova_composition_by_level2.csv", index=False)
    print(f"  tested {len(tests)} Level_2 types (ANOVA)", flush=True)

    plot_mean_stacked(frac, DIRS["fig_comp"] / "mean_composition_stacked_by_protocol.png")
    plot_fraction_boxplots(
        elig, tests, DIRS["fig_comp"] / "fraction_boxplots_by_protocol.png"
    )
    print("Done composition.", flush=True)


if __name__ == "__main__":
    main()
