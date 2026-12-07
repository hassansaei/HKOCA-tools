"""Publication figure style for atlas_shortcut_new_start panels.

Rules:
- PNG only, dpi=300
- No bold text
- Same font family everywhere (DejaVu Sans)
- Relatively large fonts (+30% vs original baseline)
"""
from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib as mpl
import matplotlib.pyplot as plt

DPI = 300
FONT_FAMILY = "DejaVu Sans"
FONT_SCALE = 1.30

# Baseline → ×1.3
FS_TITLE = 31   # was 24
FS_LABEL = 21   # was 16
FS_TICK = 18    # was 14
FS_LEGEND = 18  # was 14
FS_GENE = 47    # was 36


def fs(size: float) -> float:
    """Scale a hardcoded font size by FONT_SCALE."""
    return float(size) * FONT_SCALE


SIZE = {
    "umap_square": (8.0, 8.0),
    "umap_with_cbar": (9.2, 8.0),
    "timeline": (9.0, 5.6),
    "feature_grid_4x4": (16.0, 14.4),
}

VDATASETS_LABEL = "vDatasets"


def apply() -> None:
    mpl.rcParams.update(
        {
            "figure.dpi": DPI,
            "savefig.dpi": DPI,
            "font.family": FONT_FAMILY,
            "font.sans-serif": [FONT_FAMILY, "Arial", "Helvetica", "sans-serif"],
            "font.weight": "normal",
            "axes.titleweight": "normal",
            "axes.labelweight": "normal",
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.titlesize": FS_TITLE,
            "axes.labelsize": FS_LABEL,
            "xtick.labelsize": FS_TICK,
            "ytick.labelsize": FS_TICK,
            "legend.fontsize": FS_LEGEND,
        }
    )


def demote_bold_text_artists(fig: Any = None) -> None:
    fig = fig or plt.gcf()
    for artist in fig.findobj(match=lambda x: hasattr(x, "set_fontweight")):
        try:
            artist.set_fontweight("normal")
        except Exception:
            pass
    for artist in fig.findobj(match=lambda x: hasattr(x, "set_fontfamily")):
        try:
            artist.set_fontfamily(FONT_FAMILY)
        except Exception:
            pass


def save_png(
    fig: Any,
    path: Path,
    *,
    pad_inches: float = 0.08,
    transparent: bool = False,
    facecolor: str | None = None,
    bbox_inches: str | None = "tight",
) -> Path:
    path = Path(path)
    if path.suffix.lower() != ".png":
        path = path.with_suffix(".png")
    path.parent.mkdir(parents=True, exist_ok=True)
    fc = "none" if transparent else (facecolor if facecolor is not None else "white")
    fig.savefig(
        path,
        dpi=DPI,
        bbox_inches=bbox_inches,
        pad_inches=pad_inches,
        facecolor=fc,
        transparent=transparent,
    )
    return path
