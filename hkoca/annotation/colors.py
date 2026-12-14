"""Fixed cell-type color palettes for Snapseed Level_1 / Level_2 / Level_3 plots."""

from __future__ import annotations

from functools import lru_cache

import yaml

from hkoca.config import celltype_colors_path

FALLBACK_COLOR = "#BBBBBB"


@lru_cache(maxsize=1)
def _load_palettes_yaml() -> dict:
    with open(celltype_colors_path(), encoding="utf-8") as fh:
        raw = yaml.safe_load(fh) or {}
    return raw


def _palette_from_yaml(key: str) -> dict[str, str]:
    raw = _load_palettes_yaml()
    block = raw.get(key) or {}
    return {str(k): str(v) for k, v in block.items()}


@lru_cache(maxsize=1)
def level1_color_map() -> dict[str, str]:
    return _palette_from_yaml("level1")


@lru_cache(maxsize=1)
def level2_color_map() -> dict[str, str]:
    return _palette_from_yaml("level2")


@lru_cache(maxsize=1)
def level3_color_map() -> dict[str, str]:
    return _palette_from_yaml("level3")


@lru_cache(maxsize=1)
def combined_color_map() -> dict[str, str]:
    merged: dict[str, str] = {}
    merged.update(level1_color_map())
    merged.update(level2_color_map())
    merged.update(level3_color_map())
    return merged


def fallback_color() -> str:
    raw = _load_palettes_yaml()
    return str(raw.get("fallback") or FALLBACK_COLOR)


# Backward-compatible module-level names (lazy via functions at import time).
LEVEL1_COLOR_MAP = level1_color_map()
LEVEL2_COLOR_MAP = level2_color_map()
LEVEL3_COLOR_MAP = level3_color_map()
_COMBINED_COLOR_MAP = combined_color_map()


_UNASSIGNED = {"", "unassigned", "na", "nan", "none"}


def extra_colors() -> list[str]:
    return [str(c) for c in (_load_palettes_yaml().get("extra") or [])]


def _normalize_label(label: str) -> str:
    return str(label).strip()


def _palette_color(label: str, palette: dict[str, str]) -> str | None:
    key = _normalize_label(label)
    for candidate in (key, key.replace(" ", "_"), key.replace("_", " ")):
        if candidate in palette:
            return palette[candidate]
    return None


def lookup_color(label: str, palette: dict[str, str]) -> str:
    """Resolve a label to a hex color; try space/underscore variants."""
    return _palette_color(label, palette) or fallback_color()


def colors_for_labels(labels, palette: dict[str, str] | None) -> dict[str, str]:
    """Map labels to colors: fixed palette first, then distinct ``extra`` colors.

    Labels missing from the palette (e.g. non-kidney cell types) receive unused
    ``extra`` colors in sorted order; unassigned labels stay fallback grey.
    """
    palette = palette or {}
    out: dict[str, str] = {}
    for lab in labels:
        color = _palette_color(lab, palette)
        if color:
            out[lab] = color
    used = {c.lower() for c in out.values()}
    pool = [c for c in extra_colors() if c.lower() not in used] or extra_colors()
    i = 0
    for lab in sorted(l for l in labels if l not in out):
        if _normalize_label(lab).lower() in _UNASSIGNED or not pool:
            out[lab] = fallback_color()
        else:
            out[lab] = pool[i % len(pool)]
            i += 1
    return out


def palette_for_obs_key(color_key: str) -> dict[str, str] | None:
    """Return the fixed palette for a Snapseed obs column, or None for Leiden/etc."""
    key = str(color_key)
    if key.startswith("Level_1_") or key == "Level_1":
        return LEVEL1_COLOR_MAP
    if key.startswith("Level_2_") or key == "Level_2":
        return LEVEL2_COLOR_MAP
    if key.startswith("Level_3_") or key == "Level_3":
        return LEVEL3_COLOR_MAP
    if key.startswith("Level_latest_") or key in {"Level_latest", "Level_3_latest"}:
        return _COMBINED_COLOR_MAP
    return None
