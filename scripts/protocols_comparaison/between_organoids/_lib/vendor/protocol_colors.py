#!/usr/bin/env python3
"""Shared differentiation-protocol colors for all clean_state figures.

Use these hex values everywhere protocols are colored (timeline, UMAPs,
composition / balance / maturity / calcium / Slide 12, etc.).
"""
from __future__ import annotations

# Canonical clean_state protocol palette
DIFF_PROTOCOL_COLORS: dict[str, str] = {
    "Morizane_modified": "#1F77B4",  # blue
    "Takasato": "#D62728",  # red (classical / bare Takasato; lineage scatter)
    "Takasato_modified": "#FF7F0E",  # orange
    "Freedman": "#2CA02C",  # green
    "Garreta_suspension": "#8C510A",  # brown
    "Low": "#FF69B4",  # pink
    "Hybrid_Takasato_Morizane": "#4B0082",  # dark purple
    "Hybrid_Takasato_Uchimura": "#F7C948",  # yellow
    "Uchimura": "#7F7F7F",  # grey
    "Vanslambrouck_2022": "#9ECAE1",  # light blue
}

# Bare Morizane maps to the same color as Morizane_modified
DIFF_PROTOCOL_COLORS["Morizane"] = DIFF_PROTOCOL_COLORS["Morizane_modified"]

DIFF_PROTOCOL_FALLBACK: list[str] = [
    "#9C755F",
    "#BAB0AC",
    "#86BCB6",
    "#F1CE63",
    "#C0A0C3",
    "#F4A6B5",
]


def normalize_protocol_key(protocol: str) -> str:
    return str(protocol).strip()


def protocol_color(protocol: str, other_idx: int = 0) -> str:
    """Return hex color for a protocol name (case-sensitive canonical keys)."""
    key = normalize_protocol_key(protocol)
    if key in DIFF_PROTOCOL_COLORS:
        return DIFF_PROTOCOL_COLORS[key]
    # case-insensitive fallback
    lower_map = {k.lower(): v for k, v in DIFF_PROTOCOL_COLORS.items()}
    if key.lower() in lower_map:
        return lower_map[key.lower()]
    return DIFF_PROTOCOL_FALLBACK[other_idx % len(DIFF_PROTOCOL_FALLBACK)]


def protocol_color_map(protocols: list[str]) -> dict[str, str]:
    """Build {protocol: hex} for an ordered list of protocol names."""
    out: dict[str, str] = {}
    other = 0
    for p in protocols:
        key = normalize_protocol_key(p)
        if key in DIFF_PROTOCOL_COLORS or key.lower() in {k.lower() for k in DIFF_PROTOCOL_COLORS}:
            out[key] = protocol_color(key)
        else:
            out[key] = protocol_color(key, other)
            other += 1
    return out


def color_list_for_categories(categories: list[str]) -> list[str]:
    """Palette list aligned with category order (for scanpy)."""
    colors = []
    other = 0
    known = {k.lower() for k in DIFF_PROTOCOL_COLORS}
    for cat in categories:
        key = normalize_protocol_key(cat)
        if key in DIFF_PROTOCOL_COLORS or key.lower() in known:
            colors.append(protocol_color(key))
        else:
            colors.append(protocol_color(key, other))
            other += 1
    return colors
