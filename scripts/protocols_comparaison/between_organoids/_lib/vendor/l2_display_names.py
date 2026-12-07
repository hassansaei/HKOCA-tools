"""Canonical Level_2 (+ off-target L3) display labels for atlas figures.

Use this everywhere so names stay identical across dotplots, consensus,
similarity, pathways, and pseudotime panels.
"""
from __future__ import annotations

# Data key → figure label (keep PEC-like; do not shorten to PEC)
L2_DISPLAY: dict[str, str] = {
    "Nephron_progenitor_cells": "NPC",
    "Podocytes": "Podocytes",
    "Proximal_tubule": "PT",
    "PEC-like": "PEC-like",
    "Distal_tubule": "DT",
    "LOH": "LOH",
    "Proliferative_nephron": "Prolif. nephron",
    "Proliferative_stroma": "Prolif. stroma",
    "S1": "S1",
    "S2": "S2",
    "S3": "S3",
    "Collecting_duct": "Collecting duct",
    "Endothelial_cells": "Endothelial",
    "Endodermal_cells": "Endodermal",
    "Muscle_progenitor_cells": "Muscle prog.",
    "Neural_progenitor_cells": "Neural prog.",
    "Glial_cells": "Glial",
    "Off_target_cells": "Off-target",
    "undifferentiated_pluripotent_cells": "Undiff",
    # Level_3 splits (if shown)
    "Precursor_podocytes": "Precursor podocytes",
    "Mature_podocytes": "Mature podocytes",
    "Dev_PT": "Dev PT",
}


def pretty_l2(name: str) -> str:
    s = str(name)
    if s in L2_DISPLAY:
        return L2_DISPLAY[s]
    return s.replace("_", " ")
