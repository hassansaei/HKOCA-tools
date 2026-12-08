"""Shared paths for the self-contained reannotation pipeline.

Everything lives under this Organization folder except the source integrated
atlas object (post scPoli, res2.0 annotation lineage).
"""
from __future__ import annotations

from pathlib import Path

# Workspace root (source atlas lives here).
ROOT = Path("/data-master/pure-workspace/labss/hmami/atlas_shortcut_new_start")

# This package directory.
HERE = Path(__file__).resolve().parent

# Input: clean scPoli integrated object (res2.0 annotation lineage). Never overwritten.
SRC_INT = ROOT / "scpoli_integrated_leiden_res2.0_clean.h5ad"

# All pipeline outputs stay beside this package (never overwrite SRC_INT).
OUT_DIR = HERE / "outputs"
OUT_TABLES = OUT_DIR / "tables"
OUT_CACHE = OUT_DIR / "cache"
OUT_OBJECTS = OUT_DIR / "objects"

# Step 01 products
CLUSTER_ASSIGNMENTS = OUT_TABLES / "barcode_leiden1.5_assignments.tsv.gz"
CLUSTER_COUNTS = OUT_TABLES / "leiden1.5_per_lineage_cluster_counts.csv"
C2_SUBCLUSTERS = OUT_CACHE / "nephron_c2_subclusters.csv"
STEP01_META = OUT_TABLES / "step01_clustering_metadata.json"

# Step 02 products
OUT_INT = OUT_OBJECTS / "scpoli_integrated_leiden_res2.0_clean_reannotated.h5ad"
PER_BARCODE = OUT_TABLES / "reannotation_per_barcode.tsv.gz"
PER_CLUSTER = OUT_TABLES / "reannotation_per_cluster_summary.csv"
REMAPS_YAML = HERE / "cluster_remaps.yaml"

# Leiden parameters (must match the lineage audit used to define remaps).
SEED = 103
LEIDEN_RES = 1.5
N_NEIGHBORS = 15

LINEAGES = [
    "Nephron",
    "Stromal_cells",
    "Off_target_cells",
    "Endothelial_cells",
    "Ureteric_Epithelium",
    "undifferentiated_pluripotent_cells",
]
