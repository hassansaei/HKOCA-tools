# Clean annotated object

Input: `annotated_leiden_res2.0.h5ad` (from `../../annotation/`).

| Script | Role |
|---|---|
| `scripts/build_clean_annotated.py` | Drop study `d10_1016_j_stem_2021_12_010`; remap `c18_upper` → NPC |
| `scripts/remap_c18_s2_remnant_to_prolif.py` | Optional follow-up remnant fix |

Output: `annotated_leiden_res2.0_clean.h5ad` (new file). See `CLEAN_REBUILD_REPORT.md`.

This is label/object cleaning only. No Snapseed reannotation. No scPoli train.
