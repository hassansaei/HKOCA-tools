"""Kidney pathway filters and per-protocol NES helpers."""
from __future__ import annotations

import re
from pathlib import Path

import networkx as nx
import numpy as np
import obonet
import pandas as pd

FDR_GSEA = 0.25
PAIRWISE_PROTOCOLS = [
    ("Morizane vs Takasato", "Morizane", "Takasato"),
    ("Morizane vs Freedman", "Morizane", "Freedman"),
    ("Takasato vs Freedman", "Takasato", "Freedman"),
]

# Manually selected Gene Ontology parents. Each ID is an anchor in the GO tree:
# the filter keeps the parent AND all of its descendants in go-basic.obo.
# Example: GO:0001822 means everything under "kidney development", not only
# that single term.
KIDNEY_GO_PARENT_ROWS = [
    ("GO:0001822", "kidney development",
     "Parent for kidney organogenesis; includes all descendant nephrogenesis terms."),
    ("GO:0072001", "renal system development",
     "Broader renal/urinary system development branch (kidney + associated ducts)."),
    ("GO:0001655", "urogenital system development",
     "Urogenital development parent; catches related developmental programmes."),
    ("GO:0003094", "glomerular filtration",
     "Core filtration physiology parent."),
    ("GO:0097205", "renal filtration",
     "Renal filtration processes beyond the glomerulus-only term."),
    ("GO:0003097", "renal water transport",
     "Water handling along the nephron."),
    ("GO:0097254", "renal tubular secretion",
     "Tubular secretion programmes."),
    ("GO:0003093", "regulation of glomerular filtration",
     "Regulatory layer of glomerular filtration."),
    ("GO:0032835", "glomerulus development",
     "Glomerular morphogenesis parent."),
    ("GO:0072080", "nephron tubule development",
     "Nephron tubule developmental branch."),
    ("GO:0072073", "kidney epithelium development",
     "Kidney epithelial developmental programmes."),
    ("GO:0072012", "glomerulus vasculature development",
     "Glomerular vasculature development."),
    ("GO:0072310", "glomerular epithelial cell development",
     "Glomerular epithelial lineage development."),
    ("GO:0072311", "glomerular epithelial cell differentiation",
     "Glomerular epithelial differentiation."),
    ("GO:0090521", "podocyte cell migration",
     "Podocyte migration programmes."),
    ("GO:0072112", "podocyte differentiation",
     "Podocyte differentiation parent; descendants include finer podocyte GO terms."),
    ("GO:0070293", "renal absorption",
     "Renal absorption / reabsorption processes."),
]

TRANSPORT_GO_PARENT_ROWS = [
    ("GO:0055085", "transmembrane transport",
     "Broad transmembrane transport; used only for Proximal_tubule panels."),
    ("GO:0006811", "ion transport",
     "General ion transport parent (PT only)."),
    ("GO:0006865", "amino acid transport",
     "Amino-acid transport (PT only)."),
    ("GO:0015849", "organic acid transport",
     "Organic acid transport (PT only)."),
    ("GO:0015711", "organic anion transport",
     "Organic anion transport (PT only)."),
    ("GO:0015695", "organic cation transport",
     "Organic cation transport (PT only)."),
    ("GO:0006814", "sodium ion transport",
     "Sodium ion transport (PT only)."),
    ("GO:0006813", "potassium ion transport",
     "Potassium ion transport (PT only)."),
    ("GO:0006816", "calcium ion transport",
     "Calcium ion transport (PT only)."),
    ("GO:0006817", "phosphate ion transport",
     "Phosphate ion transport (PT only)."),
    ("GO:0005216", "ion channel activity",
     "Ion channel molecular-function parent (PT only)."),
    ("GO:0015075", "ion transmembrane transporter activity",
     "Ion transmembrane transporter activity (PT only)."),
]

KIDNEY_GO_PARENTS = [r[0] for r in KIDNEY_GO_PARENT_ROWS]
TRANSPORT_GO_PARENTS = [r[0] for r in TRANSPORT_GO_PARENT_ROWS]

NAME_RE = re.compile(
    r"kidney|renal|nephron|glomerul|podocyt|ureteric|collecting duct|"
    r"proximal tubul|distal tubul|loop of henle|thick ascending|"
    r"juxtaglomerul|renin|aldosterone|aquaporin|metaneph|"
    r"bicarbonate reclamation|sodium reabsorb|potassium secretion|"
    r"water reabsorb|nephropathy|nephritis|polycystic kidney|"
    r"vitamin d|calcium reabsorb|"
    r"amino acid (?:catabolic|metabolic)|"
    r"fatty acid|oxidative phosphoryl|xenobiotic|bile acid|"
    r"citric acid|tca cycle|glycolysis|hypoxia|emt|wnt|notch|tgf|"
    r"epithelial.?mesenchymal|extracellular matrix|collagen|"
    r"basement membrane|slit diaphragm|mTORC1|apoptosis",
    re.I,
)
TRANSPORT_RE = re.compile(
    r"organic cation|organic anion|zwitterion transport|"
    r"slc transporter|slc[- ]mediated|"
    r"amino acid (?:transport|reabsorb|import)|"
    r"\btransport\b|\btransporter\b|transmembrane transport|"
    r"\bchannel\b|ion channel|channel activity|"
    r"ion transport|cation|anion|"
    r"monocarboxylic|dicarboxylic|carboxylic acid|"
    r"organic substance transport|nitrogen compound transport|"
    r"sodium ion|potassium ion|calcium ion|magnesium ion|chloride|"
    r"phosphate|bicarbonate|proton transmembrane|"
    r"brush border|microvilli|endocytosis|import into cell|"
    r"icosanoid transport|lipid transport|bile acid and bile salt|"
    r"symporter|antiporter|exchanger|solute carrier|"
    r"reabsorb|secretion",
    re.I,
)
HALLMARK_KEEP = re.compile(
    r"OXIDATIVE_PHOSPHORYLATION|GLYCOLYSIS|HYPOXIA|EMT|EPITHELIAL_MESENCHYMAL|"
    r"FATTY_ACID|MTORC1|TNFA|INFLAMMATORY|APOPTOSIS|P53|WNT|TGF|"
    r"MYC|G2M|E2F|INTERFERON|COMPLEMENT|ANGIOGENESIS",
    re.I,
)


def go_parent_table() -> pd.DataFrame:
    """Documentation table for the curated GO parents used in the kidney filter."""
    rows = []
    for go_id, name, note in KIDNEY_GO_PARENT_ROWS:
        rows.append(
            {
                "set": "kidney_core",
                "go_id": go_id,
                "go_name": name,
                "applied_to": "all_cell_types",
                "note": (
                    f"Putting {go_id} means everything under \"{name}\" "
                    f"(parent + all GO descendants in go-basic.obo), not only that one term. "
                    f"{note}"
                ),
            }
        )
    for go_id, name, note in TRANSPORT_GO_PARENT_ROWS:
        rows.append(
            {
                "set": "transport_proximal_tubule",
                "go_id": go_id,
                "go_name": name,
                "applied_to": "Proximal_tubule_only",
                "note": (
                    f"Putting {go_id} means everything under \"{name}\" "
                    f"(parent + all GO descendants in go-basic.obo), not only that one term. "
                    f"{note}"
                ),
            }
        )
    return pd.DataFrame(rows)


def _go_descendants(obo_path: Path, parents: list[str]) -> set[str]:
    if not obo_path.exists():
        return set()
    graph = obonet.read_obo(obo_path)
    union: set[str] = set()
    for parent in parents:
        if parent in graph:
            union |= set(nx.ancestors(graph, parent)) | {parent}
    return union


def kidney_go_ids(obo_path: Path) -> set[str]:
    return _go_descendants(obo_path, KIDNEY_GO_PARENTS)


def transport_go_ids(obo_path: Path) -> set[str]:
    return _go_descendants(obo_path, TRANSPORT_GO_PARENTS)


def is_kidney(term: str, ontology: set[str]) -> bool:
    t = str(term)
    if NAME_RE.search(t) or HALLMARK_KEEP.search(t):
        return True
    return any(g in t for g in ontology)


def is_transport(term: str, ontology_transport: set[str]) -> bool:
    t = str(term)
    if TRANSPORT_RE.search(t):
        return True
    return any(g in t for g in ontology_transport)


def _keep_kidney_term(
    term: str,
    cell_type: str | None,
    ontology: set[str],
    ontology_transport: set[str],
) -> bool:
    if is_kidney(term, ontology):
        return True
    return cell_type == "Proximal_tubule" and is_transport(term, ontology_transport)


def protocol_nes(
    gsea: pd.DataFrame,
    primary: str,
    cell_type: str,
    protocol: str,
    *,
    scope: str = "kidney",
    ontology: set[str] | None = None,
    ontology_transport: set[str] | None = None,
) -> tuple[pd.Series, pd.Series]:
    """Per-protocol NES/FDR. scope='all' keeps every GSEA term; 'kidney' applies the filter."""
    sub = gsea[
        (gsea["primary"] == primary)
        & (gsea["cell_type"] == cell_type)
        & (gsea["protocol"] == protocol)
    ].copy()
    if sub.empty:
        return pd.Series(dtype=float), pd.Series(dtype=float)
    if scope == "kidney":
        ont = ontology or set()
        ont_tr = ontology_transport or set()
        sub = sub[
            sub["Term"].astype(str).map(
                lambda t: _keep_kidney_term(t, cell_type, ont, ont_tr)
            )
        ]
    elif scope != "all":
        raise ValueError(f"Unknown scope={scope!r}; use 'all' or 'kidney'")
    if sub.empty:
        return pd.Series(dtype=float), pd.Series(dtype=float)
    sub = sub.sort_values("FDR").drop_duplicates("Term", keep="first")
    return (
        sub.set_index("Term")["NES"].astype(float),
        sub.set_index("Term")["FDR"].astype(float),
    )


def protocol_nes_kidney(
    gsea: pd.DataFrame,
    primary: str,
    cell_type: str,
    protocol: str,
    ontology: set[str],
    ontology_transport: set[str],
) -> tuple[pd.Series, pd.Series]:
    """Backward-compatible wrapper around protocol_nes(..., scope='kidney')."""
    return protocol_nes(
        gsea,
        primary,
        cell_type,
        protocol,
        scope="kidney",
        ontology=ontology,
        ontology_transport=ontology_transport,
    )
