#!/usr/bin/env python3
"""
Ontology Term Resolution Utility

Maps biological sample descriptions, tissue names, and cell types to standard
CURIEs (UBERON, Cell Ontology CL, Experimental Factor Ontology EFO) and primary
lineage classes.
"""

import argparse
import re
from typing import Any

try:
    from ._cli_common import configure_stdio, non_empty_str, write_json_output
except ImportError:
    from _cli_common import configure_stdio, non_empty_str, write_json_output

# Comprehensive curated mapping of tissues, cell lines, and primary lineages
ONTOLOGY_CATALOG: dict[str, dict[str, Any]] = {
    "skeletal muscle": {
        "preferred_name": "Skeletal Muscle",
        "curie": "UBERON:0001134",
        "ontology": "UBERON",
        "lineage": "Musculoskeletal",
        "synonyms": ["muscle", "skeletal muscle tissue", "skeletal muscle cells", "myocytes", "biceps"]
    },
    "myoblast": {
        "preferred_name": "Myoblast",
        "curie": "CL:0000056",
        "ontology": "CL",
        "lineage": "Musculoskeletal",
        "synonyms": ["myoblasts", "muscle progenitor"]
    },
    "liver": {
        "preferred_name": "Liver",
        "curie": "UBERON:0002107",
        "ontology": "UBERON",
        "lineage": "Hepatic",
        "synonyms": ["hepatic", "liver tissue", "adult liver"]
    },
    "hepatocyte": {
        "preferred_name": "Hepatocyte",
        "curie": "CL:0000182",
        "ontology": "CL",
        "lineage": "Hepatic",
        "synonyms": ["hepatocytes", "parenchymal liver cell"]
    },
    "hepg2": {
        "preferred_name": "HepG2",
        "curie": "EFO:0001187",
        "ontology": "EFO",
        "lineage": "Hepatic",
        "synonyms": ["hepg2 cell line", "hepatocellular carcinoma line"]
    },
    "erythroblast": {
        "preferred_name": "Erythroblast",
        "curie": "CL:0000765",
        "ontology": "CL",
        "lineage": "Hematopoietic",
        "synonyms": ["erythroblasts", "normoblast", "red blood cell precursor", "k562"]
    },
    "k562": {
        "preferred_name": "K562",
        "curie": "CL:0000765",
        "ontology": "CL",
        "lineage": "Hematopoietic",
        "synonyms": ["k-562", "erythroleukemia line"]
    },
    "whole blood": {
        "preferred_name": "Whole Blood",
        "curie": "UBERON:0000178",
        "ontology": "UBERON",
        "lineage": "Hematopoietic",
        "synonyms": ["blood", "peripheral blood", "pbmc"]
    },
    "heart": {
        "preferred_name": "Heart Left Ventricle",
        "curie": "UBERON:0002084",
        "ontology": "UBERON",
        "lineage": "Cardiovascular",
        "synonyms": ["cardiac", "heart muscle", "myocardium", "left ventricle"]
    },
    "endothelium": {
        "preferred_name": "Endothelial Cell",
        "curie": "CL:0000115",
        "ontology": "CL",
        "lineage": "Cardiovascular",
        "synonyms": ["endothelial", "huvec", "vascular endothelium"]
    },
    "skin": {
        "preferred_name": "Skin Fibroblast",
        "curie": "CL:0002620",
        "ontology": "CL",
        "lineage": "Epithelial",
        "synonyms": ["fibroblast", "dermal fibroblast", "skin tissue", "epidermis"]
    },
    "colon mucosa": {
        "preferred_name": "Colon Mucosa",
        "curie": "UBERON:0000317",
        "ontology": "UBERON",
        "lineage": "Epithelial",
        "synonyms": ["colonic mucosa", "colon epithelium", "large intestine mucosa"]
    },
    "brain": {
        "preferred_name": "Brain Cortex",
        "curie": "UBERON:0000955",
        "ontology": "UBERON",
        "lineage": "Neural",
        "synonyms": ["cortex", "cerebral cortex", "brain tissue", "neurons", "astrocytes"]
    },
    "kidney": {
        "preferred_name": "Kidney Cortex",
        "curie": "UBERON:0000080",
        "ontology": "UBERON",
        "lineage": "Epithelial",
        "synonyms": ["renal cortex", "kidney epithelium", "renal tissue"]
    },
    "lung": {
        "preferred_name": "Lung Epithelium",
        "curie": "UBERON:0002048",
        "ontology": "UBERON",
        "lineage": "Epithelial",
        "synonyms": ["pulmonary epithelium", "alveolar cells", "lung tissue"]
    }
}


def resolve_term(query: str) -> dict[str, Any] | None:
    """Match a text query or CURIE to the ontology catalog."""
    q = query.strip().lower()
    if not q:
        return None

    # Direct key match
    if q in ONTOLOGY_CATALOG:
        return ONTOLOGY_CATALOG[q]

    # Exact CURIE match
    for entry in ONTOLOGY_CATALOG.values():
        if entry["curie"].lower() == q:
            return entry

    # Exact preferred_name or synonym match
    for entry in ONTOLOGY_CATALOG.values():
        if entry["preferred_name"].lower() == q or any(
            syn.lower() == q for syn in entry["synonyms"]
        ):
            return entry

    # Word-boundary fallback for multi-character queries
    if len(q) < 3:
        return None

    token_re = re.compile(rf"\b{re.escape(q)}\b")
    for entry in ONTOLOGY_CATALOG.values():
        if token_re.search(entry["preferred_name"].lower()) or any(
            token_re.search(syn.lower()) for syn in entry["synonyms"]
        ):
            return entry

    return None


def search_all_terms(query: str) -> list[dict[str, Any]]:
    """Return all terms matching a keyword substring."""
    q = query.strip().lower()
    if not q:
        return []
    return [
        entry
        for entry in ONTOLOGY_CATALOG.values()
        if (
            q in entry["preferred_name"].lower()
            or q in entry["curie"].lower()
            or q in entry["lineage"].lower()
            or any(q in s.lower() for s in entry["synonyms"])
        )
    ]


def resolve_curie(curie: str) -> dict[str, Any] | None:
    """Match an exact ontology CURIE (case-insensitive) in the catalog."""
    q = curie.strip().lower()
    if not q:
        return None
    for entry in ONTOLOGY_CATALOG.values():
        if entry["curie"].lower() == q:
            return entry
    return None


def _format_resolution(
    query: str, match: dict[str, Any] | None, *, label: str = ""
) -> dict[str, Any]:
    if match is not None:
        return {"query": query, "found": True, "match": match}
    return {
        "query": query,
        "found": False,
        "message": f"No ontology entry resolved for {label}'{query}'.",
    }


def _build_ontology_result(args: argparse.Namespace) -> dict[str, Any]:
    if args.curie is not None:
        return _format_resolution(args.curie, resolve_curie(args.curie), label="CURIE ")

    if args.term is not None:
        return _format_resolution(args.term, resolve_term(args.term))

    if args.search is not None:
        matches = search_all_terms(args.search)
        return {"query": args.search, "count": len(matches), "matches": matches}

    return {
        "total_entries": len(ONTOLOGY_CATALOG),
        "entries": list(ONTOLOGY_CATALOG.values()),
    }


def main():
    configure_stdio()
    parser = argparse.ArgumentParser(
        description="Resolve biological terms and cell types to standard ontology CURIEs."
    )
    query_group = parser.add_mutually_exclusive_group()
    query_group.add_argument("--term", type=non_empty_str, help="Biosample or tissue term to resolve")
    query_group.add_argument("--curie", type=non_empty_str, help="CURIE code (e.g. UBERON:0001134)")
    query_group.add_argument("--search", type=non_empty_str, help="Substring search across catalog")
    parser.add_argument("--output", type=non_empty_str, help="Path to write JSON output file")
    parser.add_argument("--pretty", action="store_true", help="Format JSON with indentations")

    args = parser.parse_args()
    results = _build_ontology_result(args)
    write_json_output(results, args.output, indent=2 if args.pretty else None)


if __name__ == "__main__":
    main()
