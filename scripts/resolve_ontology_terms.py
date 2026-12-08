#!/usr/bin/env python3
"""
Ontology Term Resolution Utility

Maps biological sample descriptions, tissue names, and cell types to standard
CURIEs (UBERON, Cell Ontology CL, Experimental Factor Ontology EFO) and primary
lineage classes.
"""

import argparse
import json
import re
import sys
from typing import Any, Dict, List, Optional

# Comprehensive curated mapping of tissues, cell lines, and primary lineages
ONTOLOGY_CATALOG: Dict[str, Dict[str, Any]] = {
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


def _configure_stdio() -> None:
    """Ensure stdout/stderr never fail on non-ASCII characters under legacy locales."""
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(encoding="utf-8", errors="replace")


def resolve_term(query: str) -> Optional[Dict[str, Any]]:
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
    if len(q) >= 3:
        token_re = re.compile(rf"\b{re.escape(q)}\b")
        for entry in ONTOLOGY_CATALOG.values():
            if token_re.search(entry["preferred_name"].lower()) or any(
                token_re.search(syn.lower()) for syn in entry["synonyms"]
            ):
                return entry

    return None


def search_all_terms(query: str) -> List[Dict[str, Any]]:
    """Return all terms matching a keyword substring."""
    q = query.strip().lower()
    if not q:
        return []
    matches = []
    for entry in ONTOLOGY_CATALOG.values():
        if (q in entry["preferred_name"].lower() or
            q in entry["curie"].lower() or
            q in entry["lineage"].lower() or
            any(q in s.lower() for s in entry["synonyms"])):
            if entry not in matches:
                matches.append(entry)
    return matches


def main():
    _configure_stdio()
    parser = argparse.ArgumentParser(
        description="Resolve biological terms and cell types to standard ontology CURIEs."
    )
    query_group = parser.add_mutually_exclusive_group()
    query_group.add_argument("--term", type=str, help="Biosample or tissue term to resolve")
    query_group.add_argument("--curie", type=str, help="CURIE code (e.g. UBERON:0001134)")
    query_group.add_argument("--search", type=str, help="Substring search across catalog")
    parser.add_argument("--output", type=str, help="Path to write JSON output file")
    parser.add_argument("--pretty", action="store_true", help="Format JSON with indentations")

    args = parser.parse_args()

    if args.output is not None and not args.output.strip():
        parser.error("--output cannot be empty.")
    if args.term is not None and not args.term.strip():
        parser.error("--term cannot be empty.")
    if args.curie is not None and not args.curie.strip():
        parser.error("--curie cannot be empty.")
    if args.search is not None and not args.search.strip():
        parser.error("--search cannot be empty.")

    results: Dict[str, Any] = {}

    if args.term is not None:
        match = resolve_term(args.term)
        results["query"] = args.term
        results["found"] = match is not None
        if match:
            results["match"] = match
        else:
            results["message"] = f"No ontology entry resolved for '{args.term}'."
    elif args.curie is not None:
        match = resolve_term(args.curie)
        results["query"] = args.curie
        results["found"] = match is not None
        if match:
            results["match"] = match
        else:
            results["message"] = f"No ontology entry resolved for CURIE '{args.curie}'."
    elif args.search is not None:
        matches = search_all_terms(args.search)
        results["query"] = args.search
        results["count"] = len(matches)
        results["matches"] = matches
    else:
        results["total_entries"] = len(ONTOLOGY_CATALOG)
        results["entries"] = list(ONTOLOGY_CATALOG.values())

    json_str = json.dumps(results, indent=2 if args.pretty else None)

    if args.output is not None:
        with open(args.output, "w", encoding="utf-8") as f:
            f.write(json_str + "\n")
        print(f"Results written to {args.output}")
    else:
        print(json_str)


if __name__ == "__main__":
    main()
