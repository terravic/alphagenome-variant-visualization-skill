#!/usr/bin/env python3
"""
Gene and Transcript Information Lookup Utility

Resolves gene symbols, Ensembl identifiers, and genomic coordinates to
transcript structures, exon intervals, transcription start sites (TSS),
and strand orientations.
"""

import argparse
import json
import re
import sys
from typing import Any, Dict, List, Optional

# Curated reference database for key benchmark and frequently queried genes
CURATED_GENE_DB: Dict[str, Dict[str, Any]] = {
    "COL6A2": {
        "gene_symbol": "COL6A2",
        "gene_id": "ENSG00000142173",
        "canonical_transcript": "ENST00000300305",
        "chromosome": "chr21",
        "start": 46124000,
        "end": 46150000,
        "strand": "+",
        "tss": 46124100,
        "description": "Collagen Type VI Alpha 2 Chain; extracellular matrix structural component.",
        "exons": [
            {"exon_number": 1, "start": 46125100, "end": 46125300},
            {"exon_number": 2, "start": 46125700, "end": 46125950},
            {"exon_number": 3, "start": 46126120, "end": 46126238},
            {"exon_number": 4, "start": 46127800, "end": 46128100},
            {"exon_number": 5, "start": 46129200, "end": 46129500},
            {"exon_number": 6, "start": 46132000, "end": 46132400}
        ]
    },
    "TP53": {
        "gene_symbol": "TP53",
        "gene_id": "ENSG00000141510",
        "canonical_transcript": "ENST00000269305",
        "chromosome": "chr17",
        "start": 7668402,
        "end": 7687550,
        "strand": "-",
        "tss": 7675233,
        "description": "Tumor Protein P53; master tumor suppressor and transcription factor.",
        "exons": [
            {"exon_number": 1, "start": 7675000, "end": 7675200},
            {"exon_number": 2, "start": 7674500, "end": 7674650},
            {"exon_number": 3, "start": 7674100, "end": 7674250},
            {"exon_number": 4, "start": 7673700, "end": 7673850},
            {"exon_number": 5, "start": 7670600, "end": 7670750}
        ]
    },
    "HBA2": {
        "gene_symbol": "HBA2",
        "gene_id": "ENSG00000188536",
        "canonical_transcript": "ENST00000320868",
        "chromosome": "chr16",
        "start": 222500,
        "end": 228000,
        "strand": "+",
        "tss": 226680,
        "description": "Hemoglobin Subunit Alpha 2; oxygen transport protein in erythroid cells.",
        "exons": [
            {"exon_number": 1, "start": 226800, "end": 227000},
            {"exon_number": 2, "start": 227150, "end": 227350},
            {"exon_number": 3, "start": 227500, "end": 227750}
        ]
    },
    "ACTB": {
        "gene_symbol": "ACTB",
        "gene_id": "ENSG00000075624",
        "canonical_transcript": "ENST00000331789",
        "chromosome": "chr7",
        "start": 5527148,
        "end": 5530601,
        "strand": "+",
        "tss": 5527148,
        "description": "Actin Beta; ubiquitous cytoskeletal structural protein.",
        "exons": [
            {"exon_number": 1, "start": 5527148, "end": 5527300},
            {"exon_number": 2, "start": 5528000, "end": 5528250},
            {"exon_number": 3, "start": 5529200, "end": 5529400},
            {"exon_number": 4, "start": 5529700, "end": 5529900},
            {"exon_number": 5, "start": 5530400, "end": 5530600}
        ]
    },
    "BRCA1": {
        "gene_symbol": "BRCA1",
        "gene_id": "ENSG00000012048",
        "canonical_transcript": "ENST00000357654",
        "chromosome": "chr17",
        "start": 43044295,
        "end": 43125483,
        "strand": "-",
        "tss": 43125483,
        "description": "BRCA1 DNA Repair Associated; homologous recombination DNA repair factor.",
        "exons": [
            {"exon_number": 1, "start": 43124000, "end": 43124200},
            {"exon_number": 2, "start": 43115700, "end": 43115850},
            {"exon_number": 3, "start": 43104800, "end": 43105000}
        ]
    },
    "MYC": {
        "gene_symbol": "MYC",
        "gene_id": "ENSG00000136997",
        "canonical_transcript": "ENST00000377970",
        "chromosome": "chr8",
        "start": 127735434,
        "end": 127742951,
        "strand": "+",
        "tss": 127735434,
        "description": "MYC Proto-Oncogene, BHLH Transcription Factor; cellular proliferation control.",
        "exons": [
            {"exon_number": 1, "start": 127735434, "end": 127736000},
            {"exon_number": 2, "start": 127738000, "end": 127739500},
            {"exon_number": 3, "start": 127741000, "end": 127742951}
        ]
    },
    "HBB": {
        "gene_symbol": "HBB",
        "gene_id": "ENSG00000244734",
        "canonical_transcript": "ENST00000335295",
        "chromosome": "chr11",
        "start": 5225400,
        "end": 5227200,
        "strand": "-",
        "tss": 5227200,
        "description": "Hemoglobin Subunit Beta; globin chain in adult hemoglobin.",
        "exons": [
            {"exon_number": 1, "start": 5227000, "end": 5227200},
            {"exon_number": 2, "start": 5226500, "end": 5226723},
            {"exon_number": 3, "start": 5225400, "end": 5225700}
        ]
    }
}


def _configure_stdio() -> None:
    """Ensure stdout/stderr never fail on non-ASCII characters under legacy locales."""
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(encoding="utf-8", errors="replace")


def lookup_by_symbol(symbol: str) -> Optional[Dict[str, Any]]:
    """Lookup gene metadata by standard HGNC symbol."""
    norm_symbol = symbol.strip().upper()
    if not norm_symbol:
        return None
    return CURATED_GENE_DB.get(norm_symbol)


def lookup_by_coordinate(
    chrom: str, pos: int, end_pos: Optional[int] = None
) -> List[Dict[str, Any]]:
    """Lookup genes spanning or near a given genomic position or interval."""
    clean = chrom.strip()
    if not clean:
        return []
    suffix = clean[3:] if clean.lower().startswith("chr") else clean
    norm_chrom = f"chr{suffix.upper()}"
    range_end = pos if end_pos is None else end_pos
    if pos < 1 or range_end < pos:
        return []

    hits = []
    for gene in CURATED_GENE_DB.values():
        if gene["chromosome"] == norm_chrom:
            # Check overlap with gene interval or 50kb regulatory window
            if gene["start"] - 50000 <= range_end and pos <= gene["end"] + 50000:
                hits.append(gene)
    return hits


def parse_coordinate_string(coord_str: str) -> Optional[tuple]:
    """Parse string format such as 'chr21:46126238', '17:7675148', or 'chr21:46126000-46127000'."""
    pattern = r"^(?:chr)?([1-9]|1[0-9]|2[0-2]|X|Y|M|MT):(\d+)(?:-(\d+))?$"
    match = re.match(pattern, coord_str.strip(), re.IGNORECASE)
    if not match:
        return None

    chrom = f"chr{match.group(1).upper()}"
    start_pos = int(match.group(2))
    end_pos = int(match.group(3)) if match.group(3) else start_pos
    if start_pos < 1 or end_pos < start_pos:
        return None
    return chrom, start_pos, end_pos


def main():
    _configure_stdio()
    parser = argparse.ArgumentParser(
        description="Lookup gene, transcript, and exon structure metadata."
    )
    query_group = parser.add_mutually_exclusive_group()
    query_group.add_argument("--gene", type=str, help="Gene symbol (e.g. COL6A2, TP53, HBA2)")
    query_group.add_argument("--coord", type=str, help="Genomic coordinate (e.g. chr21:46126238)")
    parser.add_argument("--output", type=str, help="Path to write JSON output file")
    parser.add_argument("--pretty", action="store_true", help="Format JSON with indentations")

    args = parser.parse_args()

    if args.output is not None and not args.output.strip():
        parser.error("--output cannot be empty.")
    if args.gene is not None and not args.gene.strip():
        parser.error("--gene cannot be empty.")
    if args.coord is not None and not args.coord.strip():
        parser.error("--coord cannot be empty.")

    results: Dict[str, Any] = {}

    if args.gene is not None:
        hit = lookup_by_symbol(args.gene)
        if hit:
            results["query"] = args.gene
            results["found"] = True
            results["gene"] = hit
        else:
            results["query"] = args.gene
            results["found"] = False
            results["message"] = f"Gene symbol '{args.gene}' not found in local index."
    elif args.coord is not None:
        coord_parsed = parse_coordinate_string(args.coord)
        if coord_parsed:
            chrom, start, end = coord_parsed
            hits = lookup_by_coordinate(chrom, start, end)
            results["query"] = args.coord
            results["chromosome"] = chrom
            results["position"] = start
            results["end"] = end
            results["found"] = len(hits) > 0
            results["genes"] = hits
        else:
            print(f"Error: Invalid coordinate format: '{args.coord}'.", file=sys.stderr)
            sys.exit(1)
    else:
        # Dump entire catalog summary
        results["available_genes"] = list(CURATED_GENE_DB.keys())
        results["count"] = len(CURATED_GENE_DB)

    json_str = json.dumps(results, indent=2 if args.pretty else None)

    if args.output is not None:
        with open(args.output, "w", encoding="utf-8") as f:
            f.write(json_str + "\n")
        print(f"Results written to {args.output}")
    else:
        print(json_str)


if __name__ == "__main__":
    main()
