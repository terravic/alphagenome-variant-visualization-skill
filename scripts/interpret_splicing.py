#!/usr/bin/env python3
"""
Quantitative Splicing Analysis & Interpretation Utility

Calculates Percent Spliced In (PSI), junction abundance shifts (k_Ref -> k_Alt),
cryptic donor/acceptor activation, exon skipping, and evaluates downstream
consequences such as nonsense-mediated decay (NMD) and frameshifts.
"""

import argparse
import json
from pathlib import Path
import sys
from typing import Any, Dict, List, Optional

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_BENCHMARKS_PATH = REPO_ROOT / "tests" / "synthetic_benchmarks.json"


def _configure_stdio() -> None:
    """Ensure stdout/stderr never fail on non-ASCII characters under legacy locales."""
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(encoding="utf-8", errors="replace")


def analyze_splicing_event(
    splicing_data: Dict[str, Any],
    delta_psi_threshold: float = 0.15,
    abundance_cutoff: float = 5.0
) -> Dict[str, Any]:
    """
    Process raw junction metrics and splice site shifts to classify splicing impact.
    """
    gene = splicing_data.get("gene", "Unknown")
    canonical_juncs = splicing_data.get("canonical_junctions", [])
    aberrant_juncs = splicing_data.get("aberrant_junctions", [])
    splice_sites = splicing_data.get("splice_site_shifts", [])

    # Calculate total reference and mutant junction reads
    ref_canon_total = sum(j.get("k_ref", 0.0) for j in canonical_juncs)
    alt_canon_total = sum(j.get("k_alt", 0.0) for j in canonical_juncs)
    
    ref_aberrant_total = sum(j.get("k_ref", 0.0) for j in aberrant_juncs)
    alt_aberrant_total = sum(j.get("k_alt", 0.0) for j in aberrant_juncs)

    # Compute or retrieve PSI
    if "psi_ref" in splicing_data and "psi_alt" in splicing_data:
        psi_ref = splicing_data["psi_ref"]
        psi_alt = splicing_data["psi_alt"]
        delta_psi = splicing_data.get("delta_psi", psi_alt - psi_ref)
    else:
        denom_ref = ref_canon_total + ref_aberrant_total
        denom_alt = alt_canon_total + alt_aberrant_total
        psi_ref = (ref_canon_total / denom_ref) if denom_ref > 0 else 1.0
        psi_alt = (alt_canon_total / denom_alt) if denom_alt > 0 else 1.0
        delta_psi = psi_alt - psi_ref

    # Classify event types
    events_detected = []
    has_exon_skipping = False
    has_cryptic_activation = False
    has_donor_loss = False
    has_acceptor_loss = False

    for junc in aberrant_juncs:
        j_type = junc.get("type", "Aberrant Junction")
        k_alt = junc.get("k_alt", 0.0)
        delta_k = junc.get("delta", 0.0)
        if "skip" in j_type.lower() and k_alt >= abundance_cutoff:
            has_exon_skipping = True
            events_detected.append(f"Exon skipping junction ({junc.get('name')}) activated (k_Alt={k_alt:.1f})")
        elif "cryptic" in j_type.lower() and k_alt >= abundance_cutoff:
            has_cryptic_activation = True
            events_detected.append(f"Cryptic splice junction ({junc.get('name')}) activated (k_Alt={k_alt:.1f})")

    for site in splice_sites:
        stype = site.get("type", "")
        delta_score = site.get("delta", 0.0)
        if "donor" in stype.lower() and delta_score < -2.0:
            has_donor_loss = True
            events_detected.append(f"Significant loss of 5' donor site strength at pos {site.get('pos')} (delta={delta_score:.2f})")
        elif "acceptor" in stype.lower() and delta_score < -2.0:
            has_acceptor_loss = True
            events_detected.append(f"Significant loss of 3' acceptor site strength at pos {site.get('pos')} (delta={delta_score:.2f})")

    # Overall clinical/functional classification
    if abs(delta_psi) >= 0.50 or has_exon_skipping or (has_donor_loss and alt_canon_total < 10.0):
        classification = "High-Impact Aberrant Splicing"
        severity = "High"
        nmd_predicted = True
    elif abs(delta_psi) >= delta_psi_threshold or has_cryptic_activation:
        classification = "Moderate Splicing Perturbation"
        severity = "Moderate"
        nmd_predicted = False
    else:
        classification = "Intact / Neutral Splicing"
        severity = "Low"
        nmd_predicted = False

    return {
        "gene": gene,
        "classification": classification,
        "severity": severity,
        "nmd_predicted": nmd_predicted,
        "psi_ref": round(psi_ref, 3),
        "psi_alt": round(psi_alt, 3),
        "delta_psi": round(delta_psi, 3),
        "canonical_junction_reads_ref": round(ref_canon_total, 1),
        "canonical_junction_reads_alt": round(alt_canon_total, 1),
        "aberrant_junction_reads_ref": round(ref_aberrant_total, 1),
        "aberrant_junction_reads_alt": round(alt_aberrant_total, 1),
        "events_detected": events_detected if events_detected else ["No significant aberrant splicing events observed."],
        "canonical_junctions": canonical_juncs,
        "aberrant_junctions": aberrant_juncs,
        "splice_site_shifts": splice_sites
    }


def render_ascii_summary(report: Dict[str, Any]) -> str:
    """Format report into clean terminal table text."""
    lines = []
    lines.append("=" * 60)
    lines.append(f" QUANTITATIVE SPLICING INTERPRETATION REPORT: {report['gene']}")
    lines.append("=" * 60)
    lines.append(f" Classification : {report['classification']}")
    lines.append(f" Severity       : {report['severity']}")
    lines.append(f" NMD Predicted  : {'Yes' if report['nmd_predicted'] else 'No'}")
    lines.append(f" PSI Ref -> Alt : {report['psi_ref']} -> {report['psi_alt']} (Delta PSI: {report['delta_psi']:+.3f})")
    lines.append("-" * 60)
    lines.append(" Detected Splicing Events:")
    for ev in report["events_detected"]:
        lines.append(f"  * {ev}")
    lines.append("-" * 60)
    lines.append(" Junction Summary:")
    lines.append("  Canonical Reads : Ref = {:.1f}, Alt = {:.1f}".format(
        report["canonical_junction_reads_ref"], report["canonical_junction_reads_alt"]
    ))
    lines.append("  Aberrant Reads  : Ref = {:.1f}, Alt = {:.1f}".format(
        report["aberrant_junction_reads_ref"], report["aberrant_junction_reads_alt"]
    ))
    lines.append("=" * 60)
    return "\n".join(lines)


def main():
    _configure_stdio()
    parser = argparse.ArgumentParser(
        description="Interpret RNA-seq splicing consequences, PSI shifts, and cryptic junctions."
    )
    source_group = parser.add_mutually_exclusive_group()
    source_group.add_argument("--benchmark", type=str, help="Synthetic benchmark case name (e.g. syn_COL6A2_skip)")
    source_group.add_argument("--input", type=str, help="Path to input JSON file containing splicing data")
    parser.add_argument("--output", type=str, help="Path to write JSON output report")
    parser.add_argument("--ascii", action="store_true", help="Print ASCII formatted table to stdout")
    parser.add_argument("--pretty", action="store_true", help="Format JSON with indentation")

    args = parser.parse_args()

    if args.benchmark is not None and not args.benchmark.strip():
        parser.error("--benchmark cannot be empty.")
    if args.input is not None and not args.input.strip():
        parser.error("--input cannot be empty.")
    if args.output is not None and not args.output.strip():
        parser.error("--output cannot be empty.")

    splicing_payload = None

    if args.benchmark is not None:
        try:
            with open(DEFAULT_BENCHMARKS_PATH, "r", encoding="utf-8") as f:
                benchmarks = json.load(f)
            if args.benchmark in benchmarks:
                splicing_payload = benchmarks[args.benchmark]["splicing"]
            else:
                print(
                    f"Error: Benchmark '{args.benchmark}' not found in {DEFAULT_BENCHMARKS_PATH}.",
                    file=sys.stderr,
                )
                sys.exit(1)
        except Exception as e:
            print(f"Error loading synthetic benchmarks: {e}", file=sys.stderr)
            sys.exit(1)
    elif args.input is not None:
        try:
            with open(args.input, "r", encoding="utf-8") as f:
                raw_data = json.load(f)
        except (FileNotFoundError, OSError, json.JSONDecodeError) as e:
            print(f"Error reading input JSON '{args.input}': {e}", file=sys.stderr)
            sys.exit(1)
        if not isinstance(raw_data, dict):
            print("Error: Input JSON must be a JSON object.", file=sys.stderr)
            sys.exit(1)
        splicing_payload = raw_data.get("splicing", raw_data)
        if not isinstance(splicing_payload, dict):
            print("Error: 'splicing' field must be a JSON object.", file=sys.stderr)
            sys.exit(1)
    else:
        # Default test payload if no args provided
        splicing_payload = {
            "gene": "COL6A2",
            "delta_psi": -0.96,
            "psi_ref": 0.98,
            "psi_alt": 0.02,
            "canonical_junctions": [
                {"name": "Exon 2 -> Exon 3", "k_ref": 140.2, "k_alt": 3.5, "delta": -136.7},
                {"name": "Exon 3 -> Exon 4", "k_ref": 142.5, "k_alt": 2.1, "delta": -140.4}
            ],
            "aberrant_junctions": [
                {"name": "Exon 2 -> Exon 4 (Skipping)", "k_ref": 1.2, "k_alt": 138.9, "delta": 137.7, "type": "Exon Skipping"}
            ],
            "splice_site_shifts": [
                {"site": "Exon 3 5' Donor", "pos": 46126238, "ref_score": 9.8, "alt_score": 0.4, "delta": -9.4, "type": "Donor Loss"}
            ]
        }

    report = analyze_splicing_event(splicing_payload)

    if args.ascii:
        print(render_ascii_summary(report))

    json_str = json.dumps(report, indent=2 if args.pretty or not args.ascii else None)

    if args.output is not None:
        with open(args.output, "w", encoding="utf-8") as f:
            f.write(json_str + "\n")
        print(f"Report saved to {args.output}")
    elif not args.ascii:
        print(json_str)


if __name__ == "__main__":
    main()
