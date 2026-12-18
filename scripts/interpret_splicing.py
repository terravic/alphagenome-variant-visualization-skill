#!/usr/bin/env python3
"""
Quantitative Splicing Analysis & Interpretation Utility

Calculates Percent Spliced In (PSI), junction abundance shifts (k_Ref -> k_Alt),
cryptic donor/acceptor activation, exon skipping, and evaluates downstream
consequences such as nonsense-mediated decay (NMD) and frameshifts.
"""

import argparse
import math
import sys
from typing import Any

try:
    from ._cli_common import (
        DEFAULT_BENCHMARKS_PATH,
        REPO_ROOT,
        configure_stdio,
        load_benchmark_case_or_exit,
        load_json_or_exit,
        non_empty_str,
        write_json_output,
    )
except ImportError:
    from _cli_common import (
        DEFAULT_BENCHMARKS_PATH,
        REPO_ROOT,
        configure_stdio,
        load_benchmark_case_or_exit,
        load_json_or_exit,
        non_empty_str,
        write_json_output,
    )

_SPLICE_SITE_LOSS_DELTA = -2.0
_HIGH_IMPACT_DELTA_PSI = 0.50
_LOW_CANONICAL_READS_CUTOFF = 10.0

_DEFAULT_SPLICING_PAYLOAD: dict[str, Any] = {
    "gene": "COL6A2",
    "delta_psi": -0.96,
    "psi_ref": 0.98,
    "psi_alt": 0.02,
    "canonical_junctions": [
        {"name": "Exon 2 -> Exon 3", "k_ref": 140.2, "k_alt": 3.5, "delta": -136.7},
        {"name": "Exon 3 -> Exon 4", "k_ref": 142.5, "k_alt": 2.1, "delta": -140.4},
    ],
    "aberrant_junctions": [
        {"name": "Exon 2 -> Exon 4 (Skipping)", "k_ref": 1.2, "k_alt": 138.9, "delta": 137.7, "type": "Exon Skipping"}
    ],
    "splice_site_shifts": [
        {"site": "Exon 3 5' Donor", "pos": 46126238, "ref_score": 9.8, "alt_score": 0.4, "delta": -9.4, "type": "Donor Loss"}
    ],
}


def _as_float(value: Any, field: str, default: float = 0.0) -> float:
    if value is None:
        return default
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f"Field '{field}' must be a finite number.")
    return float(value)


def _as_dict_list(value: Any, field: str) -> list[dict[str, Any]]:
    if value is None:
        return []
    if not isinstance(value, list) or not all(isinstance(item, dict) for item in value):
        raise ValueError(f"Field '{field}' must be a list of JSON objects.")
    return value


def _as_str(value: Any, field: str, default: str = "") -> str:
    if value is None:
        return default
    if not isinstance(value, str):
        raise ValueError(f"Field '{field}' must be a string.")
    return value


def _compute_psi(
    splicing_data: dict[str, Any],
    ref_canon: float,
    alt_canon: float,
    ref_aberrant: float,
    alt_aberrant: float,
) -> tuple[float, float, float]:
    raw_psi_ref = splicing_data.get("psi_ref")
    raw_psi_alt = splicing_data.get("psi_alt")
    if raw_psi_ref is not None and raw_psi_alt is not None:
        psi_ref = _as_float(raw_psi_ref, "psi_ref")
        psi_alt = _as_float(raw_psi_alt, "psi_alt")
        raw_delta_psi = splicing_data.get("delta_psi")
        delta_psi = (
            psi_alt - psi_ref
            if raw_delta_psi is None
            else _as_float(raw_delta_psi, "delta_psi")
        )
        return psi_ref, psi_alt, delta_psi
    if raw_psi_ref is not None:
        _as_float(raw_psi_ref, "psi_ref")
    if raw_psi_alt is not None:
        _as_float(raw_psi_alt, "psi_alt")

    denom_ref = ref_canon + ref_aberrant
    denom_alt = alt_canon + alt_aberrant
    psi_ref = (ref_canon / denom_ref) if denom_ref > 0 else 1.0
    psi_alt = (alt_canon / denom_alt) if denom_alt > 0 else 1.0
    return psi_ref, psi_alt, psi_alt - psi_ref


def _classify_severity(
    delta_psi: float,
    delta_psi_threshold: float,
    has_exon_skipping: bool,
    has_cryptic_activation: bool,
    has_donor_loss: bool,
    alt_canon_total: float,
) -> tuple[str, str, bool]:
    if (
        abs(delta_psi) >= _HIGH_IMPACT_DELTA_PSI
        or has_exon_skipping
        or (has_donor_loss and alt_canon_total < _LOW_CANONICAL_READS_CUTOFF)
    ):
        return "High-Impact Aberrant Splicing", "High", True
    if abs(delta_psi) >= delta_psi_threshold or has_cryptic_activation:
        return "Moderate Splicing Perturbation", "Moderate", False
    return "Intact / Neutral Splicing", "Low", False


def analyze_splicing_event(
    splicing_data: dict[str, Any],
    delta_psi_threshold: float = 0.15,
    abundance_cutoff: float = 5.0
) -> dict[str, Any]:
    """
    Process raw junction metrics and splice site shifts to classify splicing impact.
    """
    if not isinstance(splicing_data, dict):
        raise ValueError("Splicing payload must be a JSON object.")

    gene = _as_str(splicing_data.get("gene"), "gene", default="Unknown") or "Unknown"
    canonical_juncs = _as_dict_list(splicing_data.get("canonical_junctions"), "canonical_junctions")
    aberrant_juncs = _as_dict_list(splicing_data.get("aberrant_junctions"), "aberrant_junctions")
    splice_sites = _as_dict_list(splicing_data.get("splice_site_shifts"), "splice_site_shifts")

    ref_canon_total = sum(_as_float(j.get("k_ref"), "canonical_junctions[].k_ref") for j in canonical_juncs)
    alt_canon_total = sum(_as_float(j.get("k_alt"), "canonical_junctions[].k_alt") for j in canonical_juncs)
    ref_aberrant_total = sum(_as_float(j.get("k_ref"), "aberrant_junctions[].k_ref") for j in aberrant_juncs)
    alt_aberrant_total = sum(_as_float(j.get("k_alt"), "aberrant_junctions[].k_alt") for j in aberrant_juncs)

    psi_ref, psi_alt, delta_psi = _compute_psi(
        splicing_data,
        ref_canon_total,
        alt_canon_total,
        ref_aberrant_total,
        alt_aberrant_total,
    )

    events_detected: list[str] = []
    has_exon_skipping = False
    has_cryptic_activation = False
    has_donor_loss = False

    for junc in aberrant_juncs:
        j_type = _as_str(junc.get("type"), "aberrant_junctions[].type", default="Aberrant Junction").lower()
        k_alt = _as_float(junc.get("k_alt"), "aberrant_junctions[].k_alt")
        if k_alt < abundance_cutoff:
            continue
        if "skip" in j_type:
            has_exon_skipping = True
            events_detected.append(f"Exon skipping junction ({junc.get('name')}) activated (k_Alt={k_alt:.1f})")
        elif "cryptic" in j_type:
            has_cryptic_activation = True
            events_detected.append(f"Cryptic splice junction ({junc.get('name')}) activated (k_Alt={k_alt:.1f})")

    for site in splice_sites:
        stype = _as_str(site.get("type"), "splice_site_shifts[].type", default="").lower()
        delta_score = _as_float(site.get("delta"), "splice_site_shifts[].delta")
        if delta_score >= _SPLICE_SITE_LOSS_DELTA:
            continue
        if "donor" in stype:
            has_donor_loss = True
            events_detected.append(f"Significant loss of 5' donor site strength at pos {site.get('pos')} (delta={delta_score:.2f})")
        elif "acceptor" in stype:
            events_detected.append(f"Significant loss of 3' acceptor site strength at pos {site.get('pos')} (delta={delta_score:.2f})")

    classification, severity, nmd_predicted = _classify_severity(
        delta_psi,
        delta_psi_threshold,
        has_exon_skipping,
        has_cryptic_activation,
        has_donor_loss,
        alt_canon_total,
    )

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
        "events_detected": events_detected or ["No significant aberrant splicing events observed."],
        "canonical_junctions": canonical_juncs,
        "aberrant_junctions": aberrant_juncs,
        "splice_site_shifts": splice_sites,
    }


def render_ascii_summary(report: dict[str, Any]) -> str:
    """Format report into clean terminal table text."""
    lines = [
        "=" * 60,
        f" QUANTITATIVE SPLICING INTERPRETATION REPORT: {report['gene']}",
        "=" * 60,
        f" Classification : {report['classification']}",
        f" Severity       : {report['severity']}",
        f" NMD Predicted  : {'Yes' if report['nmd_predicted'] else 'No'}",
        f" PSI Ref -> Alt : {report['psi_ref']} -> {report['psi_alt']} (Delta PSI: {report['delta_psi']:+.3f})",
        "-" * 60,
        " Detected Splicing Events:",
        *(f"  * {ev}" for ev in report["events_detected"]),
        "-" * 60,
        " Junction Summary:",
        f"  Canonical Reads : Ref = {report['canonical_junction_reads_ref']:.1f}, Alt = {report['canonical_junction_reads_alt']:.1f}",
        f"  Aberrant Reads  : Ref = {report['aberrant_junction_reads_ref']:.1f}, Alt = {report['aberrant_junction_reads_alt']:.1f}",
        "=" * 60,
    ]
    return "\n".join(lines)


def _load_splicing_payload(args: argparse.Namespace) -> dict[str, Any]:
    if args.benchmark is not None:
        return load_benchmark_case_or_exit(args.benchmark, DEFAULT_BENCHMARKS_PATH)["splicing"]

    if args.input is not None:
        raw_data = load_json_or_exit(args.input)
        if not isinstance(raw_data, dict):
            print("Error: Input JSON must be a JSON object.", file=sys.stderr)
            sys.exit(1)
        payload = raw_data.get("splicing", raw_data)
        if not isinstance(payload, dict):
            print("Error: 'splicing' field must be a JSON object.", file=sys.stderr)
            sys.exit(1)
        return payload

    return _DEFAULT_SPLICING_PAYLOAD


def main():
    configure_stdio()
    parser = argparse.ArgumentParser(
        description="Interpret RNA-seq splicing consequences, PSI shifts, and cryptic junctions."
    )
    source_group = parser.add_mutually_exclusive_group()
    source_group.add_argument("--benchmark", type=non_empty_str, help="Synthetic benchmark case name (e.g. syn_COL6A2_skip)")
    source_group.add_argument("--input", type=non_empty_str, help="Path to input JSON file containing splicing data")
    parser.add_argument("--output", type=non_empty_str, help="Path to write JSON output report")
    parser.add_argument("--ascii", action="store_true", help="Print ASCII formatted table to stdout")
    parser.add_argument("--pretty", action="store_true", help="Format JSON with indentation")

    args = parser.parse_args()
    try:
        report = analyze_splicing_event(_load_splicing_payload(args))
    except ValueError as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)

    if args.ascii:
        print(render_ascii_summary(report))

    if args.output is not None or not args.ascii:
        write_json_output(
            report,
            args.output,
            indent=2 if args.pretty or not args.ascii else None,
            saved_label="Report saved to",
        )


if __name__ == "__main__":
    main()
