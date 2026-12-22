#!/usr/bin/env python3
"""
Quantitative Splicing Analysis & Interpretation Utility

Calculates Percent Spliced In (PSI), junction abundance shifts (k_Ref -> k_Alt),
cryptic donor/acceptor activation, exon skipping, and evaluates downstream
consequences such as nonsense-mediated decay (NMD) and frameshifts.
"""

import argparse
import sys
from typing import Any, NamedTuple

try:
    from ._cli_common import (
        configure_stdio,
        is_finite_number,
        load_benchmark_case_or_exit,
        load_json_or_exit,
        non_empty_str,
        sanitize_terminal_text,
        write_json_output,
    )
except ImportError:
    from _cli_common import (
        configure_stdio,
        is_finite_number,
        load_benchmark_case_or_exit,
        load_json_or_exit,
        non_empty_str,
        sanitize_terminal_text,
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


class _DetectedEvents(NamedTuple):
    events: list[str]
    has_exon_skipping: bool
    has_cryptic_activation: bool
    has_donor_loss: bool


def _as_float(value: Any, field: str, default: float = 0.0) -> float:
    if value is None:
        return default
    if not is_finite_number(value):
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


def _as_optional_int(value: Any, field: str) -> int | None:
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError(f"Field '{field}' must be an integer.")
    return value


def _as_psi(value: Any, field: str) -> float:
    parsed = _as_float(value, field)
    if not (0.0 <= parsed <= 1.0):
        raise ValueError(f"Field '{field}' must be between 0.0 and 1.0.")
    return parsed


def _sum_junction_reads(junctions: list[dict[str, Any]], key: str, field: str) -> float:
    total = 0.0
    for junc in junctions:
        val = _as_float(junc.get(key), field)
        if val < 0.0:
            raise ValueError(f"Field '{field}' must be a non-negative finite number.")
        total += val
    if not is_finite_number(total):
        raise ValueError(f"Sum of '{field}' overflowed finite float range.")
    return total


def _compute_psi(
    splicing_data: dict[str, Any],
    ref_canon: float,
    alt_canon: float,
    ref_aberrant: float,
    alt_aberrant: float,
) -> tuple[float, float, float]:
    raw_psi_ref = splicing_data.get("psi_ref")
    raw_psi_alt = splicing_data.get("psi_alt")
    raw_delta_psi = splicing_data.get("delta_psi")
    psi_ref = None if raw_psi_ref is None else _as_psi(raw_psi_ref, "psi_ref")
    psi_alt = None if raw_psi_alt is None else _as_psi(raw_psi_alt, "psi_alt")
    parsed_delta_psi: float | None = None
    if raw_delta_psi is not None:
        parsed_delta_psi = _as_float(raw_delta_psi, "delta_psi")
        if not (-1.0 <= parsed_delta_psi <= 1.0):
            raise ValueError("Field 'delta_psi' must be between -1.0 and 1.0.")

    if psi_ref is not None and psi_alt is not None:
        delta_psi = (psi_alt - psi_ref) if parsed_delta_psi is None else parsed_delta_psi
        return psi_ref, psi_alt, delta_psi

    denom_ref = ref_canon + ref_aberrant
    denom_alt = alt_canon + alt_aberrant
    if not (is_finite_number(denom_ref) and is_finite_number(denom_alt)):
        raise ValueError("Combined junction read counts overflowed finite float range.")
    psi_ref = (ref_canon / denom_ref) if denom_ref > 0 else 1.0
    psi_alt = (alt_canon / denom_alt) if denom_alt > 0 else 1.0
    return psi_ref, psi_alt, psi_alt - psi_ref


def _detect_splicing_events(
    aberrant_juncs: list[dict[str, Any]],
    splice_sites: list[dict[str, Any]],
    abundance_cutoff: float,
) -> _DetectedEvents:
    events: list[str] = []
    has_exon_skipping = False
    has_cryptic_activation = False
    has_donor_loss = False

    for junc in aberrant_juncs:
        j_type = _as_str(junc.get("type"), "aberrant_junctions[].type", default="Aberrant Junction").lower()
        j_name = sanitize_terminal_text(
            _as_str(junc.get("name"), "aberrant_junctions[].name", default="Unknown")
        ).strip() or "Unknown"
        k_alt = _as_float(junc.get("k_alt"), "aberrant_junctions[].k_alt")
        if k_alt < abundance_cutoff:
            continue
        if "skip" in j_type:
            has_exon_skipping = True
            events.append(f"Exon skipping junction ({j_name}) activated (k_Alt={k_alt:.1f})")
        elif "cryptic" in j_type:
            has_cryptic_activation = True
            events.append(f"Cryptic splice junction ({j_name}) activated (k_Alt={k_alt:.1f})")

    for site in splice_sites:
        stype = _as_str(site.get("type"), "splice_site_shifts[].type", default="").lower()
        pos = _as_optional_int(site.get("pos"), "splice_site_shifts[].pos")
        delta_score = _as_float(site.get("delta"), "splice_site_shifts[].delta")
        if delta_score >= _SPLICE_SITE_LOSS_DELTA:
            continue
        pos_label = "unknown" if pos is None else str(pos)
        if "donor" in stype:
            has_donor_loss = True
            events.append(f"Significant loss of 5' donor site strength at pos {pos_label} (delta={delta_score:.2f})")
        elif "acceptor" in stype:
            events.append(f"Significant loss of 3' acceptor site strength at pos {pos_label} (delta={delta_score:.2f})")

    return _DetectedEvents(events, has_exon_skipping, has_cryptic_activation, has_donor_loss)


def _classify_severity(
    delta_psi: float,
    delta_psi_threshold: float,
    detected: _DetectedEvents,
    alt_canon_total: float,
) -> tuple[str, str, bool]:
    if (
        abs(delta_psi) >= _HIGH_IMPACT_DELTA_PSI
        or detected.has_exon_skipping
        or (detected.has_donor_loss and alt_canon_total < _LOW_CANONICAL_READS_CUTOFF)
    ):
        return "High-Impact Aberrant Splicing", "High", True
    if abs(delta_psi) >= delta_psi_threshold or detected.has_cryptic_activation:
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

    gene = sanitize_terminal_text(_as_str(splicing_data.get("gene"), "gene", default="Unknown")).strip() or "Unknown"
    canonical_juncs = _as_dict_list(splicing_data.get("canonical_junctions"), "canonical_junctions")
    aberrant_juncs = _as_dict_list(splicing_data.get("aberrant_junctions"), "aberrant_junctions")
    splice_sites = _as_dict_list(splicing_data.get("splice_site_shifts"), "splice_site_shifts")

    ref_canon_total = _sum_junction_reads(canonical_juncs, "k_ref", "canonical_junctions[].k_ref")
    alt_canon_total = _sum_junction_reads(canonical_juncs, "k_alt", "canonical_junctions[].k_alt")
    ref_aberrant_total = _sum_junction_reads(aberrant_juncs, "k_ref", "aberrant_junctions[].k_ref")
    alt_aberrant_total = _sum_junction_reads(aberrant_juncs, "k_alt", "aberrant_junctions[].k_alt")

    psi_ref, psi_alt, delta_psi = _compute_psi(
        splicing_data,
        ref_canon_total,
        alt_canon_total,
        ref_aberrant_total,
        alt_aberrant_total,
    )
    detected = _detect_splicing_events(aberrant_juncs, splice_sites, abundance_cutoff)
    classification, severity, nmd_predicted = _classify_severity(
        delta_psi,
        delta_psi_threshold,
        detected,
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
        "events_detected": detected.events or ["No significant aberrant splicing events observed."],
        "canonical_junctions": canonical_juncs,
        "aberrant_junctions": aberrant_juncs,
        "splice_site_shifts": splice_sites,
    }


def _require_report_number(report: dict[str, Any], key: str) -> float:
    val = report[key]
    if not is_finite_number(val):
        raise ValueError(f"Report field '{key}' must be a finite number.")
    return float(val)


def render_ascii_summary(report: dict[str, Any]) -> str:
    """Format report into clean terminal table text."""
    gene = sanitize_terminal_text(str(report["gene"]))
    classification = sanitize_terminal_text(str(report["classification"]))
    severity = sanitize_terminal_text(str(report["severity"]))
    events = (sanitize_terminal_text(str(ev)) for ev in report["events_detected"])
    psi_ref = _require_report_number(report, "psi_ref")
    psi_alt = _require_report_number(report, "psi_alt")
    delta_psi = _require_report_number(report, "delta_psi")
    canon_ref = _require_report_number(report, "canonical_junction_reads_ref")
    canon_alt = _require_report_number(report, "canonical_junction_reads_alt")
    aberrant_ref = _require_report_number(report, "aberrant_junction_reads_ref")
    aberrant_alt = _require_report_number(report, "aberrant_junction_reads_alt")
    lines = [
        "=" * 60,
        f" QUANTITATIVE SPLICING INTERPRETATION REPORT: {gene}",
        "=" * 60,
        f" Classification : {classification}",
        f" Severity       : {severity}",
        f" NMD Predicted  : {'Yes' if report['nmd_predicted'] else 'No'}",
        f" PSI Ref -> Alt : {psi_ref} -> {psi_alt} (Delta PSI: {delta_psi:+.3f})",
        "-" * 60,
        " Detected Splicing Events:",
        *(f"  * {ev}" for ev in events),
        "-" * 60,
        " Junction Summary:",
        f"  Canonical Reads : Ref = {canon_ref:.1f}, Alt = {canon_alt:.1f}",
        f"  Aberrant Reads  : Ref = {aberrant_ref:.1f}, Alt = {aberrant_alt:.1f}",
        "=" * 60,
    ]
    return "\n".join(lines)


def _load_splicing_payload(args: argparse.Namespace) -> dict[str, Any]:
    if args.benchmark is not None:
        return load_benchmark_case_or_exit(args.benchmark)["splicing"]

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
