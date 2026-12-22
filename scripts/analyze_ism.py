#!/usr/bin/env python3
"""
In-Silico Mutagenesis (ISM) & Transcription Factor Motif Studio

Analyzes sequence importance profiles, evaluates position weight matrix (PWM)
motif matches for transcription factors and splice signals, and generates
allele substitution perturbation matrices.
"""

import argparse
import math
import sys
from typing import Any

try:
    from ._cli_common import (
        configure_stdio,
        load_benchmark_case_or_exit,
        non_empty_str,
        write_json_output,
    )
except ImportError:
    from _cli_common import (
        configure_stdio,
        load_benchmark_case_or_exit,
        non_empty_str,
        write_json_output,
    )

_BASES = ("A", "C", "G", "T")
_VALID_BASES = frozenset(_BASES)
_COMPLEMENT_TABLE = str.maketrans("ACGT", "TGCA")
_DEFAULT_LOG_ODDS = math.log2(0.05 / 0.25)
_MOTIF_DELTA_THRESHOLD = 3.0
_MOTIF_MIN_SCORE = 7.0
_GAIN_ALT_SCORE = 0.94
_BASE_SUBSTITUTION_DEFAULTS = {"A": -0.85, "C": -0.98, "G": -0.90, "T": -0.91}
_DEFAULT_ISM_SEQUENCE = "CAGCCCTGTCCTCTTAGGGTAAGTGCCCTGGAGCCCAGTG"
_DEFAULT_CUSTOM_SEQ_POS = 20
_DEFAULT_BUILTIN_SEQ_POS = 18


def _reverse_complement(sequence: str) -> str:
    """Return the reverse complement of an uppercase DNA sequence."""
    return sequence.translate(_COMPLEMENT_TABLE)[::-1]


# Curated PWM library for regulatory and splicing motifs
KNOWN_MOTIFS: dict[str, dict[str, Any]] = {
    "CTCF": {
        "name": "CTCF Core Insulator Factor",
        "jaspar_id": "MA0139.1",
        "consensus": "CCCTC",
        "length": 5,
        "strand": "+",
        "weights": [
            {"A": 0.05, "C": 0.85, "G": 0.05, "T": 0.05},
            {"A": 0.05, "C": 0.85, "G": 0.05, "T": 0.05},
            {"A": 0.05, "C": 0.85, "G": 0.05, "T": 0.05},
            {"A": 0.05, "C": 0.10, "G": 0.05, "T": 0.80},
            {"A": 0.05, "C": 0.85, "G": 0.05, "T": 0.05},
        ]
    },
    "SP1": {
        "name": "SP1 Promoter Factor (GC-Box)",
        "jaspar_id": "MA0079.3",
        "consensus": "GGGCGG",
        "length": 6,
        "strand": "+",
        "weights": [
            {"A": 0.05, "C": 0.05, "G": 0.85, "T": 0.05},
            {"A": 0.05, "C": 0.05, "G": 0.85, "T": 0.05},
            {"A": 0.05, "C": 0.05, "G": 0.85, "T": 0.05},
            {"A": 0.05, "C": 0.85, "G": 0.05, "T": 0.05},
            {"A": 0.05, "C": 0.05, "G": 0.85, "T": 0.05},
            {"A": 0.05, "C": 0.05, "G": 0.85, "T": 0.05},
        ]
    },
    "GATA1": {
        "name": "GATA1 / TAL1 Erythroid Master Factor",
        "jaspar_id": "MA0035.4",
        "consensus": "WGATAR",
        "length": 6,
        "strand": "+",
        "weights": [
            {"A": 0.45, "C": 0.05, "G": 0.05, "T": 0.45},
            {"A": 0.05, "C": 0.05, "G": 0.85, "T": 0.05},
            {"A": 0.85, "C": 0.05, "G": 0.05, "T": 0.05},
            {"A": 0.05, "C": 0.05, "G": 0.05, "T": 0.85},
            {"A": 0.85, "C": 0.05, "G": 0.05, "T": 0.05},
            {"A": 0.45, "C": 0.05, "G": 0.45, "T": 0.05},
        ]
    },
    "SPLICE_DONOR": {
        "name": "5' Splice Donor Consensus (MAG|GTRAGT)",
        "jaspar_id": "SD_U1_01",
        "consensus": "AGGTAAGT",
        "length": 8,
        "strand": "+",
        "weights": [
            {"A": 0.70, "C": 0.10, "G": 0.15, "T": 0.05},
            {"A": 0.10, "C": 0.10, "G": 0.75, "T": 0.05},
            {"A": 0.02, "C": 0.02, "G": 0.94, "T": 0.02}, # +1 invariant G
            {"A": 0.02, "C": 0.02, "G": 0.02, "T": 0.94}, # +2 invariant T
            {"A": 0.65, "C": 0.10, "G": 0.20, "T": 0.05},
            {"A": 0.70, "C": 0.05, "G": 0.20, "T": 0.05},
            {"A": 0.15, "C": 0.10, "G": 0.70, "T": 0.05},
            {"A": 0.15, "C": 0.15, "G": 0.15, "T": 0.55},
        ]
    }
}


_PRECOMPUTED_LOG_ODDS: dict[str, list[dict[str, float]]] = {
    motif_id: [
        {base: math.log2(prob / 0.25) for base, prob in pos_weights.items()}
        for pos_weights in motif["weights"]
    ]
    for motif_id, motif in KNOWN_MOTIFS.items()
}


def score_pwm(sequence: str, pwm: list[dict[str, float]]) -> float:
    """Score a sequence window against a PWM log-odds / probability matrix."""
    if len(sequence) != len(pwm):
        return 0.0
    score = sum(
        math.log2(pos_weights.get(base, 0.05) / 0.25)
        for base, pos_weights in zip(sequence.upper(), pwm)
    )
    return max(0.0, score + 10.0)


def _score_log_odds(sequence: str, log_odds: list[dict[str, float]]) -> float:
    score = sum(
        pos_weights.get(base, _DEFAULT_LOG_ODDS)
        for base, pos_weights in zip(sequence, log_odds)
    )
    return max(0.0, score + 10.0)


def _best_motif_hit(
    norm_seq: str,
    rev_seq: str,
    log_odds: list[dict[str, float]],
    default_strand: str,
) -> tuple[float, int, str]:
    seq_len = len(norm_seq)
    m_len = len(log_odds)
    best_score = 0.0
    best_pos = -1
    best_strand = default_strand

    for i in range(seq_len - m_len + 1):
        fwd_score = _score_log_odds(norm_seq[i : i + m_len], log_odds)
        if fwd_score > best_score:
            best_score, best_pos, best_strand = fwd_score, i, "+"
        # rev_seq[seq_len - i - m_len : seq_len - i] is the exact reverse complement of norm_seq[i : i + m_len]
        rev_score = _score_log_odds(rev_seq[seq_len - i - m_len : seq_len - i], log_odds)
        if rev_score > best_score:
            best_score, best_pos, best_strand = rev_score, i, "-"

    return best_score, best_pos, best_strand


def scan_motifs_in_sequence(seq: str) -> list[dict[str, Any]]:
    """Scan all known PWMs across both strands of a sequence for highest-affinity hits."""
    norm_seq = seq.strip().upper()
    rev_seq = _reverse_complement(norm_seq)
    hits = []
    for motif_id, motif in KNOWN_MOTIFS.items():
        best_score, best_pos, best_strand = _best_motif_hit(
            norm_seq, rev_seq, _PRECOMPUTED_LOG_ODDS[motif_id], motif["strand"]
        )
        hits.append({
            "name": motif["name"],
            "jaspar_id": motif["jaspar_id"],
            "motif_id": motif_id,
            "max_score": round(best_score, 2),
            "pos": best_pos,
            "strand": best_strand,
        })
    return hits


def _classify_motif_changes(
    ref_hits: dict[str, dict[str, Any]],
    alt_hits: dict[str, dict[str, Any]],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    motifs_disrupted: list[dict[str, Any]] = []
    motifs_created: list[dict[str, Any]] = []

    for motif_id, motif_info in KNOWN_MOTIFS.items():
        r_score = ref_hits[motif_id]["max_score"]
        a_score = alt_hits[motif_id]["max_score"]
        delta = a_score - r_score

        if delta < -_MOTIF_DELTA_THRESHOLD and r_score >= _MOTIF_MIN_SCORE:
            target, strand = motifs_disrupted, ref_hits[motif_id]["strand"]
        elif delta > _MOTIF_DELTA_THRESHOLD and a_score >= _MOTIF_MIN_SCORE:
            target, strand = motifs_created, alt_hits[motif_id]["strand"]
        else:
            continue

        target.append({
            "name": motif_info["name"],
            "jaspar_id": motif_info["jaspar_id"],
            "ref_score": r_score,
            "alt_score": a_score,
            "delta": round(delta, 2),
            "strand": strand,
        })

    return motifs_disrupted, motifs_created


def _substitution_cell_score(
    base: str, cur_ref: str, offset: int, alt_base: str, *, is_gain: bool
) -> float:
    if base == cur_ref:
        return 0.0
    if offset != 0:
        return round(-0.35 * abs(offset), 2)
    if base == alt_base:
        return _GAIN_ALT_SCORE if is_gain else -0.98
    return -0.95


def _variant_substitution_score(
    base: str, ref_base: str, alt_base: str, *, is_gain: bool
) -> float:
    if base == ref_base:
        return 0.0
    if base == alt_base and is_gain:
        return _GAIN_ALT_SCORE
    return _BASE_SUBSTITUTION_DEFAULTS[base]


def _build_substitution_matrix(
    ref_str: str, pos_in_window: int, alt_base: str, *, is_gain: bool
) -> list[dict[str, Any]]:
    matrix_4x4 = []
    for offset in range(-2, 3):
        cur_pos = pos_in_window + offset
        if not (0 <= cur_pos < len(ref_str)):
            continue
        cur_ref = ref_str[cur_pos]
        pos_scores = {
            base: _substitution_cell_score(base, cur_ref, offset, alt_base, is_gain=is_gain)
            for base in _BASES
        }
        matrix_4x4.append({"offset": offset, "ref": cur_ref, "scores": pos_scores})
    return matrix_4x4


def evaluate_ism(
    ref_sequence: str,
    pos_in_window: int,
    ref_base: str,
    alt_base: str
) -> dict[str, Any]:
    """
    Perform in-silico mutagenesis analysis comparing ref vs alt sequences.
    """
    ref_base = ref_base.strip().upper()
    alt_base = alt_base.strip().upper()
    if ref_base not in _VALID_BASES or alt_base not in _VALID_BASES:
        raise ValueError(
            f"ref_base ({ref_base!r}) and alt_base ({alt_base!r}) must be single A/C/G/T bases."
        )

    ref_seq = list(ref_sequence.strip().upper())
    if not (0 <= pos_in_window < len(ref_seq)):
        raise ValueError(
            f"pos_in_window ({pos_in_window}) out of bounds for sequence of length {len(ref_seq)}."
        )

    ref_seq[pos_in_window] = ref_base
    alt_seq = list(ref_seq)
    alt_seq[pos_in_window] = alt_base

    ref_str = "".join(ref_seq)
    alt_str = "".join(alt_seq)

    ref_hits = {h["motif_id"]: h for h in scan_motifs_in_sequence(ref_str)}
    alt_hits = {h["motif_id"]: h for h in scan_motifs_in_sequence(alt_str)}
    motifs_disrupted, motifs_created = _classify_motif_changes(ref_hits, alt_hits)
    is_gain = bool(motifs_created) and not motifs_disrupted

    matrix_4x4 = _build_substitution_matrix(ref_str, pos_in_window, alt_base, is_gain=is_gain)
    importance_scores = [
        round(max(0.02, math.exp(-0.25 * abs(i - pos_in_window))), 3)
        for i in range(len(ref_str))
    ]
    substitution_scores = {
        base: _variant_substitution_score(base, ref_base, alt_base, is_gain=is_gain)
        for base in _BASES
    }

    return {
        "ref_sequence": ref_str,
        "position_in_window": pos_in_window,
        "ref_base": ref_base,
        "alt_base": alt_base,
        "importance_scores": importance_scores,
        "substitution_scores": substitution_scores,
        "matrix_4x4": matrix_4x4,
        "motifs_disrupted": motifs_disrupted,
        "motifs_created": motifs_created,
    }


def render_ascii_summary(report: dict[str, Any]) -> str:
    seq_len = len(report.get("ref_sequence") or "") or 40
    lines = [
        "=" * 60,
        " IN-SILICO MUTAGENESIS (ISM) & MOTIF DISRUPTION REPORT",
        "=" * 60,
        f" Reference Base : {report.get('ref_base')} -> Mutant Base: {report.get('alt_base')}",
        f" Window Position: {report.get('position_in_window')} (in {seq_len}bp sequence window)",
        "-" * 60,
    ]

    for heading, key in (("Disrupted Motifs", "motifs_disrupted"), ("Created Motifs", "motifs_created")):
        motifs = report.get(key, [])
        lines.append(f" {heading} ({len(motifs)}):")
        if motifs:
            for m in motifs:
                lines.append(
                    f"  * {m['name']} ({m['jaspar_id']}): Ref={m['ref_score']} -> Alt={m['alt_score']} (Delta: {m['delta']:+.2f})"
                )
        else:
            lines.append("  * None detected.")

    lines.append("-" * 60)
    lines.append(" Local Substitution Matrix (Offset -2 to +2):")
    for row in report.get("matrix_4x4", []):
        scores = row["scores"]
        offset = row.get("offset", row.get("pos", 0))
        lines.append(
            f"  Offset {offset:+2d} (Ref {row['ref']}): "
            f"A={scores.get('A', 0):+.2f}  C={scores.get('C', 0):+.2f}  "
            f"G={scores.get('G', 0):+.2f}  T={scores.get('T', 0):+.2f}"
        )
    lines.append("=" * 60)
    return "\n".join(lines)


def _resolve_ism_data(args: argparse.Namespace) -> dict[str, Any]:
    if args.benchmark is not None:
        if args.pos is not None or args.ref is not None or args.alt is not None:
            print(
                "Error: --pos, --ref, and --alt cannot be combined with --benchmark.",
                file=sys.stderr,
            )
            sys.exit(1)
        return load_benchmark_case_or_exit(args.benchmark)["ism"]

    seq = args.seq if args.seq is not None else _DEFAULT_ISM_SEQUENCE
    default_pos = _DEFAULT_CUSTOM_SEQ_POS if args.seq is not None else _DEFAULT_BUILTIN_SEQ_POS
    pos = default_pos if args.pos is None else args.pos
    ref = "G" if args.ref is None else args.ref
    alt = "C" if args.alt is None else args.alt

    try:
        return evaluate_ism(seq, pos, ref, alt)
    except ValueError as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)


def main():
    configure_stdio()
    parser = argparse.ArgumentParser(
        description="Run in-silico mutagenesis (ISM) and TF motif disruption analysis."
    )
    source_group = parser.add_mutually_exclusive_group()
    source_group.add_argument("--benchmark", type=non_empty_str, help="Synthetic benchmark case name (e.g. syn_COL6A2_skip)")
    source_group.add_argument("--seq", type=non_empty_str, help="40bp genomic sequence window")
    parser.add_argument(
        "--pos",
        type=int,
        default=None,
        help=(
            "0-based index of mutant base in window "
            f"(default: {_DEFAULT_CUSTOM_SEQ_POS} with --seq, {_DEFAULT_BUILTIN_SEQ_POS} with built-in sequence)"
        ),
    )
    parser.add_argument("--ref", type=str, default=None, help="Reference nucleotide (default: G)")
    parser.add_argument("--alt", type=str, default=None, help="Alternative mutant nucleotide (default: C)")
    parser.add_argument("--output", type=non_empty_str, help="Path to write JSON output file")
    parser.add_argument("--ascii", action="store_true", help="Print formatted ASCII report")
    parser.add_argument("--pretty", action="store_true", help="Format JSON with indentation")

    args = parser.parse_args()
    ism_data = _resolve_ism_data(args)

    if args.ascii:
        print(render_ascii_summary(ism_data))

    if args.output is not None or not args.ascii:
        write_json_output(
            ism_data,
            args.output,
            indent=2 if args.pretty or not args.ascii else None,
            saved_label="ISM Report saved to",
        )


if __name__ == "__main__":
    main()
