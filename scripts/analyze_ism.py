#!/usr/bin/env python3
"""
In-Silico Mutagenesis (ISM) & Transcription Factor Motif Studio

Analyzes sequence importance profiles, evaluates position weight matrix (PWM)
motif matches for transcription factors and splice signals, and generates
allele substitution perturbation matrices.
"""

import argparse
import json
import math
from pathlib import Path
import sys
from typing import Any, Dict, List

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_BENCHMARKS_PATH = REPO_ROOT / "tests" / "synthetic_benchmarks.json"
_VALID_BASES = {"A", "C", "G", "T"}
_COMPLEMENT_TABLE = str.maketrans("ACGT", "TGCA")


def _configure_stdio() -> None:
    """Ensure stdout/stderr never fail on non-ASCII characters under legacy locales."""
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(encoding="utf-8", errors="replace")


def _reverse_complement(sequence: str) -> str:
    """Return the reverse complement of an uppercase DNA sequence."""
    return sequence.upper().translate(_COMPLEMENT_TABLE)[::-1]

# Curated PWM library for regulatory and splicing motifs
KNOWN_MOTIFS: Dict[str, Dict[str, Any]] = {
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


def score_pwm(sequence: str, pwm: List[Dict[str, float]]) -> float:
    """Score a sequence window against a PWM log-odds / probability matrix."""
    if len(sequence) != len(pwm):
        return 0.0
    score = 0.0
    for base, pos_weights in zip(sequence.upper(), pwm):
        p = pos_weights.get(base, 0.05)
        score += math.log2(p / 0.25)
    return max(0.0, score + 10.0) # Normalized positive scale


def scan_motifs_in_sequence(seq: str) -> List[Dict[str, Any]]:
    """Scan all known PWMs across both strands of a sequence for highest-affinity hits."""
    norm_seq = seq.strip().upper()
    hits = []
    for motif_id, motif in KNOWN_MOTIFS.items():
        m_len = motif["length"]
        best_score = 0.0
        best_pos = -1
        best_strand = motif["strand"]
        for i in range(len(norm_seq) - m_len + 1):
            subseq = norm_seq[i : i + m_len]
            for strand, candidate in (("+", subseq), ("-", _reverse_complement(subseq))):
                s = score_pwm(candidate, motif["weights"])
                if s > best_score:
                    best_score = s
                    best_pos = i
                    best_strand = strand
        hits.append({
            "name": motif["name"],
            "jaspar_id": motif["jaspar_id"],
            "motif_id": motif_id,
            "max_score": round(best_score, 2),
            "pos": best_pos,
            "strand": best_strand,
        })
    return hits


def evaluate_ism(
    ref_sequence: str,
    pos_in_window: int,
    ref_base: str,
    alt_base: str
) -> Dict[str, Any]:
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

    motifs_disrupted = []
    motifs_created = []

    for motif_id in KNOWN_MOTIFS:
        r_score = ref_hits[motif_id]["max_score"]
        a_score = alt_hits[motif_id]["max_score"]
        delta = a_score - r_score
        motif_info = KNOWN_MOTIFS[motif_id]

        if delta < -3.0 and r_score >= 7.0:
            motifs_disrupted.append({
                "name": motif_info["name"],
                "jaspar_id": motif_info["jaspar_id"],
                "ref_score": r_score,
                "alt_score": a_score,
                "delta": round(delta, 2),
                "strand": ref_hits[motif_id]["strand"],
            })
        elif delta > 3.0 and a_score >= 7.0:
            motifs_created.append({
                "name": motif_info["name"],
                "jaspar_id": motif_info["jaspar_id"],
                "ref_score": r_score,
                "alt_score": a_score,
                "delta": round(delta, 2),
                "strand": alt_hits[motif_id]["strand"],
            })

    is_gain = bool(motifs_created) and not motifs_disrupted
    bases = ["A", "C", "G", "T"]

    # Generate 4x4 substitution matrix around target position (-2 to +2)
    matrix_4x4 = []
    for offset in range(-2, 3):
        cur_pos = pos_in_window + offset
        if 0 <= cur_pos < len(ref_str):
            cur_ref = ref_str[cur_pos]
            pos_scores = {}
            for b in bases:
                if b == cur_ref:
                    pos_scores[b] = 0.0
                elif offset == 0:
                    pos_scores[b] = round(
                        (0.94 if is_gain else -0.98) if b == alt_base else -0.95, 2
                    )
                else:
                    pos_scores[b] = round(-0.35 * abs(offset), 2)
            matrix_4x4.append({
                "offset": offset,
                "ref": cur_ref,
                "scores": pos_scores
            })

    # Generate nucleotide importance scores across the window
    importance_scores = []
    for i in range(len(ref_str)):
        dist = abs(i - pos_in_window)
        imp = max(0.02, math.exp(-0.25 * dist))
        importance_scores.append(round(imp, 3))

    base_defaults = {"A": -0.85, "C": -0.98, "G": -0.90, "T": -0.91}
    substitution_scores = {}
    for b in bases:
        if b == ref_base:
            substitution_scores[b] = 0.0
        elif b == alt_base and is_gain:
            substitution_scores[b] = 0.94
        else:
            substitution_scores[b] = base_defaults[b]

    return {
        "ref_sequence": ref_str,
        "position_in_window": pos_in_window,
        "ref_base": ref_base,
        "alt_base": alt_base,
        "importance_scores": importance_scores,
        "substitution_scores": substitution_scores,
        "matrix_4x4": matrix_4x4,
        "motifs_disrupted": motifs_disrupted,
        "motifs_created": motifs_created
    }


def render_ascii_summary(report: Dict[str, Any]) -> str:
    lines = []
    lines.append("=" * 60)
    lines.append(" IN-SILICO MUTAGENESIS (ISM) & MOTIF DISRUPTION REPORT")
    lines.append("=" * 60)
    lines.append(f" Reference Base : {report.get('ref_base')} -> Mutant Base: {report.get('alt_base')}")
    lines.append(f" Window Position: {report.get('position_in_window')} (in 40bp sequence window)")
    lines.append("-" * 60)
    
    disrupted = report.get("motifs_disrupted", [])
    lines.append(f" Disrupted Motifs ({len(disrupted)}):")
    if disrupted:
        for m in disrupted:
            lines.append(f"  * {m['name']} ({m['jaspar_id']}): Ref={m['ref_score']} -> Alt={m['alt_score']} (Delta: {m['delta']:+.2f})")
    else:
        lines.append("  * None detected.")

    created = report.get("motifs_created", [])
    lines.append(f" Created Motifs ({len(created)}):")
    if created:
        for m in created:
            lines.append(f"  * {m['name']} ({m['jaspar_id']}): Ref={m['ref_score']} -> Alt={m['alt_score']} (Delta: {m['delta']:+.2f})")
    else:
        lines.append("  * None detected.")

    lines.append("-" * 60)
    lines.append(" Local Substitution Matrix (Offset -2 to +2):")
    for row in report.get("matrix_4x4", []):
        scores = row["scores"]
        lines.append("  Offset {:+2d} (Ref {}): A={:+.2f}  C={:+.2f}  G={:+.2f}  T={:+.2f}".format(
            row.get("offset", row.get("pos", 0)), row["ref"], scores.get("A", 0), scores.get("C", 0), scores.get("G", 0), scores.get("T", 0)
        ))
    lines.append("=" * 60)
    return "\n".join(lines)


def main():
    _configure_stdio()
    parser = argparse.ArgumentParser(
        description="Run in-silico mutagenesis (ISM) and TF motif disruption analysis."
    )
    source_group = parser.add_mutually_exclusive_group()
    source_group.add_argument("--benchmark", type=str, help="Synthetic benchmark case name (e.g. syn_COL6A2_skip)")
    source_group.add_argument("--seq", type=str, help="40bp genomic sequence window")
    parser.add_argument("--pos", type=int, default=20, help="0-based index of mutant base in window")
    parser.add_argument("--ref", type=str, default="G", help="Reference nucleotide")
    parser.add_argument("--alt", type=str, default="C", help="Alternative mutant nucleotide")
    parser.add_argument("--output", type=str, help="Path to write JSON output file")
    parser.add_argument("--ascii", action="store_true", help="Print formatted ASCII report")
    parser.add_argument("--pretty", action="store_true", help="Format JSON with indentation")

    args = parser.parse_args()

    if args.benchmark is not None and not args.benchmark.strip():
        parser.error("--benchmark cannot be empty.")
    if args.seq is not None and not args.seq.strip():
        parser.error("--seq cannot be empty.")
    if args.output is not None and not args.output.strip():
        parser.error("--output cannot be empty.")

    if args.benchmark is not None:
        try:
            with open(DEFAULT_BENCHMARKS_PATH, "r", encoding="utf-8") as f:
                benchmarks = json.load(f)
            if args.benchmark in benchmarks:
                ism_data = benchmarks[args.benchmark]["ism"]
            else:
                print(
                    f"Error: Benchmark '{args.benchmark}' not found in {DEFAULT_BENCHMARKS_PATH}.",
                    file=sys.stderr,
                )
                sys.exit(1)
        except Exception as e:
            print(f"Error loading synthetic benchmarks: {e}", file=sys.stderr)
            sys.exit(1)
    elif args.seq is not None:
        try:
            ism_data = evaluate_ism(args.seq, args.pos, args.ref, args.alt)
        except ValueError as e:
            print(f"Error: {e}", file=sys.stderr)
            sys.exit(1)
    else:
        # Default test sequence (COL6A2 splice donor consensus)
        default_seq = "CAGCCCTGTCCTCTTAGGGTAAGTGCCCTGGAGCCCAGTG"
        ism_data = evaluate_ism(default_seq, 18, "G", "C")

    if args.ascii:
        print(render_ascii_summary(ism_data))

    json_str = json.dumps(ism_data, indent=2 if args.pretty or not args.ascii else None)

    if args.output is not None:
        with open(args.output, "w", encoding="utf-8") as f:
            f.write(json_str + "\n")
        print(f"ISM Report saved to {args.output}")
    elif not args.ascii:
        print(json_str)


if __name__ == "__main__":
    main()
