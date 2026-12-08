#!/usr/bin/env python3
"""
Multi-Track Epigenomic & Expression Genome Browser Visualizer

Generates synchronized genomic signal tracks (Ref vs. Alt overlay and Delta
difference) for RNA-seq, DNase accessibility, H3K27ac, and H3K4me3 alongside
gene exon annotations.
"""

import argparse
import json
from pathlib import Path
import sys
from typing import Any, Dict

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_BENCHMARKS_PATH = REPO_ROOT / "tests" / "synthetic_benchmarks.json"


def _configure_stdio() -> None:
    """Ensure stdout/stderr never fail on non-ASCII characters under legacy locales."""
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(encoding="utf-8", errors="replace")

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.patches as patches
    HAS_MATPLOTLIB = True
except ImportError:
    HAS_MATPLOTLIB = False


def generate_static_plot(tracks_data: Dict[str, Any], output_path: str, title: str = "Genomic Tracks"):
    """Render multi-track stacked plots using matplotlib and save to image."""
    if not HAS_MATPLOTLIB:
        raise RuntimeError("matplotlib is required to render static track plots.")

    if not isinstance(tracks_data, dict):
        raise ValueError("Cannot render static track plot: tracks_data must be a JSON object.")

    coords = tracks_data.get("coordinates", [])
    if not isinstance(coords, list) or not coords:
        raise ValueError("Cannot render static track plot: 'coordinates' is empty.")

    fig, axes = plt.subplots(5, 1, figsize=(12, 10), sharex=True, gridspec_kw={"height_ratios": [0.8, 2, 2, 2, 2]})
    try:
        fig.suptitle(title, fontsize=14, fontweight="bold", y=0.98)

        # 1. Gene Model Track
        ax_gene = axes[0]
        ax_gene.set_title("Gene Model Annotation", fontsize=10, loc="left", fontweight="bold")
        gene_model = tracks_data.get("gene_model", {})
        exons = gene_model.get("exons", [])

        # Draw backbone intron line
        min_x, max_x = coords[0], coords[-1]
        ax_gene.plot([min_x, max_x], [0.5, 0.5], color="#64748b", lw=2, zorder=1)

        for ex in exons:
            e_start = ex.get("start", min_x)
            e_end = ex.get("end", max_x)
            is_skipped = ex.get("skipped", False)
            is_promoter = ex.get("is_promoter", False)
            is_enhancer = ex.get("is_enhancer", False)

            color = "#ef4444" if is_skipped else ("#10b981" if is_enhancer else ("#6366f1" if is_promoter else "#3b82f6"))
            rect = patches.Rectangle((e_start, 0.2), max(10, e_end - e_start), 0.6, color=color, zorder=2)
            ax_gene.add_patch(rect)
            ax_gene.text((e_start + e_end) / 2, 0.5, ex.get("name", "Exon"), color="white", ha="center", va="center", fontsize=8, fontweight="bold", zorder=3)

        ax_gene.set_ylim(0, 1)
        ax_gene.set_yticks([])
        ax_gene.grid(False)

        # Helper for signal tracks
        track_configs = [
            ("RNA-seq Expression", "rna_seq", axes[1], "#0ea5e9", "#f97316"),
            ("DNase-seq Chromatin Accessibility", "dnase", axes[2], "#10b981", "#ef4444"),
            ("H3K27ac Active Regulatory Mark", "h3k27ac", axes[3], "#8b5cf6", "#f59e0b"),
            ("H3K4me3 Promoter Mark", "h3k4me3", axes[4], "#ec4899", "#6366f1")
        ]

        for label, key, ax, col_ref, col_alt in track_configs:
            track = tracks_data.get(key, {})
            ref_vals = track.get("ref", [])
            alt_vals = track.get("alt", [])
            unit = track.get("unit", "Signal")

            ax.set_title(f"{label} ({unit})", fontsize=10, loc="left", fontweight="bold")
            if ref_vals and len(ref_vals) == len(coords):
                ax.plot(coords, ref_vals, label="Ref Allele", color=col_ref, lw=1.8)
                ax.fill_between(coords, ref_vals, color=col_ref, alpha=0.15)
            if alt_vals and len(alt_vals) == len(coords):
                ax.plot(coords, alt_vals, label="Alt Allele", color=col_alt, lw=1.8, linestyle="--")
                ax.fill_between(coords, alt_vals, color=col_alt, alpha=0.15)

            if ax.get_legend_handles_labels()[0]:
                ax.legend(loc="upper right", fontsize=8)
            ax.set_ylabel(unit, fontsize=8)
            ax.grid(True, linestyle=":", alpha=0.6)

        axes[-1].set_xlabel("Genomic Position (GRCh38 / bp)", fontsize=10, fontweight="bold")
        plt.tight_layout()
        plt.savefig(output_path, dpi=200, bbox_inches="tight")
    finally:
        plt.close(fig)
    print(f"Static track figure rendered to: {output_path}")


def main():
    _configure_stdio()
    parser = argparse.ArgumentParser(
        description="Visualize multi-track genomic signals for variant loci."
    )
    source_group = parser.add_mutually_exclusive_group()
    source_group.add_argument("--benchmark", type=str, help="Synthetic benchmark case name (e.g. syn_COL6A2_skip)")
    source_group.add_argument("--input", type=str, help="Path to input JSON containing track definitions")
    parser.add_argument("--output-json", type=str, help="Export track data as JSON")
    parser.add_argument("--output-plot", type=str, help="Save static track visualization image (e.g. tracks.png or tracks.svg)")

    args = parser.parse_args()

    if args.benchmark is not None and not args.benchmark.strip():
        parser.error("--benchmark cannot be empty.")
    if args.input is not None and not args.input.strip():
        parser.error("--input cannot be empty.")
    if args.output_json is not None and not args.output_json.strip():
        parser.error("--output-json cannot be empty.")
    if args.output_plot is not None and not args.output_plot.strip():
        parser.error("--output-plot cannot be empty.")

    tracks_payload = None
    title = "AlphaGenome Multi-Track Genomic Profile"

    if args.benchmark is not None:
        try:
            with open(DEFAULT_BENCHMARKS_PATH, "r", encoding="utf-8") as f:
                benchmarks = json.load(f)
            if args.benchmark in benchmarks:
                case_data = benchmarks[args.benchmark]
                tracks_payload = case_data.get("tracks", {})
                title = f"{case_data.get('variant_id')} ({case_data.get('gene_symbol')}) - Multi-Track Profile"
            else:
                print(f"Error: Benchmark '{args.benchmark}' not found.", file=sys.stderr)
                sys.exit(1)
        except Exception as e:
            print(f"Error reading benchmarks: {e}", file=sys.stderr)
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
        tracks_payload = raw_data.get("tracks", raw_data)
        if not isinstance(tracks_payload, dict):
            print("Error: 'tracks' field must be a JSON object.", file=sys.stderr)
            sys.exit(1)
    else:
        with open(DEFAULT_BENCHMARKS_PATH, "r", encoding="utf-8") as f:
            benchmarks = json.load(f)
            tracks_payload = benchmarks["syn_COL6A2_skip"]["tracks"]
            title = "COL6A2 Synthetic Splice Variant - Multi-Track Profile"

    if args.output_json is not None:
        with open(args.output_json, "w", encoding="utf-8") as f:
            json.dump(tracks_payload, f, indent=2)
        print(f"Track JSON written to {args.output_json}")

    if args.output_plot is not None:
        try:
            generate_static_plot(tracks_payload, args.output_plot, title)
        except (RuntimeError, ValueError, OSError) as e:
            print(f"Error: {e}", file=sys.stderr)
            sys.exit(1)
    elif args.output_json is None:
        coords = tracks_payload.get("coordinates", [])
        if not isinstance(coords, list) or not coords:
            print("Error: Track payload contains no coordinates.", file=sys.stderr)
            sys.exit(1)
        print(f"Tracks loaded for: {title}")
        print(f"Coordinate range: {coords[0]} - {coords[-1]} ({len(coords)} bins)")
        print("Available modalities: RNA-seq, DNase-seq, H3K27ac, H3K4me3")


if __name__ == "__main__":
    main()
