#!/usr/bin/env python3
"""
Multi-Track Epigenomic & Expression Genome Browser Visualizer

Generates synchronized genomic signal tracks (Ref vs. Alt overlay and Delta
difference) for RNA-seq, DNase accessibility, H3K27ac, and H3K4me3 alongside
gene exon annotations.
"""

import argparse
import importlib.util
import json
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
    )
except ImportError:
    from _cli_common import (
        DEFAULT_BENCHMARKS_PATH,
        REPO_ROOT,
        configure_stdio,
        load_benchmark_case_or_exit,
        load_json_or_exit,
        non_empty_str,
    )

HAS_MATPLOTLIB = importlib.util.find_spec("matplotlib") is not None

_TRACK_SPECS = (
    ("RNA-seq Expression", "rna_seq", "#0ea5e9", "#f97316"),
    ("DNase-seq Chromatin Accessibility", "dnase", "#10b981", "#ef4444"),
    ("H3K27ac Active Regulatory Mark", "h3k27ac", "#8b5cf6", "#f59e0b"),
    ("H3K4me3 Promoter Mark", "h3k4me3", "#ec4899", "#6366f1"),
)


def _exon_color(exon: dict[str, Any]) -> str:
    if exon.get("skipped", False):
        return "#ef4444"
    if exon.get("is_enhancer", False):
        return "#10b981"
    if exon.get("is_promoter", False):
        return "#6366f1"
    return "#3b82f6"


def _plot_gene_model(ax_gene: Any, tracks_data: dict[str, Any], coords: list[Any], patches: Any) -> None:
    ax_gene.set_title("Gene Model Annotation", fontsize=10, loc="left", fontweight="bold")
    exons = tracks_data.get("gene_model", {}).get("exons", [])
    min_x, max_x = coords[0], coords[-1]
    ax_gene.plot([min_x, max_x], [0.5, 0.5], color="#64748b", lw=2, zorder=1)

    for ex in exons:
        e_start = ex.get("start", min_x)
        e_end = ex.get("end", max_x)
        rect = patches.Rectangle((e_start, 0.2), max(10, e_end - e_start), 0.6, color=_exon_color(ex), zorder=2)
        ax_gene.add_patch(rect)
        ax_gene.text(
            (e_start + e_end) / 2,
            0.5,
            ex.get("name", "Exon"),
            color="white",
            ha="center",
            va="center",
            fontsize=8,
            fontweight="bold",
            zorder=3,
        )

    ax_gene.set_ylim(0, 1)
    ax_gene.set_yticks([])
    ax_gene.grid(False)


def _plot_signal_track(
    ax: Any,
    label: str,
    track: dict[str, Any],
    coords: list[Any],
    col_ref: str,
    col_alt: str,
) -> None:
    unit = track.get("unit", "Signal")
    ax.set_title(f"{label} ({unit})", fontsize=10, loc="left", fontweight="bold")

    for series_key, series_label, color, linestyle in (
        ("ref", "Ref Allele", col_ref, "-"),
        ("alt", "Alt Allele", col_alt, "--"),
    ):
        vals = track.get(series_key, [])
        if vals and len(vals) == len(coords):
            ax.plot(coords, vals, label=series_label, color=color, lw=1.8, linestyle=linestyle)
            ax.fill_between(coords, vals, color=color, alpha=0.15)

    handles, _ = ax.get_legend_handles_labels()
    if handles:
        ax.legend(loc="upper right", fontsize=8)
    ax.set_ylabel(unit, fontsize=8)
    ax.grid(True, linestyle=":", alpha=0.6)


def generate_static_plot(tracks_data: dict[str, Any], output_path: str, title: str = "Genomic Tracks"):
    """Render multi-track stacked plots using matplotlib and save to image."""
    if not HAS_MATPLOTLIB:
        raise RuntimeError("matplotlib is required to render static track plots.")

    if not isinstance(tracks_data, dict):
        raise ValueError("Cannot render static track plot: tracks_data must be a JSON object.")

    coords = tracks_data.get("coordinates", [])
    if not isinstance(coords, list) or not coords:
        raise ValueError("Cannot render static track plot: 'coordinates' is empty.")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.patches as patches
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise RuntimeError("matplotlib is required to render static track plots.") from exc

    fig, axes = plt.subplots(
        5, 1, figsize=(12, 10), sharex=True, gridspec_kw={"height_ratios": [0.8, 2, 2, 2, 2]}
    )
    try:
        fig.suptitle(title, fontsize=14, fontweight="bold", y=0.98)
        _plot_gene_model(axes[0], tracks_data, coords, patches)

        for ax, (label, key, col_ref, col_alt) in zip(axes[1:], _TRACK_SPECS):
            _plot_signal_track(ax, label, tracks_data.get(key, {}), coords, col_ref, col_alt)

        axes[-1].set_xlabel("Genomic Position (GRCh38 / bp)", fontsize=10, fontweight="bold")
        fig.tight_layout()
        fig.savefig(output_path, dpi=200, bbox_inches="tight")
    finally:
        plt.close(fig)
    print(f"Static track figure rendered to: {output_path}")


def _load_tracks_payload(args: argparse.Namespace) -> tuple[dict[str, Any], str]:
    if args.benchmark is not None:
        case_data = load_benchmark_case_or_exit(args.benchmark, DEFAULT_BENCHMARKS_PATH)
        title = f"{case_data.get('variant_id')} ({case_data.get('gene_symbol')}) - Multi-Track Profile"
        return case_data.get("tracks", {}), title

    if args.input is not None:
        raw_data = load_json_or_exit(args.input)
        if not isinstance(raw_data, dict):
            print("Error: Input JSON must be a JSON object.", file=sys.stderr)
            sys.exit(1)
        tracks_payload = raw_data.get("tracks", raw_data)
        if not isinstance(tracks_payload, dict):
            print("Error: 'tracks' field must be a JSON object.", file=sys.stderr)
            sys.exit(1)
        return tracks_payload, "AlphaGenome Multi-Track Genomic Profile"

    case_data = load_benchmark_case_or_exit("syn_COL6A2_skip", DEFAULT_BENCHMARKS_PATH)
    return case_data["tracks"], "COL6A2 Synthetic Splice Variant - Multi-Track Profile"


def main():
    configure_stdio()
    parser = argparse.ArgumentParser(
        description="Visualize multi-track genomic signals for variant loci."
    )
    source_group = parser.add_mutually_exclusive_group()
    source_group.add_argument("--benchmark", type=non_empty_str, help="Synthetic benchmark case name (e.g. syn_COL6A2_skip)")
    source_group.add_argument("--input", type=non_empty_str, help="Path to input JSON containing track definitions")
    parser.add_argument("--output-json", type=non_empty_str, help="Export track data as JSON")
    parser.add_argument("--output-plot", type=non_empty_str, help="Save static track visualization image (e.g. tracks.png or tracks.svg)")

    args = parser.parse_args()
    tracks_payload, title = _load_tracks_payload(args)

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
