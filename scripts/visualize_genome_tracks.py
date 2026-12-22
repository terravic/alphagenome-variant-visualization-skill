#!/usr/bin/env python3
"""
Multi-Track Epigenomic & Expression Genome Browser Visualizer

Generates synchronized genomic signal tracks (Ref vs. Alt overlay and Delta
difference) for RNA-seq, DNase accessibility, H3K27ac, and H3K4me3 alongside
gene exon annotations.
"""

import argparse
import importlib.util
from pathlib import Path
import sys
from typing import Any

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

_MAX_PLOT_MAGNITUDE = 1e150

_TRACK_SPECS = (
    ("RNA-seq Expression", "rna_seq", "#0ea5e9", "#f97316"),
    ("DNase-seq Chromatin Accessibility", "dnase", "#10b981", "#ef4444"),
    ("H3K27ac Active Regulatory Mark", "h3k27ac", "#8b5cf6", "#f59e0b"),
    ("H3K4me3 Promoter Mark", "h3k4me3", "#ec4899", "#6366f1"),
)


def _has_matplotlib() -> bool:
    if "HAS_MATPLOTLIB" in globals():
        return bool(globals()["HAS_MATPLOTLIB"])
    return importlib.util.find_spec("matplotlib") is not None


def __getattr__(name: str) -> Any:
    if name == "HAS_MATPLOTLIB":
        return _has_matplotlib()
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def _validate_plot_number(value: Any, description: str) -> float:
    if not is_finite_number(value):
        raise ValueError(f"Cannot render static track plot: {description} must be finite numbers.")
    parsed = float(value)
    if abs(parsed) > _MAX_PLOT_MAGNITUDE:
        raise ValueError(
            f"Cannot render static track plot: {description} exceed safe plotting range (+/-{_MAX_PLOT_MAGNITUDE:.0e})."
        )
    return parsed


def _validate_plot_series(values: list[Any], description: str) -> list[float]:
    return [_validate_plot_number(v, description) for v in values]


def _exon_color(exon: dict[str, Any]) -> str:
    if exon.get("skipped", False):
        return "#ef4444"
    if exon.get("is_enhancer", False):
        return "#10b981"
    if exon.get("is_promoter", False):
        return "#6366f1"
    return "#3b82f6"


def _plot_gene_model(ax_gene: Any, tracks_data: dict[str, Any], coords: list[float], patches: Any) -> None:
    ax_gene.set_title("Gene Model Annotation", fontsize=10, loc="left", fontweight="bold")
    raw_gene_model = tracks_data.get("gene_model")
    if raw_gene_model is None:
        gene_model: dict[str, Any] = {}
    elif isinstance(raw_gene_model, dict):
        gene_model = raw_gene_model
    else:
        raise ValueError("Cannot render static track plot: 'gene_model' must be a JSON object.")

    raw_exons = gene_model.get("exons")
    if raw_exons is None:
        exons: list[dict[str, Any]] = []
    elif isinstance(raw_exons, list) and all(isinstance(ex, dict) for ex in raw_exons):
        exons = raw_exons
    else:
        raise ValueError("Cannot render static track plot: 'gene_model.exons' must be a list of objects.")

    min_x, max_x = min(coords), max(coords)
    ax_gene.plot([min_x, max_x], [0.5, 0.5], color="#64748b", lw=2, zorder=1)

    for ex in exons:
        raw_start = ex.get("start")
        raw_end = ex.get("end")
        e_start = min_x if raw_start is None else _validate_plot_number(raw_start, "exon start/end")
        e_end = max_x if raw_end is None else _validate_plot_number(raw_end, "exon start/end")
        if e_end < e_start:
            raise ValueError("Cannot render static track plot: exon 'end' must be >= 'start'.")
        exon_span = e_end - e_start
        rect = patches.Rectangle((e_start, 0.2), max(10.0, exon_span), 0.6, color=_exon_color(ex), zorder=2)
        ax_gene.add_patch(rect)
        ax_gene.text(
            e_start + exon_span / 2.0,
            0.5,
            str(ex.get("name") or "Exon"),
            color="white",
            ha="center",
            va="center",
            fontsize=8,
            fontweight="bold",
            clip_on=True,
            zorder=3,
        )

    ax_gene.set_ylim(0, 1)
    ax_gene.set_yticks([])
    ax_gene.grid(False)


def _plot_signal_track(
    ax: Any,
    label: str,
    raw_track: Any,
    coords: list[float],
    col_ref: str,
    col_alt: str,
) -> None:
    if raw_track is None:
        track: dict[str, Any] = {}
    elif isinstance(raw_track, dict):
        track = raw_track
    else:
        raise ValueError(f"Cannot render static track plot: track '{label}' must be a JSON object.")

    unit = str(track.get("unit") or "Signal")
    ax.set_title(f"{label} ({unit})", fontsize=10, loc="left", fontweight="bold")

    for series_key, series_label, color, linestyle in (
        ("ref", "Ref Allele", col_ref, "-"),
        ("alt", "Alt Allele", col_alt, "--"),
    ):
        vals = track.get(series_key)
        if vals is None:
            continue
        if not isinstance(vals, list):
            raise ValueError(f"Cannot render static track plot: '{series_key}' series in '{label}' must be a list.")
        if not vals or len(vals) != len(coords):
            continue
        parsed_vals = _validate_plot_series(vals, f"'{series_key}' values in '{label}'")
        ax.plot(coords, parsed_vals, label=series_label, color=color, lw=1.8, linestyle=linestyle)
        ax.fill_between(coords, parsed_vals, color=color, alpha=0.15)

    handles, _ = ax.get_legend_handles_labels()
    if handles:
        ax.legend(loc="upper right", fontsize=8)
    ax.set_ylabel(unit, fontsize=8)
    ax.grid(True, linestyle=":", alpha=0.6)


def generate_static_plot(tracks_data: dict[str, Any], output_path: str, title: str = "Genomic Tracks"):
    """Render multi-track stacked plots using matplotlib and save to image."""
    if not _has_matplotlib():
        raise RuntimeError("matplotlib is required to render static track plots.")

    if not isinstance(tracks_data, dict):
        raise ValueError("Cannot render static track plot: tracks_data must be a JSON object.")

    raw_coords = tracks_data.get("coordinates", [])
    if not isinstance(raw_coords, list) or not raw_coords:
        raise ValueError("Cannot render static track plot: 'coordinates' is empty.")
    coords = _validate_plot_series(raw_coords, "'coordinates'")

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
            _plot_signal_track(ax, label, tracks_data.get(key), coords, col_ref, col_alt)

        axes[-1].set_xlabel("Genomic Position (GRCh38 / bp)", fontsize=10, fontweight="bold")
        fig.tight_layout()
        Path(output_path).parent.resolve().mkdir(parents=True, exist_ok=True)
        fig.savefig(output_path, dpi=200, bbox_inches="tight")
    finally:
        plt.close(fig)
    print(f"Static track figure rendered to: {output_path}")


def _load_tracks_payload(args: argparse.Namespace) -> tuple[dict[str, Any], str]:
    if args.benchmark is not None:
        case_data = load_benchmark_case_or_exit(args.benchmark)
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

    case_data = load_benchmark_case_or_exit("syn_COL6A2_skip")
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
        write_json_output(tracks_payload, args.output_json, indent=2, saved_label="Track JSON written to")

    if args.output_plot is not None:
        try:
            generate_static_plot(tracks_payload, args.output_plot, title)
        except (RuntimeError, ValueError, OverflowError, OSError) as e:
            print(f"Error: {e}", file=sys.stderr)
            sys.exit(1)
    elif args.output_json is None:
        coords = tracks_payload.get("coordinates", [])
        if not isinstance(coords, list) or not coords:
            print("Error: Track payload contains no coordinates.", file=sys.stderr)
            sys.exit(1)
        if not all(is_finite_number(c) for c in coords):
            print("Error: Track payload 'coordinates' must contain only finite numbers.", file=sys.stderr)
            sys.exit(1)
        print(f"Tracks loaded for: {sanitize_terminal_text(title)}")
        print(f"Coordinate range: {min(coords)} - {max(coords)} ({len(coords)} bins)")
        print("Available modalities: RNA-seq, DNase-seq, H3K27ac, H3K4me3")


if __name__ == "__main__":
    main()
