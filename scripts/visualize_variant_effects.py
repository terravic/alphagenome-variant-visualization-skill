#!/usr/bin/env python3
"""
Variant Functional Effect & Tissue Sensitivity Visualizer

Generates multi-lineage radar/spider plots, modality differential score bar charts,
and comprehensive variant summary visual assets.
"""

import argparse
import json
from pathlib import Path
import sys
from typing import Any, Dict, List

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
    import numpy as np
    HAS_MATPLOTLIB = True
except ImportError:
    HAS_MATPLOTLIB = False


def generate_tissue_radar_plot(tissue_data: List[Dict[str, Any]], output_path: str, title: str = "Tissue Regulatory Sensitivity"):
    """Render a radar/spider chart comparing Ref baseline and Alt predicted impacts."""
    if not HAS_MATPLOTLIB:
        raise RuntimeError("matplotlib is required to render tissue radar plots.")

    if not isinstance(tissue_data, list) or not tissue_data:
        raise ValueError("Cannot render tissue radar plot: tissue_data is empty.")

    categories = [t.get("lineage", t.get("tissue", "Tissue")) for t in tissue_data]
    ref_vals = [t.get("ref_level", 50.0) for t in tissue_data]
    alt_vals = [t.get("alt_level", 50.0) for t in tissue_data]

    num_vars = len(categories)
    angles = np.linspace(0, 2 * np.pi, num_vars, endpoint=False).tolist()

    # Complete the loop
    ref_vals += ref_vals[:1]
    alt_vals += alt_vals[:1]
    angles += angles[:1]

    fig, ax = plt.subplots(figsize=(7, 7), subplot_kw=dict(polar=True))
    try:
        fig.patch.set_facecolor('#0f172a')
        ax.set_facecolor('#1e293b')

        # Draw categories
        plt.xticks(angles[:-1], categories, color="#e2e8f0", size=10, fontweight="bold")
        ax.tick_params(axis='x', pad=15)
        ax.set_rlabel_position(0)
        plt.yticks([25, 50, 75, 100], ["25", "50", "75", "100"], color="#94a3b8", size=8)
        plt.ylim(0, 110)

        # Plot Ref
        ax.plot(angles, ref_vals, color='#38bdf8', linewidth=2.5, linestyle='solid', label='Ref Baseline')
        ax.fill(angles, ref_vals, color='#38bdf8', alpha=0.25)

        # Plot Alt
        ax.plot(angles, alt_vals, color='#f43f5e', linewidth=2.5, linestyle='solid', label='Alt Impact')
        ax.fill(angles, alt_vals, color='#f43f5e', alpha=0.25)

        ax.grid(color='#475569', linestyle='--', alpha=0.7)
        ax.spines['polar'].set_color('#475569')

        plt.legend(loc='upper right', bbox_to_anchor=(1.2, 1.1), facecolor='#1e293b', edgecolor='#475569', labelcolor='#f8fafc')
        plt.title(title, size=13, color="#f8fafc", weight='bold', y=1.08)

        plt.tight_layout()
        plt.savefig(output_path, dpi=200, bbox_inches='tight', facecolor=fig.get_facecolor())
    finally:
        plt.close(fig)
    print(f"Tissue radar plot rendered to: {output_path}")


def main():
    _configure_stdio()
    parser = argparse.ArgumentParser(
        description="Generate variant regulatory effect summary figures."
    )
    source_group = parser.add_mutually_exclusive_group()
    source_group.add_argument("--benchmark", type=str, help="Synthetic benchmark case name")
    source_group.add_argument("--input", type=str, help="Path to input JSON file")
    parser.add_argument("--output-radar", type=str, help="Save radar plot image (e.g. radar.png)")

    args = parser.parse_args()

    if args.benchmark is not None and not args.benchmark.strip():
        parser.error("--benchmark cannot be empty.")
    if args.input is not None and not args.input.strip():
        parser.error("--input cannot be empty.")
    if args.output_radar is not None and not args.output_radar.strip():
        parser.error("--output-radar cannot be empty.")

    tissue_data = None
    title = "Tissue Regulatory Sensitivity Profile"

    if args.benchmark is not None:
        try:
            with open(DEFAULT_BENCHMARKS_PATH, "r", encoding="utf-8") as f:
                benchmarks = json.load(f)
            if args.benchmark in benchmarks:
                case_data = benchmarks[args.benchmark]
                tissue_data = case_data.get("tissue_sensitivity", [])
                title = f"{case_data.get('variant_id')} ({case_data.get('gene_symbol')}) - Lineage Sensitivity"
            else:
                print(f"Error: Benchmark '{args.benchmark}' not found.", file=sys.stderr)
                sys.exit(1)
        except Exception as e:
            print(f"Error loading benchmarks: {e}", file=sys.stderr)
            sys.exit(1)
    elif args.input is not None:
        try:
            with open(args.input, "r", encoding="utf-8") as f:
                raw = json.load(f)
        except (FileNotFoundError, OSError, json.JSONDecodeError) as e:
            print(f"Error reading input JSON '{args.input}': {e}", file=sys.stderr)
            sys.exit(1)
        if isinstance(raw, dict):
            tissue_data = raw.get("tissue_sensitivity")
        elif isinstance(raw, list):
            tissue_data = raw
        else:
            tissue_data = None

        if not isinstance(tissue_data, list) or not all(isinstance(item, dict) for item in tissue_data):
            print(
                "Error: Input JSON must be an object with a 'tissue_sensitivity' list or a list of lineage objects.",
                file=sys.stderr,
            )
            sys.exit(1)
    else:
        with open(DEFAULT_BENCHMARKS_PATH, "r", encoding="utf-8") as f:
            benchmarks = json.load(f)
            tissue_data = benchmarks["syn_COL6A2_skip"]["tissue_sensitivity"]

    if args.output_radar is not None:
        try:
            generate_tissue_radar_plot(tissue_data, args.output_radar, title)
        except (RuntimeError, ValueError, OSError) as e:
            print(f"Error: {e}", file=sys.stderr)
            sys.exit(1)
    else:
        print(f"Loaded tissue sensitivity data for {len(tissue_data)} lineages:")
        for t in tissue_data:
            delta = t.get("sensitivity_delta")
            delta_str = f"{delta:+.2f}" if isinstance(delta, (int, float)) else "N/A"
            print(f"  * {t.get('lineage')}: Ref={t.get('ref_level')} -> Alt={t.get('alt_level')} (Delta={delta_str})")


if __name__ == "__main__":
    main()
