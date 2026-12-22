#!/usr/bin/env python3
"""
Variant Functional Effect & Tissue Sensitivity Visualizer

Generates multi-lineage radar/spider plots, modality differential score bar charts,
and comprehensive variant summary visual assets.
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
    )
except ImportError:
    from _cli_common import (
        configure_stdio,
        is_finite_number,
        load_benchmark_case_or_exit,
        load_json_or_exit,
        non_empty_str,
        sanitize_terminal_text,
    )

_MIN_RADAR_LEVEL = 0.0
_MAX_RADAR_LEVEL = 100.0


def _has_matplotlib() -> bool:
    if "HAS_MATPLOTLIB" in globals():
        return bool(globals()["HAS_MATPLOTLIB"])
    return (
        importlib.util.find_spec("matplotlib") is not None
        and importlib.util.find_spec("numpy") is not None
    )


def __getattr__(name: str) -> Any:
    if name == "HAS_MATPLOTLIB":
        return _has_matplotlib()
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def _resolve_lineage_label(entry: dict[str, Any], default: str) -> str:
    for key in ("lineage", "tissue"):
        raw = entry.get(key)
        if isinstance(raw, str):
            cleaned = sanitize_terminal_text(raw).strip()
            if cleaned:
                return cleaned
    return default


def _parse_level(value: Any, field: str, default: float = 50.0) -> float:
    if value is None:
        return default
    if not is_finite_number(value):
        raise ValueError(f"Cannot render tissue radar plot: '{field}' must be a finite number.")
    parsed = float(value)
    if not (_MIN_RADAR_LEVEL <= parsed <= _MAX_RADAR_LEVEL):
        raise ValueError(
            f"Cannot render tissue radar plot: '{field}' must be between {_MIN_RADAR_LEVEL:g} and {_MAX_RADAR_LEVEL:g}."
        )
    return parsed


def generate_tissue_radar_plot(
    tissue_data: list[dict[str, Any]],
    output_path: str,
    title: str = "Tissue Regulatory Sensitivity",
):
    """Render a radar/spider chart comparing Ref baseline and Alt predicted impacts."""
    if not _has_matplotlib():
        raise RuntimeError("matplotlib and numpy are required to render tissue radar plots.")

    if not isinstance(tissue_data, list) or not tissue_data:
        raise ValueError("Cannot render tissue radar plot: tissue_data is empty.")
    if not all(isinstance(item, dict) for item in tissue_data):
        raise ValueError("Cannot render tissue radar plot: every tissue_data entry must be a JSON object.")

    categories = [_resolve_lineage_label(t, "Tissue") for t in tissue_data]
    ref_vals = [_parse_level(t.get("ref_level"), "ref_level") for t in tissue_data]
    alt_vals = [_parse_level(t.get("alt_level"), "alt_level") for t in tissue_data]

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np
    except ImportError as exc:
        raise RuntimeError("matplotlib and numpy are required to render tissue radar plots.") from exc

    angles = np.linspace(0, 2 * np.pi, len(categories), endpoint=False).tolist()

    # Complete the loop
    ref_vals += ref_vals[:1]
    alt_vals += alt_vals[:1]
    angles += angles[:1]

    fig, ax = plt.subplots(figsize=(7, 7), subplot_kw=dict(polar=True))
    try:
        fig.patch.set_facecolor("#0f172a")
        ax.set_facecolor("#1e293b")

        ax.set_xticks(angles[:-1])
        ax.set_xticklabels(categories, color="#e2e8f0", size=10, fontweight="bold")
        ax.tick_params(axis="x", pad=15)
        ax.set_rlabel_position(0)
        ax.set_yticks([25, 50, 75, 100])
        ax.set_yticklabels(["25", "50", "75", "100"], color="#94a3b8", size=8)
        ax.set_ylim(0, 110)

        for vals, color, label in (
            (ref_vals, "#38bdf8", "Ref Baseline"),
            (alt_vals, "#f43f5e", "Alt Impact"),
        ):
            ax.plot(angles, vals, color=color, linewidth=2.5, linestyle="solid", label=label)
            ax.fill(angles, vals, color=color, alpha=0.25)

        ax.grid(color="#475569", linestyle="--", alpha=0.7)
        ax.spines["polar"].set_color("#475569")

        ax.legend(
            loc="upper right",
            bbox_to_anchor=(1.2, 1.1),
            facecolor="#1e293b",
            edgecolor="#475569",
            labelcolor="#f8fafc",
        )
        ax.set_title(title, size=13, color="#f8fafc", weight="bold", y=1.08)

        fig.tight_layout()
        Path(output_path).parent.resolve().mkdir(parents=True, exist_ok=True)
        fig.savefig(output_path, dpi=200, bbox_inches="tight", facecolor=fig.get_facecolor())
    finally:
        plt.close(fig)
    print(f"Tissue radar plot rendered to: {output_path}")


def _load_tissue_data(args: argparse.Namespace) -> tuple[list[dict[str, Any]], str]:
    default_title = "Tissue Regulatory Sensitivity Profile"
    if args.benchmark is not None:
        case_data = load_benchmark_case_or_exit(args.benchmark)
        title = f"{case_data.get('variant_id')} ({case_data.get('gene_symbol')}) - Lineage Sensitivity"
        return case_data.get("tissue_sensitivity", []), title

    if args.input is not None:
        parsed_input = load_json_or_exit(args.input)
        if isinstance(parsed_input, dict):
            tissue_data = parsed_input.get("tissue_sensitivity")
        elif isinstance(parsed_input, list):
            tissue_data = parsed_input
        else:
            tissue_data = None

        if not isinstance(tissue_data, list) or not all(isinstance(item, dict) for item in tissue_data):
            print(
                "Error: Input JSON must be an object with a 'tissue_sensitivity' list or a list of lineage objects.",
                file=sys.stderr,
            )
            sys.exit(1)
        return tissue_data, default_title

    case_data = load_benchmark_case_or_exit("syn_COL6A2_skip")
    return case_data["tissue_sensitivity"], default_title


def main():
    configure_stdio()
    parser = argparse.ArgumentParser(
        description="Generate variant regulatory effect summary figures."
    )
    source_group = parser.add_mutually_exclusive_group()
    source_group.add_argument("--benchmark", type=non_empty_str, help="Synthetic benchmark case name")
    source_group.add_argument("--input", type=non_empty_str, help="Path to input JSON file")
    parser.add_argument("--output-radar", type=non_empty_str, help="Save radar plot image (e.g. radar.png)")

    args = parser.parse_args()
    tissue_data, title = _load_tissue_data(args)

    if args.output_radar is not None:
        try:
            generate_tissue_radar_plot(tissue_data, args.output_radar, title)
        except (RuntimeError, ValueError, OverflowError, OSError) as e:
            print(f"Error: {e}", file=sys.stderr)
            sys.exit(1)
    else:
        print(f"Loaded tissue sensitivity data for {len(tissue_data)} lineages:")
        for t in tissue_data:
            lineage = _resolve_lineage_label(t, "Unknown")
            ref_level = t.get("ref_level")
            alt_level = t.get("alt_level")
            delta = t.get("sensitivity_delta")
            ref_str = str(ref_level) if is_finite_number(ref_level) else "N/A"
            alt_str = str(alt_level) if is_finite_number(alt_level) else "N/A"
            delta_str = f"{delta:+.2f}" if is_finite_number(delta) else "N/A"
            print(f"  * {lineage}: Ref={ref_str} -> Alt={alt_str} (Delta={delta_str})")


if __name__ == "__main__":
    main()
