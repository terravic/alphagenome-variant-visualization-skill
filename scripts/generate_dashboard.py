#!/usr/bin/env python3
"""
AlphaGenome Interactive Dashboard Generator

Compiles variant analysis JSON and synthetic benchmark datasets into a
self-contained, rich interactive HTML5 and WebGL visual dashboard.
"""

import argparse
import json
import os
import sys
from typing import Any, Dict, Optional


def load_template(template_path: Optional[str] = None) -> str:
    """Load HTML dashboard template."""
    if template_path and os.path.exists(template_path):
        with open(template_path, "r", encoding="utf-8") as f:
            return f.read()

    # Default relative paths
    default_locations = [
        "ui/dashboard_template.html",
        os.path.join(os.path.dirname(__file__), "..", "ui", "dashboard_template.html")
    ]

    for loc in default_locations:
        if os.path.exists(loc):
            with open(loc, "r", encoding="utf-8") as f:
                return f.read()

    raise FileNotFoundError("Could not locate ui/dashboard_template.html.")


def build_dashboard(
    data_payload: Dict[str, Any],
    default_case: Optional[str] = None,
    template_path: Optional[str] = None
) -> str:
    """
    Inject JSON data into the HTML template to produce a self-contained dashboard.
    """
    template = load_template(template_path)

    # Normalize data format: if single case passed, wrap in dict
    if "case_id" in data_payload:
        case_key = data_payload["case_id"]
        dict_payload = {case_key: data_payload}
        active_key = case_key
    else:
        dict_payload = data_payload
        if default_case and default_case in dict_payload:
            active_key = default_case
        else:
            active_key = next(iter(dict_payload.keys()))

    json_str = json.dumps(dict_payload, indent=2)

    # Replace placeholder in template
    output_html = template.replace("__BENCHMARK_JSON_PAYLOAD__", json_str)

    # If specific default case requested, set initial active key
    if active_key:
        output_html = output_html.replace(
            'let currentCaseKey = Object.keys(benchmarkData)[0] || "syn_COL6A2_skip";',
            f'let currentCaseKey = "{active_key}";'
        )

    return output_html


def main():
    parser = argparse.ArgumentParser(
        description="Generate rich interactive AlphaGenome HTML dashboard artifact."
    )
    parser.add_argument("--input", type=str, default="tests/synthetic_benchmarks.json", help="Path to input benchmark/analysis JSON file")
    parser.add_argument("--case", type=str, help="Default active benchmark case key")
    parser.add_argument("--template", type=str, help="Custom HTML template path")
    parser.add_argument("--output", type=str, default="ui/alphagenome_dashboard.html", help="Path to write output HTML dashboard artifact")

    args = parser.parse_args()

    if not os.path.exists(args.input):
        print(f"Error: Input JSON file '{args.input}' not found.", file=sys.stderr)
        sys.exit(1)

    with open(args.input, "r", encoding="utf-8") as f:
        data = json.load(f)

    html_content = build_dashboard(data, default_case=args.case, template_path=args.template)

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    with open(args.output, "w", encoding="utf-8") as f:
        f.write(html_content)

    print(f"AlphaGenome interactive dashboard generated successfully: {args.output}")
    print(f"File size: {len(html_content):,} bytes")
    if args.case:
        print(f"Active default case: {args.case}")


if __name__ == "__main__":
    main()
