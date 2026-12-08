#!/usr/bin/env python3
"""
AlphaGenome Interactive Dashboard Generator

Compiles variant analysis JSON and synthetic benchmark datasets into a
self-contained, rich interactive HTML5 and WebGL visual dashboard.
"""

import argparse
import json
import os
from pathlib import Path
import sys
from typing import Any, Dict, Optional

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_INPUT_PATH = REPO_ROOT / "tests" / "synthetic_benchmarks.json"
DEFAULT_OUTPUT_PATH = REPO_ROOT / "ui" / "alphagenome_dashboard.html"
DEFAULT_TEMPLATE_PATH = REPO_ROOT / "ui" / "dashboard_template.html"

_PAYLOAD_PLACEHOLDER = "__BENCHMARK_JSON_PAYLOAD__"
_ACTIVE_KEY_PLACEHOLDER = 'let currentCaseKey = Object.keys(benchmarkData)[0] || "syn_COL6A2_skip";'


def _configure_stdio() -> None:
    """Ensure stdout/stderr never fail on non-ASCII characters under legacy locales."""
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(encoding="utf-8", errors="replace")


def _escape_for_script(text: str) -> str:
    """Escape characters that can break out of an HTML <script> tag or JS string."""
    return (
        text.replace("<", "\\u003c")
        .replace(">", "\\u003e")
        .replace("&", "\\u0026")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


def load_template(template_path: Optional[str] = None) -> str:
    """Load HTML dashboard template."""
    if template_path is not None:
        if not template_path.strip() or not os.path.isfile(template_path):
            raise FileNotFoundError(f"Custom template path not found: {template_path!r}")
        with open(template_path, "r", encoding="utf-8") as f:
            return f.read()

    if DEFAULT_TEMPLATE_PATH.is_file():
        with open(DEFAULT_TEMPLATE_PATH, "r", encoding="utf-8") as f:
            return f.read()

    raise FileNotFoundError(f"Could not locate default template at {DEFAULT_TEMPLATE_PATH}.")


def build_dashboard(
    data_payload: Dict[str, Any],
    default_case: Optional[str] = None,
    template_path: Optional[str] = None
) -> str:
    """
    Inject JSON data into the HTML template to produce a self-contained dashboard.
    """
    if not isinstance(data_payload, dict) or not data_payload:
        raise ValueError("Input dashboard payload must be a non-empty JSON object.")

    if default_case is not None and not str(default_case).strip():
        raise ValueError("Requested --case cannot be empty.")

    template = load_template(template_path)
    if _PAYLOAD_PLACEHOLDER not in template:
        raise ValueError(f"Template is missing {_PAYLOAD_PLACEHOLDER} placeholder.")

    # Normalize data format: if single case passed, wrap in dict
    if "case_id" in data_payload:
        case_key = data_payload["case_id"]
        if not isinstance(case_key, str) or not case_key.strip():
            raise ValueError("Payload 'case_id' must be a non-empty string.")
        if default_case is not None and default_case != case_key:
            raise ValueError(
                f"Requested --case {default_case!r} does not match single-case payload {case_key!r}."
            )
        dict_payload = {case_key: data_payload}
        active_key = case_key
    else:
        dict_payload = data_payload
        if default_case is not None:
            if default_case not in dict_payload:
                raise ValueError(
                    f"Requested --case {default_case!r} not found in payload keys: {list(dict_payload.keys())}"
                )
            active_key = default_case
        else:
            active_key = next(iter(dict_payload.keys()))

    json_str = _escape_for_script(json.dumps(dict_payload, indent=2))
    output_html = template.replace(_PAYLOAD_PLACEHOLDER, json_str, 1)

    if active_key:
        safe_key = _escape_for_script(json.dumps(str(active_key)))
        output_html = output_html.replace(
            _ACTIVE_KEY_PLACEHOLDER,
            f"let currentCaseKey = {safe_key};",
            1,
        )

    return output_html


def main():
    _configure_stdio()
    parser = argparse.ArgumentParser(
        description="Generate rich interactive AlphaGenome HTML dashboard artifact."
    )
    parser.add_argument(
        "--input",
        type=str,
        default=str(DEFAULT_INPUT_PATH),
        help="Path to input benchmark/analysis JSON file",
    )
    parser.add_argument("--case", type=str, help="Default active benchmark case key")
    parser.add_argument("--template", type=str, help="Custom HTML template path")
    parser.add_argument(
        "--output",
        type=str,
        default=str(DEFAULT_OUTPUT_PATH),
        help="Path to write output HTML dashboard artifact",
    )

    args = parser.parse_args()

    if not args.input.strip():
        parser.error("--input cannot be empty.")
    if not args.output.strip():
        parser.error("--output cannot be empty.")
    if args.case is not None and not args.case.strip():
        parser.error("--case cannot be empty.")
    if args.template is not None and not args.template.strip():
        parser.error("--template cannot be empty.")

    if not os.path.isfile(args.input):
        print(f"Error: Input JSON file '{args.input}' not found.", file=sys.stderr)
        sys.exit(1)

    try:
        with open(args.input, "r", encoding="utf-8") as f:
            data = json.load(f)
        html_content = build_dashboard(data, default_case=args.case, template_path=args.template)
    except (FileNotFoundError, ValueError, json.JSONDecodeError) as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    with open(args.output, "w", encoding="utf-8") as f:
        f.write(html_content)

    print(f"AlphaGenome interactive dashboard generated successfully: {args.output}")
    print(f"File size: {len(html_content):,} bytes")
    if args.case:
        print(f"Active default case: {args.case}")


if __name__ == "__main__":
    main()
