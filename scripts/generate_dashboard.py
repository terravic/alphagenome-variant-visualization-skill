#!/usr/bin/env python3
"""
AlphaGenome Interactive Dashboard Generator

Compiles variant analysis JSON and synthetic benchmark datasets into a
self-contained, rich interactive HTML5 and WebGL visual dashboard.
"""

import argparse
import json
from pathlib import Path
import sys
from typing import Any

try:
    from ._cli_common import (
        DEFAULT_BENCHMARKS_PATH as DEFAULT_INPUT_PATH,
        REPO_ROOT,
        configure_stdio,
        non_empty_str,
        write_text_atomic,
    )
except ImportError:
    from _cli_common import (
        DEFAULT_BENCHMARKS_PATH as DEFAULT_INPUT_PATH,
        REPO_ROOT,
        configure_stdio,
        non_empty_str,
        write_text_atomic,
    )

DEFAULT_OUTPUT_PATH = REPO_ROOT / "ui" / "alphagenome_dashboard.html"
DEFAULT_TEMPLATE_PATH = REPO_ROOT / "ui" / "dashboard_template.html"

_PAYLOAD_PLACEHOLDER = "__BENCHMARK_JSON_PAYLOAD__"
_ACTIVE_KEY_PLACEHOLDER = 'let currentCaseKey = Object.keys(benchmarkData)[0] || "syn_COL6A2_skip";'
_FORBIDDEN_CASE_KEYS = frozenset({"__proto__", "constructor", "prototype"})


def _escape_for_script(text: str) -> str:
    """Escape characters that can break out of an HTML <script> tag or JS string."""
    return (
        text.replace("<", "\\u003c")
        .replace(">", "\\u003e")
        .replace("&", "\\u0026")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


def load_template(template_path: str | Path | None = None) -> str:
    """Load HTML dashboard template."""
    if template_path is not None:
        raw_path = str(template_path)
        if not raw_path.strip():
            raise FileNotFoundError(f"Custom template path not found: {template_path!r}")
        try:
            return Path(template_path).read_text(encoding="utf-8-sig")
        except (FileNotFoundError, IsADirectoryError, PermissionError) as exc:
            raise FileNotFoundError(f"Custom template path not found: {template_path!r}") from exc

    try:
        return DEFAULT_TEMPLATE_PATH.read_text(encoding="utf-8-sig")
    except (FileNotFoundError, IsADirectoryError, PermissionError) as exc:
        raise FileNotFoundError(f"Could not locate default template at {DEFAULT_TEMPLATE_PATH}.") from exc


def _validate_case_key(case_key: Any, label: str) -> str:
    if not isinstance(case_key, str) or not case_key.strip():
        raise ValueError(f"{label} must be a non-empty string.")
    if case_key in _FORBIDDEN_CASE_KEYS:
        raise ValueError(f"{label} cannot be reserved property name {case_key!r}.")
    return case_key


def _normalize_payload(
    data_payload: dict[str, Any], default_case: str | None
) -> tuple[dict[str, Any], str]:
    """Wrap single-case payloads into a case map and validate the active case key."""
    if "case_id" in data_payload:
        case_key = _validate_case_key(data_payload["case_id"], "Payload 'case_id'")
        if default_case is not None and default_case != case_key:
            raise ValueError(
                f"Requested --case {default_case!r} does not match single-case payload {case_key!r}."
            )
        return {case_key: data_payload}, case_key

    for key, value in data_payload.items():
        _validate_case_key(key, "Payload case keys")
        if not isinstance(value, dict):
            raise ValueError(
                f"Multi-case payload entry {key!r} must be a JSON object."
            )

    if default_case is not None:
        if default_case not in data_payload:
            raise ValueError(
                f"Requested --case {default_case!r} not found in payload keys: {list(data_payload.keys())}"
            )
        return data_payload, default_case

    active_key = next(iter(data_payload.keys()))
    return data_payload, active_key


def build_dashboard(
    data_payload: dict[str, Any],
    default_case: str | None = None,
    template_path: str | Path | None = None
) -> str:
    """
    Inject JSON data into the HTML template to produce a self-contained dashboard.
    """
    if not isinstance(data_payload, dict) or not data_payload:
        raise ValueError("Input dashboard payload must be a non-empty JSON object.")

    if default_case is not None and (not isinstance(default_case, str) or not default_case.strip()):
        raise ValueError("Requested --case cannot be empty.")

    template = load_template(template_path)
    if _PAYLOAD_PLACEHOLDER not in template:
        raise ValueError(f"Template is missing {_PAYLOAD_PLACEHOLDER} placeholder.")
    if default_case is not None and _ACTIVE_KEY_PLACEHOLDER not in template:
        raise ValueError(
            "Template is missing active-case placeholder required to apply explicit --case."
        )

    dict_payload, active_key = _normalize_payload(data_payload, default_case)

    json_str = _escape_for_script(json.dumps(dict_payload, indent=2, allow_nan=False))
    output_html = template.replace(_PAYLOAD_PLACEHOLDER, json_str, 1)

    safe_key = _escape_for_script(json.dumps(active_key))
    output_html = output_html.replace(
        _ACTIVE_KEY_PLACEHOLDER,
        f"let currentCaseKey = {safe_key};",
        1,
    )
    return output_html


def main():
    configure_stdio()
    parser = argparse.ArgumentParser(
        description="Generate rich interactive AlphaGenome HTML dashboard artifact."
    )
    parser.add_argument(
        "--input",
        type=non_empty_str,
        default=str(DEFAULT_INPUT_PATH),
        help="Path to input benchmark/analysis JSON file",
    )
    parser.add_argument("--case", type=non_empty_str, help="Default active benchmark case key")
    parser.add_argument("--template", type=non_empty_str, help="Custom HTML template path")
    parser.add_argument(
        "--output",
        type=non_empty_str,
        default=str(DEFAULT_OUTPUT_PATH),
        help="Path to write output HTML dashboard artifact",
    )

    args = parser.parse_args()

    try:
        payload = json.loads(Path(args.input).read_text(encoding="utf-8-sig"))
        html_content = build_dashboard(payload, default_case=args.case, template_path=args.template)
        write_text_atomic(args.output, html_content)
    except (OSError, ValueError, json.JSONDecodeError) as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)

    print(f"AlphaGenome interactive dashboard generated successfully: {args.output}")
    print(f"File size: {len(html_content.encode('utf-8')):,} bytes")
    if args.case:
        print(f"Active default case: {args.case}")


if __name__ == "__main__":
    main()
