"""Shared CLI helpers for AlphaGenome visualization and analysis scripts."""

import argparse
import json
import os
from pathlib import Path
import sys
import tempfile
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_BENCHMARKS_PATH = REPO_ROOT / "tests" / "synthetic_benchmarks.json"


def configure_stdio() -> None:
    """Ensure stdout/stderr never fail on non-ASCII characters under legacy locales."""
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(encoding="utf-8", errors="replace")


def non_empty_str(value: str) -> str:
    """Argparse type validator that rejects empty or whitespace-only strings."""
    if not value.strip():
        raise argparse.ArgumentTypeError("cannot be empty.")
    return value


def load_json_or_exit(path: str | Path, label: str = "input JSON") -> Any:
    """Load a UTF-8 (with optional BOM) JSON file or exit with an error message on failure."""
    try:
        with open(path, "r", encoding="utf-8-sig") as f:
            return json.load(f)
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as e:
        print(f"Error reading {label} '{path}': {e}", file=sys.stderr)
        sys.exit(1)


def load_benchmark_case_or_exit(
    case_name: str, benchmarks_path: Path = DEFAULT_BENCHMARKS_PATH
) -> dict[str, Any]:
    """Load a named benchmark case from the synthetic benchmarks file or exit."""
    benchmarks = load_json_or_exit(benchmarks_path, label="synthetic benchmarks")
    if (
        not isinstance(benchmarks, dict)
        or case_name not in benchmarks
        or not isinstance(benchmarks[case_name], dict)
    ):
        print(
            f"Error: Benchmark '{case_name}' not found in {benchmarks_path}.",
            file=sys.stderr,
        )
        sys.exit(1)
    return benchmarks[case_name]


def write_text_atomic(output_path: str | Path, content: str) -> None:
    """Write UTF-8 text atomically via a same-directory temp file (Windows- and Linux-safe)."""
    target = Path(output_path)
    parent = target.parent.resolve()
    parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(dir=parent, prefix=f".{target.name}.", suffix=".tmp")
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as f:
            f.write(content)
        os.replace(tmp_name, target)
    except BaseException:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise


def write_json_output(
    data: Any,
    output_path: str | None,
    *,
    indent: int | None = None,
    saved_label: str = "Results written to",
) -> None:
    """Serialize data as JSON to a file or stdout."""
    json_str = json.dumps(data, indent=indent, allow_nan=False)
    if output_path is not None:
        try:
            write_text_atomic(output_path, json_str + "\n")
        except OSError as e:
            print(f"Error writing output file '{output_path}': {e}", file=sys.stderr)
            sys.exit(1)
        print(f"{saved_label} {output_path}")
    else:
        print(json_str)
