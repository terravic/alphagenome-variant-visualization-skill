#!/usr/bin/env python3
"""
Automated Test Suite for AlphaGenome Variant Visualization Skill

Run locally after installation to verify all skill components:
    python3 tests/test_scripts.py
or:
    PYTHONDONTWRITEBYTECODE=1 pytest
"""

import io
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest
from unittest import mock
import warnings

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts._cli_common import sanitize_terminal_text, write_json_output
from scripts.analyze_ism import evaluate_ism, render_ascii_summary, scan_motifs_in_sequence
from scripts.generate_dashboard import build_dashboard, load_template
from scripts.generate_workflow_diagram import _load_font, _load_font_family
from scripts.interpret_splicing import analyze_splicing_event, render_ascii_summary as render_splicing_ascii
from scripts.lookup_gene_info import (
    lookup_by_coordinate,
    lookup_by_symbol,
    parse_coordinate_string,
)
from scripts.resolve_ontology_terms import resolve_term, search_all_terms
import scripts.visualize_genome_tracks as visualize_genome_tracks
from scripts.visualize_genome_tracks import generate_static_plot
import scripts.visualize_variant_effects as visualize_variant_effects
from scripts.visualize_variant_effects import generate_tissue_radar_plot


def _run_cli(script_name: str, args: list[str], cwd: str | None = None, env: dict[str, str] | None = None):
    """Run a CLI script in an isolated subprocess without writing .pyc files."""
    script_path = str(REPO_ROOT / "scripts" / script_name)
    proc_env = os.environ.copy()
    proc_env["PYTHONDONTWRITEBYTECODE"] = "1"
    if env:
        proc_env.update(env)
    return subprocess.run(
        [sys.executable, "-B", script_path, *args],
        cwd=cwd or str(REPO_ROOT),
        env=proc_env,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        check=False,
    )


class TestAlphaGenomeSkill(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        with open(REPO_ROOT / "tests" / "synthetic_benchmarks.json", "r", encoding="utf-8") as f:
            cls.benchmarks = json.load(f)

        with open(REPO_ROOT / "examples" / "sample_variant_upload.json", "r", encoding="utf-8") as f:
            cls.sample_upload = json.load(f)

    def test_lookup_gene_info_symbol(self):
        """Test gene symbol resolution and coordinate metadata."""
        col6a2 = lookup_by_symbol("COL6A2")
        self.assertIsNotNone(col6a2)
        self.assertEqual(col6a2["chromosome"], "chr21")
        self.assertEqual(col6a2["strand"], "+")
        self.assertGreater(len(col6a2["exons"]), 0)

        tp53 = lookup_by_symbol("tp53")
        self.assertIsNotNone(tp53)
        self.assertEqual(tp53["chromosome"], "chr17")
        self.assertEqual(tp53["strand"], "-")

        hbb = lookup_by_symbol("HBB")
        self.assertIsNotNone(hbb)
        self.assertEqual(hbb["chromosome"], "chr11")
        self.assertIsNone(lookup_by_symbol("   "))

    def test_lookup_gene_info_coordinates(self):
        """Test genomic coordinate parsing, case normalization, and range lookup."""
        coord = parse_coordinate_string("chr21:46126238")
        self.assertEqual(coord, ("chr21", 46126238, 46126238))

        # Uppercase prefix, missing prefix, whitespace, and interval ranges
        self.assertEqual(parse_coordinate_string("CHR21:46126238"), ("chr21", 46126238, 46126238))
        self.assertEqual(parse_coordinate_string("  17:7675148  "), ("chr17", 7675148, 7675148))
        self.assertEqual(parse_coordinate_string("chr21:46126000-46127000"), ("chr21", 46126000, 46127000))

        # Invalid coordinates: inverted range, zero start, invalid chromosome
        self.assertIsNone(parse_coordinate_string("chr21:46126238-46126000"))
        self.assertIsNone(parse_coordinate_string("chr21:0"))
        self.assertIsNone(parse_coordinate_string("chr99:100"))

        # Case-insensitive chromosome lookup and interval overlap
        hits = lookup_by_coordinate("CHR21", 46126238)
        self.assertTrue(any(g["gene_symbol"] == "COL6A2" for g in hits))

        range_hits = lookup_by_coordinate("chr21", 46000000, 46100000)
        self.assertTrue(any(g["gene_symbol"] == "COL6A2" for g in range_hits))

    def test_resolve_ontology_terms(self):
        """Test ontology resolution including empty/short/false-positive guards."""
        res_muscle = resolve_term("skeletal muscle")
        self.assertIsNotNone(res_muscle)
        self.assertEqual(res_muscle["curie"], "UBERON:0001134")
        self.assertEqual(res_muscle["lineage"], "Musculoskeletal")

        res_liver = resolve_term("liver")
        self.assertIsNotNone(res_liver)
        self.assertEqual(res_liver["curie"], "UBERON:0002107")
        self.assertEqual(res_liver["lineage"], "Hepatic")

        res_erythroblast = resolve_term("erythroblast")
        self.assertIsNotNone(res_erythroblast)
        self.assertEqual(res_erythroblast["curie"], "CL:0000765")
        self.assertEqual(res_erythroblast["lineage"], "Hematopoietic")

        res_curie = resolve_term("UBERON:0002084")
        self.assertIsNotNone(res_curie)
        self.assertEqual(res_curie["preferred_name"], "Heart Left Ventricle")

        # Regression: empty, whitespace, single-char, and non-matching compound queries must not match
        for invalid in ("", "   ", "a", "my", "no_muscle_tissue"):
            self.assertIsNone(resolve_term(invalid), f"Expected None for query {invalid!r}")
        self.assertEqual(search_all_terms("   "), [])

    def test_interpret_splicing(self):
        """Test quantitative splicing analysis on synthetic cases."""
        col6a2_splicing = self.benchmarks["syn_COL6A2_skip"]["splicing"]
        report = analyze_splicing_event(col6a2_splicing)

        self.assertEqual(report["gene"], "COL6A2")
        self.assertEqual(report["classification"], "High-Impact Aberrant Splicing")
        self.assertTrue(report["nmd_predicted"])
        self.assertLess(report["delta_psi"], -0.5)

        actb_splicing = self.benchmarks["syn_ACTB_control"]["splicing"]
        actb_report = analyze_splicing_event(actb_splicing)
        self.assertEqual(actb_report["classification"], "Intact / Neutral Splicing")
        self.assertFalse(actb_report["nmd_predicted"])
        self.assertEqual(actb_report["delta_psi"], 0.0)

    def test_analyze_ism(self):
        """Test ISM motif detection, bounds checks, case normalization, and strand scanning."""
        seq_col6a2 = "CAGCCCTGTCCTCTTAGGGTAAGTGCCCTGGAGCCCAGTG"
        ism_report = evaluate_ism(seq_col6a2, 18, "g", "c")

        self.assertEqual(ism_report["ref_base"], "G")
        self.assertEqual(ism_report["alt_base"], "C")
        self.assertEqual(ism_report["substitution_scores"]["G"], 0.0)
        self.assertGreater(len(ism_report["matrix_4x4"]), 0)
        self.assertIn("C", ism_report["substitution_scores"])
        self.assertGreater(len(ism_report["motifs_disrupted"]), 0)

        # Bounds & allele validation must fail closed
        with self.assertRaises(ValueError):
            evaluate_ism(seq_col6a2, -1, "G", "C")
        with self.assertRaises(ValueError):
            evaluate_ism(seq_col6a2, len(seq_col6a2), "G", "C")
        with self.assertRaises(ValueError):
            evaluate_ism(seq_col6a2, 18, "X", "C")

        # Gain-of-function variant produces positive substitution_scores for alt_base
        hba2_ism = self.benchmarks["syn_HBA2_enhancer"]["ism"]
        gof_report = evaluate_ism(
            hba2_ism["ref_sequence"],
            hba2_ism["position_in_window"],
            hba2_ism["ref_base"],
            hba2_ism["alt_base"],
        )
        self.assertGreater(len(gof_report["motifs_created"]), 0)
        self.assertGreater(gof_report["substitution_scores"][hba2_ism["alt_base"]], 0.0)

        # Bidirectional motif scanning detects forward (+) and reverse-complement (-) hits
        tf_hits_fwd = {h["motif_id"]: h for h in scan_motifs_in_sequence("CCCTCGGGGCCT")}
        self.assertEqual(tf_hits_fwd["CTCF"]["strand"], "+")
        tf_hits_rev = {h["motif_id"]: h for h in scan_motifs_in_sequence("AAAGAGGGAAAA")}
        self.assertEqual(tf_hits_rev["CTCF"]["strand"], "-")
        self.assertGreater(tf_hits_rev["CTCF"]["max_score"], 15.0)

    def test_fixture_ism_sequence_alignment(self):
        """Ensure every benchmark and sample upload fixture aligns ref_sequence[pos] with ref_base."""
        all_cases = dict(self.benchmarks)
        all_cases[self.sample_upload["case_id"]] = self.sample_upload
        for case_id, payload in all_cases.items():
            ism = payload["ism"]
            seq = ism["ref_sequence"]
            pos = ism["position_in_window"]
            self.assertEqual(len(seq), 40, f"{case_id} ref_sequence length != 40")
            self.assertEqual(
                seq[pos],
                ism["ref_base"],
                f"{case_id} mismatch: ref_sequence[{pos}]={seq[pos]!r} != ref_base={ism['ref_base']!r}",
            )

    def test_visualize_tracks_and_radar(self):
        """Test static plot figure generation in isolated temp directory and empty-input errors."""
        with tempfile.TemporaryDirectory() as tmpdir:
            track_img = os.path.join(tmpdir, "test_track_plot.png")
            tracks_data = self.benchmarks["syn_TP53_promoter"]["tracks"]
            generate_static_plot(tracks_data, track_img, "TP53 Test Tracks")
            self.assertTrue(os.path.exists(track_img))
            self.assertGreater(os.path.getsize(track_img), 0)

            radar_img = os.path.join(tmpdir, "test_radar_plot.png")
            tissue_data = self.benchmarks["syn_TP53_promoter"]["tissue_sensitivity"]
            generate_tissue_radar_plot(tissue_data, radar_img, "TP53 Lineage Radar")
            self.assertTrue(os.path.exists(radar_img))
            self.assertGreater(os.path.getsize(radar_img), 0)

            with self.assertRaises(ValueError):
                generate_static_plot({"coordinates": []}, os.path.join(tmpdir, "empty.png"))
            with self.assertRaises(ValueError):
                generate_tissue_radar_plot([], os.path.join(tmpdir, "empty_radar.png"))

    def test_dashboard_generation_multicase(self):
        """Test full HTML interactive dashboard compilation from multi-case benchmarks."""
        html_out = build_dashboard(self.benchmarks, default_case="syn_COL6A2_skip")
        self.assertIn("AlphaGenome Variant Visualization", html_out)
        self.assertIn("syn_COL6A2_skip", html_out)
        self.assertIn("syn_TP53_promoter", html_out)
        self.assertIn("syn_HBA2_enhancer", html_out)
        self.assertIn("syn_ACTB_control", html_out)
        self.assertIn('<canvas id="canvas3D"', html_out)
        self.assertIn('<canvas id="tracksCanvas"', html_out)

    def test_dashboard_generation_custom_upload(self):
        """Test HTML dashboard compilation from external standalone custom upload payload."""
        html_out = build_dashboard(self.sample_upload, default_case="upload_HBB_cryptic_pseudoexon")
        self.assertIn("AlphaGenome Variant Visualization", html_out)
        self.assertIn("upload_HBB_cryptic_pseudoexon", html_out)
        self.assertIn("HBB", html_out)
        match = re.search(
            r'<script id="benchmarkDataStore" type="application/json">\s*(.*?)\s*</script>',
            html_out,
            re.DOTALL,
        )
        self.assertIsNotNone(match)
        embedded = json.loads(match.group(1))
        self.assertEqual(embedded["upload_HBB_cryptic_pseudoexon"]["variant_id"], "chr11:5226780:A>G")
        self.assertIn('<canvas id="canvas3D"', html_out)

    def test_dashboard_security_and_fail_closed(self):
        """Test script-tag breakout escaping, JS injection prevention, and fail-closed validation."""
        evil_payload = {
            "case_id": 'evil"; alert(1); //',
            "gene_symbol": "</script><script>alert(2)</script>",
            "line_sep": "a\u2028b\u2029c",
        }
        html_out = build_dashboard(evil_payload)
        self.assertNotIn("</script><script>alert(2)</script>", html_out)
        self.assertIn("\\u003c/script\\u003e\\u003cscript\\u003ealert(2)\\u003c/script\\u003e", html_out)
        self.assertIn('let currentCaseKey = "evil\\"; alert(1); //";', html_out)
        self.assertNotIn('let currentCaseKey = "evil"; alert(1); //";', html_out)
        self.assertNotIn("\u2028", html_out)
        self.assertNotIn("\u2029", html_out)

        # Fail closed on missing/empty template, invalid case, empty/non-dict payload
        with self.assertRaises(FileNotFoundError):
            load_template("/nonexistent/path/template.html")
        with self.assertRaises(FileNotFoundError):
            load_template("")
        with self.assertRaises(ValueError):
            build_dashboard(self.benchmarks, default_case="NONEXISTENT_CASE")
        with self.assertRaises(ValueError):
            build_dashboard(self.sample_upload, default_case="WRONG_CASE")
        with self.assertRaises(ValueError):
            build_dashboard({})
        with self.assertRaises(ValueError):
            build_dashboard([])  # type: ignore[arg-type]

    def test_ui_template_xss_and_correctness_guards(self):
        """Verify dashboard_template.html contains DOM XSS escaping and UI bug fixes."""
        tpl = (REPO_ROOT / "ui" / "dashboard_template.html").read_text(encoding="utf-8")
        self.assertIn("function escapeHtml(value)", tpl)
        for badge_cls in (".badge-purple", ".badge-coral", ".badge-gold", ".badge-benign"):
            self.assertIn(badge_cls, tpl)
        self.assertIn("data[i].ref_level ?? 50", tpl)
        self.assertIn("data[i].alt_level ?? 50", tpl)
        self.assertNotIn("data[i].ref_level || 50", tpl)
        self.assertNotIn('ctx.fillStyle = "var(--accent-blue)"', tpl)
        self.assertNotIn("Genomic Position: chr${activeCase.chromosome", tpl)
        self.assertIn("Array.isArray(uploaded)", tpl)
        self.assertIn('e.target.value = "";', tpl)
        self.assertIn("Math.abs(quantileVal)", tpl)
        self.assertIn('Object.prototype.hasOwnProperty.call(uploaded, "case_id")', tpl)
        self.assertIn("FORBIDDEN_CASE_KEYS", tpl)
        self.assertIn("reader.onerror", tpl)
        self.assertIn('role="dialog" aria-modal="true"', tpl)
        self.assertIn('e.key === "Escape"', tpl)
        self.assertIn("absDPsi >= 0.5", tpl)
        # REF/ALT toggle must re-render Sashimi and SeqLogo alongside 3D view
        toggle_match = re.search(
            r'toggleRefAltBtn\.addEventListener\("click",\s*\(\)\s*=>\s*\{(.*?)\}\);',
            tpl,
            re.DOTALL,
        )
        self.assertIsNotNone(toggle_match)
        self.assertIn("renderSashimiCanvas()", toggle_match.group(1))
        self.assertIn("renderSeqLogo()", toggle_match.group(1))

    def test_ui_template_theme_selector(self):
        """Verify icon-only light/dark/system theme selector exists in template and compiled dashboards."""
        from html.parser import HTMLParser

        class ThemeSelectorParser(HTMLParser):
            def __init__(self):
                super().__init__()
                self.in_selector = False
                self.selector_depth = 0
                self.current_btn = None
                self.buttons = []

            def handle_starttag(self, tag, attrs):
                attr_map = dict(attrs)
                if tag == "div" and attr_map.get("id") == "themeSelector":
                    self.in_selector = True
                    self.selector_depth = 1
                elif self.in_selector:
                    if tag == "div":
                        self.selector_depth += 1
                    elif tag == "button":
                        self.current_btn = {
                            "theme": attr_map.get("data-theme"),
                            "aria_label": attr_map.get("aria-label"),
                            "has_svg": False,
                            "text": "",
                        }
                    elif tag == "svg" and self.current_btn is not None:
                        self.current_btn["has_svg"] = True

            def handle_data(self, data):
                if self.current_btn is not None:
                    self.current_btn["text"] += data

            def handle_endtag(self, tag):
                if not self.in_selector:
                    return
                if tag == "button" and self.current_btn is not None:
                    self.buttons.append(self.current_btn)
                    self.current_btn = None
                elif tag == "div":
                    self.selector_depth -= 1
                    if self.selector_depth == 0:
                        self.in_selector = False

        for rel_path in (
            "ui/dashboard_template.html",
            "ui/alphagenome_dashboard.html",
            "examples/sample_hbb_dashboard.html",
        ):
            html = (REPO_ROOT / rel_path).read_text(encoding="utf-8")
            parser = ThemeSelectorParser()
            parser.feed(html)
            self.assertEqual(
                [b["theme"] for b in parser.buttons],
                ["light", "dark", "system"],
                f"Expected light/dark/system buttons in {rel_path}",
            )
            for btn in parser.buttons:
                self.assertTrue(btn["has_svg"], f"Missing SVG icon for {btn['theme']} in {rel_path}")
                self.assertEqual(
                    btn["text"].strip(),
                    "",
                    f"Theme button {btn['theme']} in {rel_path} should be icon-only with no text",
                )
                self.assertTrue(btn["aria_label"], f"Missing aria-label for {btn['theme']} in {rel_path}")
            self.assertIn("(prefers-color-scheme: dark)", html)
            self.assertNotIn('id="themeToggleBtn"', html)

    def test_sample_variant_upload_payload_completeness(self):
        """Verify that the fifth sample upload JSON contains all required data for all 6 UI panels."""
        upload_data = self.sample_upload

        self.assertEqual(upload_data["case_id"], "upload_HBB_cryptic_pseudoexon")
        self.assertEqual(upload_data["variant_id"], "chr11:5226780:A>G")
        self.assertEqual(upload_data["gene_symbol"], "HBB")
        self.assertIn("severity_score", upload_data)
        self.assertGreaterEqual(upload_data["severity_score"], 0)
        self.assertLessEqual(upload_data["severity_score"], 100)
        self.assertGreater(len(upload_data["quick_findings"]), 0)

        tracks = upload_data["tracks"]
        for key in ("coordinates", "rna_seq", "dnase", "h3k27ac", "h3k4me3"):
            self.assertIn(key, tracks)
        self.assertEqual(len(tracks["coordinates"]), len(tracks["rna_seq"]["ref"]))
        self.assertEqual(len(tracks["coordinates"]), len(tracks["rna_seq"]["alt"]))

        splicing = upload_data["splicing"]
        self.assertIn("delta_psi", splicing)
        self.assertIn("canonical_junctions", splicing)
        self.assertIn("aberrant_junctions", splicing)
        self.assertGreater(len(splicing["aberrant_junctions"]), 0)

        ism = upload_data["ism"]
        self.assertIn("ref_sequence", ism)
        self.assertEqual(len(ism["ref_sequence"]), 40)
        self.assertIn("matrix_4x4", ism)
        self.assertIn("motifs_created", ism)

        self.assertGreaterEqual(len(upload_data["tissue_sensitivity"]), 6)
        self.assertGreaterEqual(len(upload_data["discovery_hits"]), 5)
        self.assertGreaterEqual(len(upload_data["causal_flow"]), 4)

    def test_cli_cwd_independence(self):
        """All 5 benchmark-consuming CLIs must succeed when invoked outside the repo root."""
        with tempfile.TemporaryDirectory() as tmpdir:
            res_splice = _run_cli("interpret_splicing.py", ["--benchmark", "syn_COL6A2_skip"], cwd=tmpdir)
            self.assertEqual(res_splice.returncode, 0, res_splice.stderr)

            res_ism = _run_cli("analyze_ism.py", ["--benchmark", "syn_COL6A2_skip"], cwd=tmpdir)
            self.assertEqual(res_ism.returncode, 0, res_ism.stderr)

            res_tracks = _run_cli("visualize_genome_tracks.py", ["--benchmark", "syn_COL6A2_skip"], cwd=tmpdir)
            self.assertEqual(res_tracks.returncode, 0, res_tracks.stderr)

            res_effects = _run_cli("visualize_variant_effects.py", ["--benchmark", "syn_COL6A2_skip"], cwd=tmpdir)
            self.assertEqual(res_effects.returncode, 0, res_effects.stderr)

            out_html = os.path.join(tmpdir, "out.html")
            res_dash = _run_cli("generate_dashboard.py", ["--case", "syn_COL6A2_skip", "--output", out_html], cwd=tmpdir)
            self.assertEqual(res_dash.returncode, 0, res_dash.stderr)
            self.assertTrue(os.path.isfile(out_html))

    def test_cli_fail_closed_flags_and_shapes(self):
        """Empty flags, conflicting flags, unknown benchmarks, and malformed JSON fail closed."""
        with tempfile.TemporaryDirectory() as tmpdir:
            list_json = os.path.join(tmpdir, "list.json")
            with open(list_json, "w", encoding="utf-8") as f:
                json.dump([], f)

            empty_tracks_json = os.path.join(tmpdir, "empty_tracks.json")
            with open(empty_tracks_json, "w", encoding="utf-8") as f:
                json.dump({"coordinates": []}, f)

            null_delta_json = os.path.join(tmpdir, "null_delta.json")
            with open(null_delta_json, "w", encoding="utf-8") as f:
                json.dump(
                    {"tissue_sensitivity": [{"lineage": "Hepatic", "ref_level": 0, "alt_level": 10, "sensitivity_delta": None}]},
                    f,
                )

            failing_invocations = [
                ("lookup_gene_info.py", ["--gene", ""]),
                ("lookup_gene_info.py", ["--gene", "COL6A2", "--output", ""]),
                ("lookup_gene_info.py", ["--gene", "COL6A2", "--coord", "chr21:46126238"]),
                ("lookup_gene_info.py", ["--coord", "chr99:999999"]),
                ("resolve_ontology_terms.py", ["--term", ""]),
                ("resolve_ontology_terms.py", ["--term", "liver", "--curie", "UBERON:0002107"]),
                ("interpret_splicing.py", ["--input", ""]),
                ("interpret_splicing.py", ["--input", list_json]),
                ("interpret_splicing.py", ["--benchmark", "syn_COL6A2_skip", "--input", list_json]),
                ("analyze_ism.py", ["--seq", ""]),
                ("analyze_ism.py", ["--seq", "ACGT", "--pos", "-1"]),
                ("visualize_genome_tracks.py", ["--input", list_json]),
                ("visualize_genome_tracks.py", ["--input", empty_tracks_json]),
                ("visualize_variant_effects.py", ["--benchmark", "NONEXISTENT_CASE"]),
                ("visualize_variant_effects.py", ["--input", list_json, "--output-radar", os.path.join(tmpdir, "r.png")]),
                ("generate_dashboard.py", ["--template", "/nonexistent/tpl.html", "--output", os.path.join(tmpdir, "d.html")]),
                ("generate_dashboard.py", ["--case", "NONEXISTENT_CASE", "--output", os.path.join(tmpdir, "d.html")]),
                ("generate_dashboard.py", ["--input", list_json, "--output", os.path.join(tmpdir, "d.html")]),
            ]
            for script, cli_args in failing_invocations:
                res = _run_cli(script, cli_args, cwd=tmpdir)
                self.assertNotEqual(res.returncode, 0, f"{script} {cli_args} unexpectedly exited 0")

            # Missing/null sensitivity_delta prints N/A cleanly without TypeError
            res_null = _run_cli("visualize_variant_effects.py", ["--input", null_delta_json], cwd=tmpdir)
            self.assertEqual(res_null.returncode, 0, res_null.stderr)
            self.assertIn("Delta=N/A", res_null.stdout)

    def test_cli_utf8_and_cp1252_stdio(self):
        """CLIs handle UTF-8 JSON inputs and non-ASCII stdout cleanly under LC_ALL=C and cp1252."""
        with tempfile.TemporaryDirectory() as tmpdir:
            uni_json = os.path.join(tmpdir, "unicode_splicing.json")
            with open(uni_json, "w", encoding="utf-8") as f:
                json.dump(
                    {
                        "gene": "COL6A2 (ΔΨ)",
                        "psi_ref": 0.98,
                        "psi_alt": 0.02,
                        "canonical_junctions": [{"name": "Exon 2 → Exon 3", "k_ref": 100.0, "k_alt": 2.0}],
                        "aberrant_junctions": [
                            {"name": "Exon 2 → Exon 4", "k_ref": 1.0, "k_alt": 95.0, "type": "Exon Skipping"}
                        ],
                    },
                    f,
                    ensure_ascii=False,
                )

            res = _run_cli(
                "interpret_splicing.py",
                ["--input", uni_json, "--ascii"],
                cwd=tmpdir,
                env={"LC_ALL": "C", "PYTHONUTF8": "0", "PYTHONIOENCODING": "cp1252"},
            )
            self.assertEqual(res.returncode, 0, res.stderr)
            self.assertIn("COL6A2", res.stdout)

    def test_workflow_diagram_font_fallback(self):
        """Font loader probes once at requested size and falls back cleanly on OSError."""
        font = _load_font(["/nonexistent/font1.ttf", "/nonexistent/font2.ttf"], 14)
        self.assertIsNotNone(font)

        sentinel_font = object()
        calls: list[tuple[str, int]] = []

        def fake_truetype(path: str, size: int):
            calls.append((path, size))
            if path == "/first.ttf":
                raise OSError("unsupported strike size")
            return sentinel_font

        with mock.patch("scripts.generate_workflow_diagram.ImageFont.truetype", side_effect=fake_truetype):
            loaded = _load_font(["/first.ttf", "/second.ttf"], 24)
            self.assertIs(loaded, sentinel_font)
            self.assertEqual(calls, [("/first.ttf", 24), ("/second.ttf", 24)])

            calls.clear()
            loaded_family = _load_font_family("/first.ttf", 36, ["/first.ttf", "/second.ttf"])
            self.assertIs(loaded_family, sentinel_font)
            self.assertEqual(calls, [("/first.ttf", 36), ("/second.ttf", 36)])

        default_sentinel = object()
        with (
            mock.patch("scripts.generate_workflow_diagram.ImageFont.truetype", side_effect=OSError("missing")),
            mock.patch("scripts.generate_workflow_diagram.ImageFont.load_default", return_value=default_sentinel),
        ):
            self.assertIs(_load_font_family("/broken.ttf", 36), default_sentinel)

    def test_setuptools_metadata_build(self):
        """pyproject.toml builds wheel metadata cleanly without flat-layout or deprecation errors."""
        import setuptools.build_meta as build_meta

        with tempfile.TemporaryDirectory() as tmpdir:
            prev_cwd = os.getcwd()
            try:
                os.chdir(REPO_ROOT)
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    dist_info = build_meta.prepare_metadata_for_build_wheel(tmpdir)
                self.assertTrue(dist_info.endswith(".dist-info"))
                dep_warnings = [
                    str(w.message)
                    for w in caught
                    if "SetuptoolsDeprecationWarning" in w.category.__name__
                ]
                self.assertEqual(dep_warnings, [], f"Unexpected setuptools deprecation warnings: {dep_warnings}")
            finally:
                os.chdir(prev_cwd)

    def test_utf8_bom_invalid_utf8_and_atomic_outputs(self):
        """CLIs accept UTF-8 BOM JSON, fail closed on invalid UTF-8 or directory outputs, and report byte size."""
        with tempfile.TemporaryDirectory() as tmpdir:
            bom_splicing = os.path.join(tmpdir, "bom_splicing.json")
            with open(bom_splicing, "w", encoding="utf-8-sig") as f:
                json.dump({"gene": "COL6A2", "psi_ref": 0.9, "psi_alt": 0.1}, f)

            res_bom_splice = _run_cli("interpret_splicing.py", ["--input", bom_splicing], cwd=tmpdir)
            self.assertEqual(res_bom_splice.returncode, 0, res_bom_splice.stderr)

            bom_case = os.path.join(tmpdir, "bom_case.json")
            with open(bom_case, "w", encoding="utf-8-sig") as f:
                json.dump(self.sample_upload, f)

            nested_html = os.path.join(tmpdir, "nested", "dir", "dash.html")
            res_dash = _run_cli(
                "generate_dashboard.py",
                ["--input", bom_case, "--case", "upload_HBB_cryptic_pseudoexon", "--output", nested_html],
                cwd=tmpdir,
            )
            self.assertEqual(res_dash.returncode, 0, res_dash.stderr)
            self.assertTrue(os.path.isfile(nested_html))
            actual_bytes = os.path.getsize(nested_html)
            self.assertIn(f"File size: {actual_bytes:,} bytes", res_dash.stdout)

            # Invalid non-UTF-8 bytes fail closed without traceback
            bad_bytes = os.path.join(tmpdir, "bad.json")
            Path(bad_bytes).write_bytes(b"\xff\xfe\x00\x00invalid")
            for script in ("interpret_splicing.py", "generate_dashboard.py"):
                res_bad = _run_cli(script, ["--input", bad_bytes], cwd=tmpdir)
                self.assertNotEqual(res_bad.returncode, 0)
                self.assertNotIn("Traceback", res_bad.stderr)

            # Writing to a directory fails closed without traceback or leftover temp files
            out_dir = os.path.join(tmpdir, "existing_dir")
            os.makedirs(out_dir)
            res_dir_dash = _run_cli(
                "generate_dashboard.py",
                ["--input", bom_case, "--output", out_dir],
                cwd=tmpdir,
            )
            self.assertNotEqual(res_dir_dash.returncode, 0)
            self.assertNotIn("Traceback", res_dir_dash.stderr)
            res_dir_json = _run_cli(
                "lookup_gene_info.py",
                ["--gene", "COL6A2", "--output", out_dir],
                cwd=tmpdir,
            )
            self.assertNotEqual(res_dir_json.returncode, 0)
            self.assertNotIn("Traceback", res_dir_json.stderr)
            self.assertEqual(list(Path(tmpdir).glob("*.tmp")), [])

    def test_dashboard_multicase_and_template_parity(self):
        """Dashboard builder rejects malformed multi-case entries, NaN floats, reserved keys, and missing active-case placeholder."""
        with self.assertRaises(ValueError):
            build_dashboard({"bad_case": None})  # type: ignore[dict-item]
        with self.assertRaises(ValueError):
            build_dashboard({"__proto__": {"gene_symbol": "X"}})
        with self.assertRaises(ValueError):
            build_dashboard({"case_id": "__proto__"})
        with self.assertRaises(ValueError):
            build_dashboard({"case_id": "nan_case", "severity_score": float("nan")})

        with tempfile.TemporaryDirectory() as tmpdir:
            minimal_tpl = os.path.join(tmpdir, "minimal.html")
            Path(minimal_tpl).write_text("<script>__BENCHMARK_JSON_PAYLOAD__</script>", encoding="utf-8")
            with self.assertRaises(ValueError):
                build_dashboard(
                    self.benchmarks,
                    default_case="syn_COL6A2_skip",
                    template_path=minimal_tpl,
                )

    def test_ism_cli_override_and_window_length(self):
        """analyze_ism honors explicit overrides without --seq, rejects conflicting --benchmark overrides, and prints actual window size."""
        res_override = _run_cli("analyze_ism.py", ["--pos", "10", "--ref", "A", "--alt", "T"])
        self.assertEqual(res_override.returncode, 0, res_override.stderr)
        parsed = json.loads(res_override.stdout)
        self.assertEqual(parsed["position_in_window"], 10)
        self.assertEqual(parsed["ref_base"], "A")
        self.assertEqual(parsed["alt_base"], "T")

        res_bad_pos = _run_cli("analyze_ism.py", ["--pos", "-1"])
        self.assertNotEqual(res_bad_pos.returncode, 0)

        res_conflict = _run_cli("analyze_ism.py", ["--benchmark", "syn_COL6A2_skip", "--pos", "5"])
        self.assertNotEqual(res_conflict.returncode, 0)

        short_report = evaluate_ism("ACGTACGTACGTACGTACGT", 5, "C", "G")
        self.assertIn("(in 20bp sequence window)", render_ascii_summary(short_report))

    def test_splicing_tracks_effects_and_curie_edge_cases(self):
        """Null/malformed JSON shapes fail cleanly and --curie matches CURIEs strictly."""
        # Splicing null fields handled cleanly; invalid types fail closed
        null_splicing = {
            "gene": None,
            "psi_ref": None,
            "psi_alt": None,
            "delta_psi": None,
            "canonical_junctions": [{"name": "J1", "k_ref": None, "k_alt": 10.0}],
            "aberrant_junctions": [{"name": "A1", "k_ref": 0.0, "k_alt": None, "type": None}],
            "splice_site_shifts": [{"site": "S1", "delta": None, "type": None}],
        }
        report = analyze_splicing_event(null_splicing)
        self.assertEqual(report["gene"], "Unknown")

        for bad_splicing in (
            {"psi_ref": "bad", "psi_alt": 0.2},
            {"psi_ref": True, "psi_alt": 0.2},
            {"canonical_junctions": "not-a-list"},
            {"aberrant_junctions": [{"k_alt": True}]},
        ):
            with self.assertRaises(ValueError):
                analyze_splicing_event(bad_splicing)

        # Track and radar plotting null handling and validation parity
        with tempfile.TemporaryDirectory() as tmpdir:
            minimal_tracks = {"coordinates": [100, 200], "gene_model": None, "rna_seq": None}
            out_track = os.path.join(tmpdir, "sub", "null_tracks.png")
            generate_static_plot(minimal_tracks, out_track, "Null Sections Test")
            self.assertTrue(os.path.isfile(out_track))

            with self.assertRaises(ValueError):
                generate_static_plot({"coordinates": [100, "bad"]}, os.path.join(tmpdir, "bad.png"))
            with self.assertRaises(ValueError):
                generate_tissue_radar_plot(["not-a-dict"], os.path.join(tmpdir, "bad_r.png"))  # type: ignore[list-item]
            with self.assertRaises(ValueError):
                generate_tissue_radar_plot(
                    [{"lineage": "Hepatic", "ref_level": True, "alt_level": 10}],
                    os.path.join(tmpdir, "bad_bool.png"),
                )

            out_radar = os.path.join(tmpdir, "sub", "null_radar.png")
            generate_tissue_radar_plot(
                [{"lineage": None, "tissue": "Liver", "ref_level": None, "alt_level": 20.0}],
                out_radar,
            )
            self.assertTrue(os.path.isfile(out_radar))

            bool_delta_json = os.path.join(tmpdir, "bool_delta.json")
            with open(bool_delta_json, "w", encoding="utf-8") as f:
                json.dump({"tissue_sensitivity": [{"lineage": "Hepatic", "sensitivity_delta": True}]}, f)
            res_bool = _run_cli("visualize_variant_effects.py", ["--input", bool_delta_json], cwd=tmpdir)
            self.assertEqual(res_bool.returncode, 0, res_bool.stderr)
            self.assertIn("Delta=N/A", res_bool.stdout)

        # --curie strictly resolves CURIEs, not plain tissue names
        res_curie_ok = _run_cli("resolve_ontology_terms.py", ["--curie", "UBERON:0001134"])
        self.assertEqual(res_curie_ok.returncode, 0, res_curie_ok.stderr)
        self.assertTrue(json.loads(res_curie_ok.stdout)["found"])

        res_curie_term = _run_cli("resolve_ontology_terms.py", ["--curie", "liver"])
        self.assertEqual(res_curie_term.returncode, 0, res_curie_term.stderr)
        self.assertFalse(json.loads(res_curie_term.stdout)["found"])

    def test_huge_int_overflow_and_splicing_security_bounds(self):
        """Huge (>309-digit) JSON integers, PSI overflow/out-of-range, and terminal injection fail closed."""
        huge_int = 10**400

        with self.assertRaises(ValueError):
            analyze_splicing_event({"psi_ref": huge_int, "psi_alt": 0.2})
        with self.assertRaises(ValueError):
            analyze_splicing_event({"psi_ref": -1e308, "psi_alt": 1e308})
        with self.assertRaises(ValueError):
            analyze_splicing_event({"psi_ref": 1.5, "psi_alt": 0.2})
        with self.assertRaises(ValueError):
            analyze_splicing_event({"psi_ref": 0.8, "psi_alt": 0.2, "delta_psi": 2.0})
        # Malformed or out-of-range delta_psi fails closed even when psi_ref/psi_alt are omitted
        for bad_delta_payload in (
            {"psi_ref": None, "psi_alt": 0.2, "delta_psi": "bad"},
            {"delta_psi": True},
            {"delta_psi": huge_int},
            {"delta_psi": float("nan")},
            {"delta_psi": 2.0},
        ):
            with self.assertRaises(ValueError):
                analyze_splicing_event(bad_delta_payload)
        with self.assertRaises(ValueError):
            analyze_splicing_event({"canonical_junctions": [{"k_ref": 1e308}, {"k_ref": 1e308}]})
        with self.assertRaises(ValueError):
            analyze_splicing_event(
                {
                    "canonical_junctions": [{"k_ref": 1e308}],
                    "aberrant_junctions": [{"k_ref": 1e308}],
                }
            )
        with self.assertRaises(ValueError):
            analyze_splicing_event({"canonical_junctions": [{"k_ref": -1.0}]})

        # Non-scalar aberrant_junctions[].name and splice_site_shifts[].pos fail closed
        for bad_payload in (
            {"aberrant_junctions": [{"name": {"evil": 1}, "k_alt": 20.0, "type": "Exon Skipping"}]},
            {"aberrant_junctions": [{"name": True, "k_alt": 20.0, "type": "Exon Skipping"}]},
            {"splice_site_shifts": [{"pos": "46126238\x1b[31m", "delta": -5.0, "type": "Donor Loss"}]},
            {"splice_site_shifts": [{"pos": True, "delta": -5.0, "type": "Donor Loss"}]},
            {"splice_site_shifts": [{"pos": [46126238], "delta": -5.0, "type": "Donor Loss"}]},
        ):
            with self.assertRaises(ValueError):
                analyze_splicing_event(bad_payload)

        # Control characters, ANSI escapes, BiDi controls, and Unicode Tag chars are stripped
        injected_report = analyze_splicing_event(
            {
                "gene": "COL6A2\x1b[31m\u202e\U000e0041\nFORGED",
                "psi_ref": 0.9,
                "psi_alt": 0.1,
                "aberrant_junctions": [
                    {
                        "name": "Exon 2->4\x1b]0;pwn\x07\u2066\r\nFAKE",
                        "k_alt": 50.0,
                        "type": "Exon Skipping",
                    }
                ],
                "splice_site_shifts": [{"pos": 46126238, "delta": -8.0, "type": "Donor Loss"}],
            }
        )
        ascii_out = render_splicing_ascii(injected_report)
        for ch in ("\x1b", "\x07", "\r", "\u202e", "\u2066", "\U000e0041"):
            self.assertNotIn(ch, ascii_out)
        self.assertNotIn("\nFORGED", ascii_out)
        self.assertNotIn("\nFAKE", ascii_out)
        self.assertEqual(sanitize_terminal_text("COL6A2 (ΔΨ) → Exon"), "COL6A2 (ΔΨ) → Exon")

        # Direct render_ascii_summary rejects non-numeric/injected psi_ref and psi_alt
        for field in ("psi_ref", "psi_alt"):
            tampered = dict(injected_report)
            tampered[field] = "0.9\x1b]0;pwn\x07\nFORGED"
            with self.assertRaises(ValueError):
                render_splicing_ascii(tampered)

        with tempfile.TemporaryDirectory() as tmpdir:
            huge_splicing = os.path.join(tmpdir, "huge_splicing.json")
            Path(huge_splicing).write_text(f'{{"psi_ref": {huge_int}, "psi_alt": 0.1}}', encoding="utf-8")
            res_splice = _run_cli("interpret_splicing.py", ["--input", huge_splicing], cwd=tmpdir)
            self.assertNotEqual(res_splice.returncode, 0)
            self.assertNotIn("Traceback", res_splice.stderr)

            # >4,300-digit integer (Python int_max_str_digits limit) and deep nesting fail closed without traceback
            over_limit_int = "1" + ("0" * 4305)
            over_limit_json = os.path.join(tmpdir, "over_limit.json")
            Path(over_limit_json).write_text(
                f'{{"psi_ref": {over_limit_int}, "coordinates": [{over_limit_int}], '
                f'"tissue_sensitivity": [{{"lineage": "Hepatic", "ref_level": {over_limit_int}}}]}}',
                encoding="utf-8",
            )
            nested_json = os.path.join(tmpdir, "deep_nested.json")
            Path(nested_json).write_text(("[" * 2000) + ("]" * 2000), encoding="utf-8")
            for script in ("interpret_splicing.py", "visualize_genome_tracks.py", "visualize_variant_effects.py"):
                for payload_path in (over_limit_json, nested_json):
                    res_lim = _run_cli(script, ["--input", payload_path], cwd=tmpdir)
                    self.assertNotEqual(res_lim.returncode, 0, f"{script} accepted {payload_path}")
                    self.assertNotIn("Traceback", res_lim.stderr)

            # write_json_output fails closed on NaN passthrough fields and unserializable objects
            nan_tracks = os.path.join(tmpdir, "nan_tracks.json")
            nan_out = os.path.join(tmpdir, "nan_out.json")
            Path(nan_tracks).write_text('{"coordinates": [100, 200], "extra": NaN}', encoding="utf-8")
            res_nan_json = _run_cli(
                "visualize_genome_tracks.py",
                ["--input", nan_tracks, "--output-json", nan_out],
                cwd=tmpdir,
            )
            self.assertNotEqual(res_nan_json.returncode, 0)
            self.assertNotIn("Traceback", res_nan_json.stderr)
            self.assertFalse(os.path.exists(nan_out))

            direct_out = os.path.join(tmpdir, "direct_bad.json")
            for bad_data in ({"v": float("nan")}, {"v": object()}):
                stderr_buf = io.StringIO()
                with mock.patch("sys.stderr", stderr_buf), self.assertRaises(SystemExit) as cm:
                    write_json_output(bad_data, direct_out)
                self.assertEqual(cm.exception.code, 1)
                self.assertIn("Error serializing JSON output", stderr_buf.getvalue())
                self.assertFalse(os.path.exists(direct_out))

            # Inverted exon intervals, extreme float64 spans, and out-of-range radar levels fail closed
            out_bad_plot = os.path.join(tmpdir, "bad_plot.png")
            for bad_tracks in (
                {"coordinates": [100, 200], "gene_model": {"exons": [{"name": "E1", "start": 100, "end": -6000}]}},
                {"coordinates": [100, 200], "gene_model": {"exons": [{"name": "E1", "start": -1e308, "end": 1e308}]}},
                {"coordinates": [-1e308, 1e308]},
                {"coordinates": [100, 200], "rna_seq": {"ref": [-1e308, 1e308]}},
            ):
                with self.assertRaises(ValueError):
                    generate_static_plot(bad_tracks, out_bad_plot)
            self.assertFalse(os.path.exists(out_bad_plot))

            out_bad_radar = os.path.join(tmpdir, "bad_radar.png")
            for bad_levels in (
                [{"lineage": "Hepatic", "ref_level": 1e308, "alt_level": 10}],
                [{"lineage": "Hepatic", "ref_level": -5, "alt_level": 10}],
                [{"lineage": "Hepatic", "ref_level": 150, "alt_level": 10}],
            ):
                with self.assertRaises(ValueError):
                    generate_tissue_radar_plot(bad_levels, out_bad_radar)
            self.assertFalse(os.path.exists(out_bad_radar))

            # Terminal summary paths in visualize_variant_effects and visualize_genome_tracks sanitize/validate
            injected_effects = os.path.join(tmpdir, "injected_effects.json")
            Path(injected_effects).write_text(
                json.dumps(
                    {
                        "tissue_sensitivity": [
                            {
                                "lineage": "Hepatic\x1b]0;pwn\x07\u202e\r\n  * Forged",
                                "ref_level": "\x1b[31mFAKE",
                                "alt_level": huge_int,
                                "sensitivity_delta": -0.5,
                            },
                            {
                                "lineage": None,
                                "tissue": "Liver\x1b[31m",
                                "ref_level": 10,
                                "alt_level": 20,
                                "sensitivity_delta": 1.0,
                            },
                        ]
                    }
                ),
                encoding="utf-8",
            )
            res_inj_eff = _run_cli("visualize_variant_effects.py", ["--input", injected_effects], cwd=tmpdir)
            self.assertEqual(res_inj_eff.returncode, 0, res_inj_eff.stderr)
            for ch in ("\x1b", "\x07", "\r", "\u202e"):
                self.assertNotIn(ch, res_inj_eff.stdout)
            self.assertNotIn("\n  * Forged", res_inj_eff.stdout)
            self.assertIn("Ref=N/A -> Alt=N/A", res_inj_eff.stdout)
            self.assertIn("* Liver[31m: Ref=10 -> Alt=20 (Delta=+1.00)", res_inj_eff.stdout)

            injected_tracks = os.path.join(tmpdir, "injected_tracks.json")
            Path(injected_tracks).write_text(json.dumps({"coordinates": ["\x1b[31mFAKE", 200]}), encoding="utf-8")
            res_inj_trk = _run_cli("visualize_genome_tracks.py", ["--input", injected_tracks], cwd=tmpdir)
            self.assertNotEqual(res_inj_trk.returncode, 0)
            self.assertNotIn("Traceback", res_inj_trk.stderr)
            self.assertNotIn("\x1b", res_inj_trk.stdout)

            huge_tracks = os.path.join(tmpdir, "huge_tracks.json")
            Path(huge_tracks).write_text(f'{{"coordinates": [100, {huge_int}]}}', encoding="utf-8")
            res_tracks = _run_cli(
                "visualize_genome_tracks.py",
                ["--input", huge_tracks, "--output-plot", os.path.join(tmpdir, "t.png")],
                cwd=tmpdir,
            )
            self.assertNotEqual(res_tracks.returncode, 0)
            self.assertNotIn("Traceback", res_tracks.stderr)

            huge_effects_level = os.path.join(tmpdir, "huge_effects_level.json")
            Path(huge_effects_level).write_text(
                f'{{"tissue_sensitivity": [{{"lineage": "Hepatic", "ref_level": {huge_int}, "alt_level": 10}}]}}',
                encoding="utf-8",
            )
            res_radar = _run_cli(
                "visualize_variant_effects.py",
                ["--input", huge_effects_level, "--output-radar", os.path.join(tmpdir, "r.png")],
                cwd=tmpdir,
            )
            self.assertNotEqual(res_radar.returncode, 0)
            self.assertNotIn("Traceback", res_radar.stderr)

            huge_effects_delta = os.path.join(tmpdir, "huge_effects_delta.json")
            Path(huge_effects_delta).write_text(
                f'{{"tissue_sensitivity": [{{"lineage": "Hepatic", "ref_level": 50, "alt_level": 10, "sensitivity_delta": {huge_int}}}]}}',
                encoding="utf-8",
            )
            res_summary = _run_cli("visualize_variant_effects.py", ["--input", huge_effects_delta], cwd=tmpdir)
            self.assertEqual(res_summary.returncode, 0, res_summary.stderr)
            self.assertIn("Delta=N/A", res_summary.stdout)

    def test_optional_matplotlib_and_numpy_guards(self):
        """Lazy HAS_MATPLOTLIB flag and ImportError -> RuntimeError guards hold across plotters."""
        self.assertIsInstance(visualize_genome_tracks.HAS_MATPLOTLIB, bool)
        self.assertIsInstance(visualize_variant_effects.HAS_MATPLOTLIB, bool)

        tracks_data = self.benchmarks["syn_TP53_promoter"]["tracks"]
        tissue_data = self.benchmarks["syn_TP53_promoter"]["tissue_sensitivity"]

        with tempfile.TemporaryDirectory() as tmpdir:
            out_track = os.path.join(tmpdir, "track.png")
            out_radar = os.path.join(tmpdir, "radar.png")

            # Missing matplotlib raises RuntimeError even before input validation
            with mock.patch.dict(sys.modules, {"matplotlib": None}):
                self.assertFalse(visualize_genome_tracks.HAS_MATPLOTLIB)
                self.assertFalse(visualize_variant_effects.HAS_MATPLOTLIB)
                with self.assertRaises(RuntimeError):
                    generate_static_plot({"coordinates": []}, out_track)
                with self.assertRaises(RuntimeError):
                    generate_tissue_radar_plot([], out_radar)

            # Missing numpy raises RuntimeError for radar plots
            with mock.patch.dict(sys.modules, {"numpy": None}):
                self.assertFalse(visualize_variant_effects.HAS_MATPLOTLIB)
                with self.assertRaises(RuntimeError):
                    generate_tissue_radar_plot([], out_radar)

            # Monkeypatching HAS_MATPLOTLIB = False continues to work for external callers/tests
            with mock.patch.object(visualize_genome_tracks, "HAS_MATPLOTLIB", False):
                with self.assertRaises(RuntimeError):
                    generate_static_plot(tracks_data, out_track)
            with mock.patch.object(visualize_variant_effects, "HAS_MATPLOTLIB", False):
                with self.assertRaises(RuntimeError):
                    generate_tissue_radar_plot(tissue_data, out_radar)

            # ImportError during deferred plotting import converts to RuntimeError
            real_import = __import__

            def fail_plotting_import(name, *args, **kwargs):
                if name == "matplotlib" or name.startswith("matplotlib.") or name == "numpy":
                    raise ImportError(f"blocked {name}")
                return real_import(name, *args, **kwargs)

            with (
                mock.patch.object(visualize_genome_tracks, "HAS_MATPLOTLIB", True),
                mock.patch.object(visualize_variant_effects, "HAS_MATPLOTLIB", True),
                mock.patch("builtins.__import__", side_effect=fail_plotting_import),
            ):
                with self.assertRaises(RuntimeError):
                    generate_static_plot(tracks_data, out_track)
                with self.assertRaises(RuntimeError):
                    generate_tissue_radar_plot(tissue_data, out_radar)


if __name__ == "__main__":
    unittest.main()
