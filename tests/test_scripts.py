#!/usr/bin/env python3
"""
Automated Test Suite for AlphaGenome Variant Visualization Skill

Run locally after installation to verify all skill components:
    python3 tests/test_scripts.py
or:
    python3 -m unittest discover -s tests -p "test_*.py"
"""

import json
import os
import sys
import unittest

# Ensure project root is in python path
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from scripts.lookup_gene_info import lookup_by_symbol, lookup_by_coordinate, parse_coordinate_string
from scripts.resolve_ontology_terms import resolve_term, search_all_terms
from scripts.interpret_splicing import analyze_splicing_event
from scripts.analyze_ism import evaluate_ism, scan_motifs_in_sequence
from scripts.visualize_genome_tracks import generate_static_plot
from scripts.visualize_variant_effects import generate_tissue_radar_plot
from scripts.generate_dashboard import build_dashboard


class TestAlphaGenomeSkill(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        with open("tests/synthetic_benchmarks.json", "r", encoding="utf-8") as f:
            cls.benchmarks = json.load(f)

        with open("examples/sample_variant_upload.json", "r", encoding="utf-8") as f:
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

    def test_lookup_gene_info_coordinates(self):
        """Test genomic coordinate parsing and range lookup."""
        coord = parse_coordinate_string("chr21:46126238")
        self.assertIsNotNone(coord)
        self.assertEqual(coord[0], "chr21")
        self.assertEqual(coord[1], 46126238)

        # Nearby gene search
        hits = lookup_by_coordinate("chr21", 46126238)
        self.assertTrue(any(g["gene_symbol"] == "COL6A2" for g in hits))

    def test_resolve_ontology_terms(self):
        """Test ontology resolution for biosamples and cell types."""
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

        # CURIE direct lookup
        res_curie = resolve_term("UBERON:0002084")
        self.assertIsNotNone(res_curie)
        self.assertEqual(res_curie["preferred_name"], "Heart Left Ventricle")

    def test_interpret_splicing(self):
        """Test quantitative splicing analysis on synthetic cases."""
        col6a2_splicing = self.benchmarks["syn_COL6A2_skip"]["splicing"]
        report = analyze_splicing_event(col6a2_splicing)
        
        self.assertEqual(report["gene"], "COL6A2")
        self.assertEqual(report["classification"], "High-Impact Aberrant Splicing")
        self.assertTrue(report["nmd_predicted"])
        self.assertLess(report["delta_psi"], -0.5)

        # Test benign control
        actb_splicing = self.benchmarks["syn_ACTB_control"]["splicing"]
        actb_report = analyze_splicing_event(actb_splicing)
        self.assertEqual(actb_report["classification"], "Intact / Neutral Splicing")
        self.assertFalse(actb_report["nmd_predicted"])
        self.assertEqual(actb_report["delta_psi"], 0.0)

    def test_analyze_ism(self):
        """Test in-silico mutagenesis sequence analysis and motif detection."""
        # COL6A2 splice donor ablation
        seq_col6a2 = "CAGCCCTGTCCTCTTAGGGTAAGTGCCCTGGAGCCCAGTG"
        ism_report = evaluate_ism(seq_col6a2, 18, "G", "C")
        
        self.assertEqual(ism_report["ref_base"], "G")
        self.assertEqual(ism_report["alt_base"], "C")
        self.assertGreater(len(ism_report["matrix_4x4"]), 0)
        self.assertIn("C", ism_report["substitution_scores"])

        # Motif scanning
        tf_hits = scan_motifs_in_sequence("CCCTCGGGGCCT")
        self.assertTrue(any(h["motif_id"] == "CTCF" for h in tf_hits))

    def test_visualize_tracks_and_radar(self):
        """Test static plot figure generation."""
        os.makedirs("tests/scratch", exist_ok=True)
        track_img = "tests/scratch/test_track_plot.png"
        tracks_data = self.benchmarks["syn_TP53_promoter"]["tracks"]
        generate_static_plot(tracks_data, track_img, "TP53 Test Tracks")
        self.assertTrue(os.path.exists(track_img))

        radar_img = "tests/scratch/test_radar_plot.png"
        tissue_data = self.benchmarks["syn_TP53_promoter"]["tissue_sensitivity"]
        generate_tissue_radar_plot(tissue_data, radar_img, "TP53 Lineage Radar")
        self.assertTrue(os.path.exists(radar_img))

    def test_dashboard_generation_multicase(self):
        """Test full HTML interactive dashboard compilation from multi-case benchmarks."""
        html_out = build_dashboard(self.benchmarks, default_case="syn_COL6A2_skip")
        self.assertIn("AlphaGenome Variant Visualization", html_out)
        self.assertIn("syn_COL6A2_skip", html_out)
        self.assertIn("syn_TP53_promoter", html_out)
        self.assertIn("syn_HBA2_enhancer", html_out)
        self.assertIn("syn_ACTB_control", html_out)
        self.assertIn("<canvas id=\"canvas3D\"", html_out)
        self.assertIn("<canvas id=\"tracksCanvas\"", html_out)

    def test_dashboard_generation_custom_upload(self):
        """Test HTML dashboard compilation from external standalone custom upload payload."""
        html_out = build_dashboard(self.sample_upload, default_case="upload_HBB_cryptic_pseudoexon")
        self.assertIn("AlphaGenome Variant Visualization", html_out)
        self.assertIn("upload_HBB_cryptic_pseudoexon", html_out)
        self.assertIn("HBB", html_out)
        self.assertIn("chr11:5226780:A>G", html_out)
        self.assertIn("<canvas id=\"canvas3D\"", html_out)

    def test_sample_variant_upload_payload_completeness(self):
        """Verify that the fifth sample upload JSON contains all required data for all 6 UI panels."""
        upload_data = self.sample_upload
        
        # Verify Identity Card fields
        self.assertEqual(upload_data["case_id"], "upload_HBB_cryptic_pseudoexon")
        self.assertEqual(upload_data["variant_id"], "chr11:5226780:A>G")
        self.assertEqual(upload_data["gene_symbol"], "HBB")
        self.assertIn("severity_score", upload_data)
        self.assertGreaterEqual(upload_data["severity_score"], 0)
        self.assertLessEqual(upload_data["severity_score"], 100)
        self.assertGreater(len(upload_data["quick_findings"]), 0)

        # Verify Panel 3 (Tracks)
        tracks = upload_data["tracks"]
        self.assertIn("coordinates", tracks)
        self.assertIn("rna_seq", tracks)
        self.assertIn("dnase", tracks)
        self.assertIn("h3k27ac", tracks)
        self.assertIn("h3k4me3", tracks)
        self.assertEqual(len(tracks["coordinates"]), len(tracks["rna_seq"]["ref"]))
        self.assertEqual(len(tracks["coordinates"]), len(tracks["rna_seq"]["alt"]))

        # Verify Panel 4 (Splicing)
        splicing = upload_data["splicing"]
        self.assertIn("delta_psi", splicing)
        self.assertIn("canonical_junctions", splicing)
        self.assertIn("aberrant_junctions", splicing)
        self.assertGreater(len(splicing["aberrant_junctions"]), 0)

        # Verify Panel 5 (In-Silico Mutagenesis)
        ism = upload_data["ism"]
        self.assertIn("ref_sequence", ism)
        self.assertEqual(len(ism["ref_sequence"]), 40)
        self.assertIn("matrix_4x4", ism)
        self.assertIn("motifs_created", ism)

        # Verify Panel 2 (Tissue Sensitivity & Discovery Hits)
        self.assertGreaterEqual(len(upload_data["tissue_sensitivity"]), 6)
        self.assertGreaterEqual(len(upload_data["discovery_hits"]), 5)

        # Verify Panel 6 (Causal Cascade Flow)
        self.assertGreaterEqual(len(upload_data["causal_flow"]), 4)


if __name__ == "__main__":
    unittest.main()
