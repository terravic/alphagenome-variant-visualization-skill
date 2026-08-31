# AlphaGenome Variant Visualization and Interpretation Skill

The AlphaGenome Variant Visualization skill is a computational framework for interpreting, quantifying, and visualizing the functional regulatory consequences of human genetic variants across 11 molecular modalities.

This skill is packaged for deployment in conversational agent platforms and execution environments adhering to standard skill specifications. It operates through an automated two-stage workflow: it first processes and quantifies the biological impact of the input query or uploaded data, and then generates an interactive HTML5 and WebGL visual dashboard (`ui/alphagenome_dashboard.html`) to visually represent the findings.

---

## 1. Project Directory Structure and File Tree

Below is the complete file tree of the project:

```text
alphagenome-variant-visualization-skill/
├── SKILL.md                          # Skill definition manifest and workflow runbook for agents
├── pyproject.toml                    # Python project configuration and script entry points
├── README.md                         # Project documentation and usage guide
├── docs/
│   ├── alphagenome_api.md            # Modality specifications, coordinate systems, and JSON schemas
│   ├── dashboard_guide.md            # Component reference for the interactive UI dashboard panels
│   ├── interpretation_guide.md       # Decision criteria, quantitative cutoffs, and NMD logic
│   └── report_templates.md           # Markdown report templates for clinical and research workflows
├── examples/
│   ├── sample_hbb_dashboard.html     # Standalone HTML dashboard example generated from sample upload
│   └── sample_variant_upload.json    # Populated sample JSON file for custom file upload testing
├── scripts/
│   ├── analyze_ism.py                # In-silico mutagenesis sequence importance and motif scanner
│   ├── generate_dashboard.py         # Compiles analysis JSON into the standalone HTML dashboard
│   ├── interpret_splicing.py         # Quantitative splicing and Delta PSI interpretation engine
│   ├── lookup_gene_info.py           # Gene, transcript, TSS, and exon structure lookup
│   ├── resolve_ontology_terms.py     # Biosample, tissue, and cell type ontology resolver
│   ├── visualize_genome_tracks.py    # Multi-track epigenomic signal visualizer (PNG/SVG/JSON)
│   └── visualize_variant_effects.py  # Multi-lineage sensitivity radar plotter
├── tests/
│   ├── synthetic_benchmarks.json     # Standardized synthetic benchmark datasets (Zero PHI)
│   └── test_scripts.py               # Automated unit and integration test suite
└── ui/
    ├── alphagenome_dashboard.html    # Compiled standalone interactive dashboard artifact
    ├── assets/                       # UI assets and static resources
    └── dashboard_template.html       # HTML5 and WebGL dashboard template
```

---

## 2. Two-Stage Workflow Architecture

The skill follows a structured execution flow when evaluating genetic variants:

```text
+----------------------------------------------------------------------------------------+
| STAGE 1: Automated Biological Processing & Quantitative Interpretation                 |
| * Gene & Transcript Resolution: Locates exon intervals, strand, and TSS via local GTF. |
| * Ontology Mapping: Resolves tissues and cell types to standard UBERON, CL, EFO CURIEs.|
| * Splicing & Motif Analytics: Computes Delta PSI, junction shifts, and PWM motif loss. |
| * Causal Mechanism Synthesis: Constructs a step-by-step biological cascade path.       |
+----------------------------------------+-----------------------------------------------+
                                         |
                                         v
+----------------------------------------------------------------------------------------+
| STAGE 2: Interactive Rich UI Dashboard Compilation                                     |
| * Compiles all numerical metrics into a standalone HTML5 and WebGL visual artifact.    |
| * Renders 3D DNA/chromatin visualizer, Sashimi arcs, multi-track signals, and radar.   |
| * Delivers an executive chat summary and a clickable link to the interactive dashboard.|
+----------------------------------------------------------------------------------------+
```

---

## 3. Non-Technical User Guide: How to Use This Skill

This guide explains how any user can interact with this skill in an AI chat assistant without writing code, running terminal commands, or managing software installations.

### Overview

When you chat with an AI assistant equipped with this skill, the assistant automatically performs biological calculations in the background and delivers two outputs:
1. A concise text summary in the chat window explaining the variant's biological effect in clear, accessible language.
2. A direct link to an interactive visual dashboard (`ui/alphagenome_dashboard.html`) that you can open in any web browser to explore 3D models, genome tracks, splicing diagrams, and causal pathways.

---

### Step 1: Provide Your Variant Information

You can interact with the skill using either of two methods:

#### Option A: Type a Plain-Text Prompt (No File Needed)
In most cases, you do not need to upload any files. Simply type your question in the chat box with:
- The **genomic coordinate and base change** (e.g., `chr21:46126238 G>C` or `chr17:7675148 G>A`).
- The **gene name** (e.g., *COL6A2*, *TP53*, *HBA2*, or *HBB*).
- The **tissue or organ of interest** (e.g., *skeletal muscle*, *liver*, or *erythroblasts*).

#### Option B: Upload a Pre-Computed Data File
If you have a JSON file of predictions or splice junction read counts from a sequencing pipeline, attach the file to your chat message.
- A complete, ready-to-use sample upload file is included at [`examples/sample_variant_upload.json`](examples/sample_variant_upload.json).
- Supported file types: `.json`, `.tsv`, `.csv`, `.vcf`.

---

### Step 2: Sample Prompts You Can Copy and Paste

Here are real-world prompt examples you can copy directly into your AI chat assistant:

#### Example 1: Splicing Disruption in a Muscle Gene
```text
Please analyze the variant chr21:46126238 G>C in the COL6A2 gene in skeletal muscle. Quantify the splicing impact, determine if exon skipping or nonsense-mediated decay occurs, and generate the interactive visual UI dashboard.
```
- **What happens**: The assistant identifies that this mutation destroys a splice donor site, causing Exon 3 to be completely skipped (Delta PSI = -0.960). It calculates a -65% loss of functional protein due to cellular quality control (nonsense-mediated decay) and produces an interactive visual report.

#### Example 2: Non-Coding Promoter Mutation in a Tumor Suppressor Gene
```text
Evaluate the regulatory effect of the non-coding mutation chr17:7675148 G>A in the TP53 promoter in liver tissue. Assess transcription factor motif loss, chromatin accessibility changes, and produce the multi-track visual report.
```
- **What happens**: The assistant analyzes a mutation located 85 base pairs before the start of the *TP53* gene. It finds that critical regulator proteins (CTCF and SP1) can no longer bind to the DNA, causing an 88% drop in DNA accessibility and an 85% reduction in gene expression.

#### Example 3: Distal Enhancer Activation Near a Hemoglobin Gene
```text
Screen the intergenic variant chr16:223500 T>G near HBA2 in erythroblasts. Identify if any de novo transcription factor motifs are created and generate the full 6-panel interactive UI dashboard.
```
- **What happens**: The assistant screens a mutation located 24,000 base pairs away from the *HBA2* gene. It discovers that this mutation creates a new binding dock for the blood cell master regulator GATA1, opening up the local chromatin and boosting globin gene activity by +140%.

#### Example 4: Verifying a Neutral / Benign Genetic Change
```text
Run an analysis on chr7:5529776 C>T in ACTB in HepG2 cells to confirm its neutral regulatory status and generate the baseline visual report.
```
- **What happens**: The assistant confirms that this synonymous DNA change has no effect on splicing, chromatin, or protein expression, classifying it as a neutral baseline control.

#### Example 5: Analyzing an Uploaded Data File
```text
I have attached a JSON file containing variant prediction metrics (examples/sample_variant_upload.json). Please process the splicing and epigenomic shifts in this file, synthesize the causal molecular mechanism, and compile the interactive UI dashboard artifact.
```
- **What happens**: The assistant reads your uploaded file, analyzes a deep intronic mutation in *HBB* that creates a cryptic splice donor and incorporates a 128bp pseudo-exon, and generates a custom dashboard containing all your data.

#### Example 6: Multi-Case Benchmark Workbench
```text
Run the AlphaGenome visualization skill across the four synthetic benchmark test cases and compile the interactive dashboard workbench with case switcher capabilities.
```

---

### Step 3: Exploring the Interactive Visual Dashboard

Once the assistant finishes running, click the generated link (`ui/alphagenome_dashboard.html`) to open the interactive dashboard in your browser. The dashboard contains six coordinated panels:

#### Header & Regulatory Severity Gauge
- **Speedometer Gauge**: Displays the overall severity score from 0% (benign/neutral) to 100% (severe regulatory disruption).
- **Benchmark Case Selector**: Allows switching between preloaded benchmark scenarios on the fly.
- **Theme Toggle**: Switches between Dark Mode and Light Mode.
- **Load JSON Button**: Opens any custom analysis JSON file from your computer directly into the interface.

#### Panel 1: 3D DNA & Chromatin Conformation Visualizer
- **3D Double Helix**: Renders the 28-rung DNA double helix with real nucleotide sequence labels.
- **Target Mutation Node**: Highlights the reference base in cyan (REF state) and the alternate base in pulsing coral (ALT state).
- **Transcription Factor Complex**: Displays regulatory protein recruitment versus ablation in real time.
- **Interactive View Controls**: Use the Zoom In (`+`), Zoom Out (`-`), and Reset (`Reset`) buttons, or scroll with your mouse wheel to zoom. Click and drag to rotate the 3D model in any direction.

#### Panel 2: Multi-Modal Impact & Tissue Sensitivity Radar
- **Multi-Lineage Radar Chart**: Compares baseline wildtype signals (cyan) against mutant impacts (orange) across six major organ systems (blood, muscle, heart, liver, brain, skin).
- **Discovery Hits Table**: Lists all cell types with predicted regulatory shifts and allows filtering by severity, splicing, or chromatin modalities.

#### Panel 3: Genome Browser Multi-Track Studio
- **Epigenomic Tracks**: Displays stacked tracks for Gene Exon Models, RNA-seq expression, DNase I accessibility, H3K27ac active enhancer marks, and H3K4me3 promoter marks.
- **Interactive Sliders**:
  - **Horizontal Track Zoom Slider**: Zooms the genomic coordinate axis from 50% to 250% resolution.
  - **Vertical Scroll Slider**: A dedicated vertical scrollbar on the right allows smooth navigation across all five track layers.
- **View Toggle**: Switches between overlay view (Ref vs Alt) and differential delta view (Alt - Ref).

#### Panel 4: Interactive Sashimi Splicing Studio
- **Dual Independent Sliders**:
  - **Slider 1 (Graphical Sashimi Plot)**: Features an **Arc Height Zoom Slider** (40% to 180%) in the header and a dedicated vertical scroll slider on the side to navigate Bezier arc heights and exon structures.
  - **Slider 2 (Junction Breakdown Table)**: A dedicated vertical scroll slider on the side with a sticky header to inspect reference read counts ($k_\text{ref}$), mutant read counts ($k_\text{alt}$), and net read shifts ($\Delta k$) for all splice junctions.
- **Visual Splicing Indicators**: Canonical junctions appear as blue arcs; aberrant skipping or cryptic junctions appear as neon coral arcs.

#### Panel 5: In-Silico Mutagenesis & TF Motif Studio
- **40bp Interactive Sequence Strip**:
  - Click **any nucleotide** in the 40bp sequence strip to inspect its exact position offset, reference base, and local context.
  - The variant locus (Offset 0) is highlighted in a distinct coral border.
- **Affected TF Motif Cards**:
  - Displays ablated or de novo created transcription factor binding motifs with JASPAR IDs and score deltas.
  - Click **any motif card** to highlight its exact binding footprint span across the 40bp sequence strip.
- **Full 40bp Substitution Matrix Table**:
  - Displays single-nucleotide perturbation scores ($A, C, G, T$) across the entire 40bp context.
  - Selecting any base in the sequence strip **automatically scrolls and highlights** the corresponding row in the matrix table.
  - Clicking any row in the table moves the sequence selection in the visual strip.

#### Panel 6: Molecular Mechanism Causal Cascade
- **End-to-End Biological Narrative**: Traces the 5-stage causal chain from DNA Sequence Alteration -> TF Binding Disruption -> Epigenetic Remodeling -> Transcript Splicing Dysregulation -> Clinical Disease Phenotype.
- **Biological Layer Badges**: Categorizes each step by its biological layer.
- **Cross-Panel Evidence Linking**: Each step links directly to the dashboard panel providing empirical data.
- **Step Through Cascade Walkthrough**: Click **Step Through Cascade** to step through the five stages sequentially with auto-scrolling, or click **Reset** to restore the full view.
- **Dedicated Vertical Scroll Slider**: Allows smooth scrolling through complex multi-stage causal chains.

#### Raw JSON Data Inspector Drawer
- Click **Raw JSON Inspector** in the top navigation bar to slide open the raw JSON data tree viewer, complete with a **Copy JSON** button to copy data directly to your clipboard.

---

## 4. Technical CLI and Python Developer Guide

For bioinformaticians, software engineers, and automated computational pipelines, all modules can be executed directly from the terminal or imported as Python functions.

### Environment Setup

```bash
# Clone or navigate to the repository directory
cd alphagenome-variant-visualization-skill

# Using uv (recommended)
uv venv
source .venv/bin/activate
uv pip install -e .

# Or using standard pip
python3 -m venv .venv
source .venv/bin/activate
pip install -e .
```

---

### Command-Line Script Execution Reference

#### 1. Gene and Transcript Lookup (`lookup_gene_info.py`)
Resolves gene symbols or genomic coordinates to Ensembl transcript IDs, strands, TSS, and exon boundaries.

```bash
# Query by HGNC symbol
python3 scripts/lookup_gene_info.py --gene COL6A2 --pretty

# Query by genomic coordinate
python3 scripts/lookup_gene_info.py --coord chr21:46126238 --pretty

# Save query output to JSON file
python3 scripts/lookup_gene_info.py --gene TP53 --output gene_tp53.json
```

#### 2. Biosample and Ontology Resolution (`resolve_ontology_terms.py`)
Maps tissue and cell line names to standard UBERON, CL, and EFO ontology CURIEs.

```bash
# Resolve tissue term
python3 scripts/resolve_ontology_terms.py --term "skeletal muscle" --pretty

# Resolve cell line name
python3 scripts/resolve_ontology_terms.py --term "K562" --pretty

# Keyword search across catalog
python3 scripts/resolve_ontology_terms.py --search "liver" --pretty
```

#### 3. Splicing Interpretation (`interpret_splicing.py`)
Calculates Percent Spliced In (PSI), evaluates canonical donor/acceptor loss, exon skipping, and NMD risk.

```bash
# Run on built-in synthetic benchmark case
python3 scripts/interpret_splicing.py --benchmark syn_COL6A2_skip --ascii

# Run on custom JSON file
python3 scripts/interpret_splicing.py --input examples/sample_variant_upload.json --output splicing_report.json --pretty
```

#### 4. In-Silico Mutagenesis & TF Motif Analysis (`analyze_ism.py`)
Scans 40bp sequence windows for transcription factor motif alterations and generates substitution matrices.

```bash
# Run on built-in benchmark case
python3 scripts/analyze_ism.py --benchmark syn_COL6A2_skip --ascii

# Run on specific sequence window
python3 scripts/analyze_ism.py \
  --seq "CAGCCCTGTCCTCTTAGGGTAAGTGCCCTGGAGCCCAGTG" \
  --pos 18 \
  --ref G \
  --alt C \
  --ascii
```

#### 5. Epigenomic Track Visualizer (`visualize_genome_tracks.py`)
Generates stacked signals for RNA-seq, DNase-seq, H3K27ac, and H3K4me3.

```bash
# Render high-resolution static PNG track figure
python3 scripts/visualize_genome_tracks.py --benchmark syn_COL6A2_skip --output-plot tracks_col6a2.png

# Export track coordinates and signals to JSON
python3 scripts/visualize_genome_tracks.py --benchmark syn_TP53_promoter --output-json tracks_tp53.json
```

#### 6. Tissue Sensitivity Radar Plotter (`visualize_variant_effects.py`)
Plots multi-lineage sensitivity spider charts comparing wildtype baseline and mutant impacts.

```bash
# Render static radar chart image
python3 scripts/visualize_variant_effects.py --benchmark syn_COL6A2_skip --output-radar radar_col6a2.png
```

#### 7. Interactive Dashboard Generator (`generate_dashboard.py`)
Compiles variant analysis JSON into the standalone HTML5 and WebGL visual dashboard.

```bash
# Generate dashboard for a single custom upload file
python3 scripts/generate_dashboard.py \
  --input examples/sample_variant_upload.json \
  --output ui/alphagenome_dashboard.html

# Generate multi-case benchmark dashboard
python3 scripts/generate_dashboard.py \
  --input tests/synthetic_benchmarks.json \
  --case syn_COL6A2_skip \
  --output ui/alphagenome_dashboard.html
```

---

### Python Scripting Integration Example

```python
import json
from scripts.lookup_gene_info import lookup_by_symbol
from scripts.resolve_ontology_terms import resolve_term
from scripts.interpret_splicing import analyze_splicing_event
from scripts.analyze_ism import evaluate_ism
from scripts.generate_dashboard import build_dashboard

# Step 1: Resolve Gene Structure
gene_info = lookup_by_symbol("COL6A2")

# Step 2: Resolve Tissue Context
ontology_info = resolve_term("skeletal muscle")

# Step 3: Run In-Silico Mutagenesis
seq_window = "CAGCCCTGTCCTCTTAGGGTAAGTGCCCTGGAGCCCAGTG"
ism_results = evaluate_ism(seq_window, pos_in_window=18, ref_base="G", alt_base="C")

# Step 4: Quantify Splicing
with open("examples/sample_variant_upload.json") as f:
    payload = json.load(f)
splicing_results = analyze_splicing_event(payload["splicing"])

# Step 5: Compile Standalone HTML Dashboard
html_output = build_dashboard(payload, default_case="upload_HBB_cryptic_pseudoexon")
with open("ui/alphagenome_dashboard.html", "w") as f:
    f.write(html_output)

print("Pipeline execution complete. Dashboard generated at ui/alphagenome_dashboard.html")
```

---

## 5. Built-in Benchmark Scenarios and Standalone Upload Dataset (Zero PHI)

To enable self-contained testing and offline demonstration without access to external API credentials or protected health information, this skill includes both a 4-case pre-built benchmark suite and an independent 5th sample upload dataset:

### Built-in Cases (Preloaded in UI Dropdown: `tests/synthetic_benchmarks.json`)

| Case Identifier | Variant ID | Target Gene | Biosample | Primary Consequence |
| :--- | :--- | :--- | :--- | :--- |
| `syn_COL6A2_skip` | `chr21:46126238:G>C` | *COL6A2* | Skeletal Muscle (`UBERON:0001134`) | Canonical splice donor loss, 100% Exon 3 skipping (Delta PSI = -0.960), -65% transcript loss via NMD. |
| `syn_TP53_promoter` | `chr17:7675148:G>A` | *TP53* | Liver / Hepatocyte (`UBERON:0002107`) | Promoter core disruption (-85bp from TSS), CTCF/SP1 motif ablation, -88% DNase collapse, -85% RNA drop. |
| `syn_HBA2_enhancer` | `chr16:223500:T>G` | *HBA2* | Erythroblasts / K562 (`CL:0000765`) | De novo GATA1/TAL1 enhancer creation (+24kb), chromatin opening, +140% erythroid globin boost. |
| `syn_ACTB_control` | `chr7:5529776:C>T` | *ACTB* | Ubiquitous / HepG2 (`EFO:0001187`) | Exonic synonymous variant (p.Gly120=), concordant baseline across all 11 modalities (Delta PSI = 0.00). |

### Standalone Fifth Sample Dataset (Not in Dropdown: `examples/sample_variant_upload.json`)

Use this independent file to test dynamic JSON loading in the UI via the **Load JSON** button or via command line:

| Case Identifier | Variant ID | Target Gene | Biosample | Primary Consequence |
| :--- | :--- | :--- | :--- | :--- |
| `upload_HBB_cryptic_pseudoexon` | `chr11:5226780:A>G` | *HBB* | Bone Marrow Erythroblasts (`CL:0000765`) | Deep intronic mutation in Intron 2 (+240bp) creating a high-affinity U1 splice donor consensus (`MAG\|GTRAGT`), incorporating a 128bp pseudo-exon, shifting reading frame, triggering NMD, and causing -78% expression loss. |

---

## 6. Automated Python Unit Testing

A comprehensive Python `unittest` test suite is provided to verify that all gene lookups, ontology resolvers, splicing calculations, ISM motif scanners, plotting routines, and dashboard generators are operational on your local machine.

### Running the Test Suite

Execute the test suite using either of the following commands:

```bash
# Run test suite script directly
python3 tests/test_scripts.py

# Or run using standard Python unittest discovery
python3 -m unittest discover -s tests -p "test_*.py"
```

### Verified Test Cases

The test suite validates 9 modular test cases:
1. `test_lookup_gene_info_symbol`: Verifies Ensembl gene, transcript, and exon structure lookup for *COL6A2*, *TP53*, and *HBB*.
2. `test_lookup_gene_info_coordinates`: Verifies coordinate string parsing and range lookups.
3. `test_resolve_ontology_terms`: Verifies tissue, cell line, and CURIE mapping across UBERON, CL, and EFO.
4. `test_interpret_splicing`: Verifies Delta PSI calculation, junction shift detection, and NMD trigger predictions.
5. `test_analyze_ism`: Verifies in-silico mutagenesis sequence analysis, substitution matrices, and PWM motif scanning.
6. `test_visualize_tracks_and_radar`: Verifies static figure rendering for epigenomic tracks and radar charts.
7. `test_dashboard_generation_multicase`: Verifies full HTML dashboard compilation from multi-case benchmark suites.
8. `test_dashboard_generation_custom_upload`: Verifies HTML dashboard generation from external single-case upload payloads.
9. `test_sample_variant_upload_payload_completeness`: Verifies that `examples/sample_variant_upload.json` satisfies all schema requirements across all 6 dashboard panels.

Expected output:
```text
.........
----------------------------------------------------------------------
Ran 9 tests in 1.950s

OK
```

---

## 7. Data Privacy and Compliance

All data files, benchmark scenarios, coordinates, and rsIDs in this repository are **100% synthetic in-silico constructs**. They contain no real patient data, protected health information (PHI), or identifiable human subjects data.
