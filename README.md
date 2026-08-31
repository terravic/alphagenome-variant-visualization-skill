# AlphaGenome Variant Visualization & Interpretation Skill

The AlphaGenome Variant Visualization skill is a computational framework for interpreting, quantifying, and visualizing the functional regulatory consequences of human genetic variants across 11 molecular modalities.

This skill is packaged for deployment in Gemini Enterprise App, Antigravity, and other conversational agent platforms adhering to the standard `SKILL.md` specification and Skill Plug-in architecture. It operates through an automated two-stage workflow: it first processes and quantifies the biological impact of the input query or uploaded data, and then generates an interactive HTML5/Canvas/WebGL visual workbench (`ui/alphagenome_dashboard.html`) to visually represent the findings.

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
    └── dashboard_template.html       # HTML5, Canvas, and WebGL dashboard template
```

---

## 2. Two-Stage Workflow Architecture

The skill follows a structured execution flow when evaluating genetic variants:

```
┌────────────────────────────────────────────────────────────────────────────────────────┐
│ STAGE 1: Automated Biological Processing & Quantitative Interpretation                 │
│ • Gene & Transcript Resolution: Locates exon intervals, strand, and TSS via local GTF. │
│ • Ontology Mapping: Resolves tissues and cell types to standard UBERON, CL, EFO CURIEs.│
│ • Splicing & Motif Analytics: Computes Delta PSI, junction shifts, and PWM motif loss. │
│ • Causal Mechanism Synthesis: Constructs a step-by-step biological cascade path.       │
└────────────────────────────────────────┬───────────────────────────────────────────────┘
                                         │
                                         ▼
┌────────────────────────────────────────────────────────────────────────────────────────┐
│ STAGE 2: Interactive Rich UI Dashboard Compilation                                     │
│ • Compiles all numerical metrics into a standalone HTML5/Canvas/WebGL artifact.        │
│ • Renders 3D DNA/chromatin visualizer, Sashimi arcs, multi-track signals, and radar.   │
│ • Delivers an executive chat summary and a clickable link to the interactive dashboard.│
└────────────────────────────────────────────────────────────────────────────────────────┘
```

---

## 3. How to Prompt the Skill in an Agent Harness

In conversational platforms such as Gemini Enterprise App or Antigravity, the skill is invoked using natural language prompts. The agent reads the request, executes the underlying analysis scripts, and returns both an executive summary and an interactive HTML visual artifact.

### Operational Modes

#### 1. Prompt-Only Mode (No File Upload Required)
You can provide variant coordinates, gene names, and tissue types directly in your prompt. The skill uses its built-in genomic reference data and analytical models to perform the complete analysis automatically.

#### 2. File Upload Mode (Analyzing Custom Data)
You can attach an external JSON file containing custom AlphaGenome predictions, junction counts, or variant metrics. A fully structured reference file is available at [`examples/sample_variant_upload.json`](examples/sample_variant_upload.json).

Supported file formats:
- **JSON (`.json`)**: Structured variant prediction payload.
- **Tabular Files (`.tsv` / `.csv`)**: Junction metrics with columns `donor`, `acceptor`, `k_ref`, and `k_alt`.
- **VCF Files (`.vcf`)**: Standard variant records containing `CHROM`, `POS`, `REF`, and `ALT`.

---

### Prompting Examples

#### Prompt 1: Splicing Disruption & Exon Skipping Analysis
```text
Please analyze the variant chr21:46126238 G>C in the COL6A2 gene in skeletal muscle. Quantify the splicing impact, determine if exon skipping or nonsense-mediated decay occurs, and generate the interactive visual UI dashboard.
```

- **Execution Flow**:
  1. Resolves *COL6A2* Exon 3 donor site (+1 position).
  2. Calculates $\Delta\Psi = -0.960$ (100% exon skipping from Exon 2 to Exon 4).
  3. Predicts nonsense-mediated decay (NMD) causing a 65% reduction in transcript expression.
  4. Generates the interactive dashboard displaying the aberrant splicing arc in neon red.

#### Prompt 2: Core Promoter Mutation & Transcription Factor Loss
```text
Evaluate the regulatory effect of the non-coding mutation chr17:7675148 G>A in the TP53 promoter in liver tissue. Assess transcription factor motif loss, chromatin accessibility changes, and produce the multi-track visual report.
```

- **Execution Flow**:
  1. Identifies position -85bp upstream of the *TP53* transcription start site.
  2. Detects ablation of the core CTCF/SP1 zinc-finger binding consensus motif.
  3. Quantifies an 88% collapse in local DNase accessibility and an 85% drop in hepatic RNA expression.
  4. Delivers the multi-track browser view and causal mechanism cascade.

#### Prompt 3: Intergenic Variant & De Novo Enhancer Gain
```text
Screen the intergenic variant chr16:223500 T>G near HBA2 in erythroblasts. Identify if any de novo transcription factor motifs are created and generate the full 6-panel interactive UI dashboard.
```

- **Execution Flow**:
  1. Scans the distal intergenic region +24kb from the *HBA2* promoter.
  2. Detects de novo creation of a high-affinity GATA1/TAL1 binding motif (`WGATAR`).
  3. Models chromatin opening, H3K27ac deposition, and a +140% erythroid-specific globin transcription boost.
  4. Produces the lineage radar chart highlighting hematopoietic sensitivity.

#### Prompt 4: Neutral Baseline Control Verification
```text
Run an analysis on chr7:5529776 C>T in ACTB in HepG2 cells to confirm its neutral regulatory status and generate the baseline visual report.
```

- **Execution Flow**:
  1. Analyzes the synonymous exonic variant (p.Gly120=) in *ACTB*.
  2. Verifies $\Delta\Psi = 0.00$ and concordant baseline signals across all 11 modalities.
  3. Classifies the variant as Tier 5 (Benign / Neutral).

#### Prompt 5: Analyzing a User-Uploaded Data File
```text
I have attached a JSON file containing AlphaGenome variant prediction metrics (examples/sample_variant_upload.json). Please process the splicing and epigenomic shifts in this file, synthesize the causal molecular mechanism, and compile the interactive UI dashboard artifact.
```

- **Execution Flow**:
  1. Ingests the uploaded file (`upload_HBB_cryptic_pseudoexon`).
  2. Quantifies the cryptic splice donor activation and +128bp pseudo-exon inclusion in *HBB*.
  3. Compiles the interactive dashboard populated with the user's specific data.

#### Prompt 6: Multi-Case Benchmark Suite Execution
```text
Run the AlphaGenome visualization skill across the four synthetic benchmark test cases and compile the interactive dashboard workbench with case switcher capabilities.
```

---

### Interacting with the Generated Dashboard Artifact

When the agent finishes running, click the generated link (`ui/alphagenome_dashboard.html`) to open the interactive workbench:

1. **3D DNA & Chromatin Visualizer**: Click and drag to rotate the 3D model 360 degrees. Click "State: REF / ALT" to observe the transcription factor protein bind or dissociate.
2. **Synchronized Multi-Track Browser**: Hover over the stacked signals (RNA-seq, DNase-seq, H3K27ac, H3K4me3) to view the coordinate readout. Use the zoom slider to focus on high-resolution regions.
3. **Sashimi Splicing Studio**: Hover over junction arcs to inspect read counts ($k$), canonical junctions (blue), and aberrant skipping junctions (red).
4. **Tissue Sensitivity Radar**: Compare baseline and mutant values across 6 biological lineages.
5. **In-Silico Mutagenesis (ISM) Studio**: Inspect the 40bp SeqLogo, substitution matrix, and JASPAR motif match cards.
6. **Load JSON Button**: Click the "Load JSON" button in the top bar to load another analysis file directly into the visual interface at any time.

---

## 4. How to Run the Code Directly via CLI and Python

All scripts in the repository can be executed directly in a terminal or incorporated into automated computational pipelines.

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

### Command-Line Script Execution Examples

#### 1. Gene and Transcript Lookup (`lookup_gene_info.py`)
Resolves gene symbols or genomic coordinates to Ensembl transcript IDs, strands, and exon boundaries.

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
Calculates Percent Spliced In ($\Psi$), evaluates canonical donor/acceptor loss, exon skipping, and NMD risk.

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
Compiles variant analysis JSON into the standalone HTML5/Canvas/WebGL dashboard.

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

### Complete Python Pipeline Integration Example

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

## 5. Synthetic Benchmark Scenarios (100% In-Silico, Zero PHI)

To enable self-contained testing and offline demonstration without access to external API credentials or protected health information, four standardized synthetic benchmark cases are provided in `tests/synthetic_benchmarks.json`:

| Case Identifier | Variant ID | Target Gene | Biosample | Primary Consequence |
| :--- | :--- | :--- | :--- | :--- |
| `syn_COL6A2_skip` | `chr21:46126238:G>C` | *COL6A2* | Skeletal Muscle (`UBERON:0001134`) | Canonical splice donor loss, 100% Exon 3 skipping ($\Delta\Psi = -0.960$), -65% transcript loss via NMD. |
| `syn_TP53_promoter` | `chr17:7675148:G>A` | *TP53* | Liver / Hepatocyte (`UBERON:0002107`) | Promoter core disruption (-85bp from TSS), CTCF/SP1 motif ablation, -88% DNase collapse, -85% RNA drop. |
| `syn_HBA2_enhancer` | `chr16:223500:T>G` | *HBA2* | Erythroblasts / K562 (`CL:0000765`) | De novo GATA1/TAL1 enhancer creation (+24kb), chromatin opening, +140% erythroid globin boost. |
| `syn_ACTB_control` | `chr7:5529776:C>T` | *ACTB* | Ubiquitous / HepG2 (`EFO:0001187`) | Exonic synonymous variant (p.Gly120=), concordant baseline across all 11 modalities ($\Delta\Psi = 0.00$). |

---

## 6. Rich Interactive UI Dashboard Architecture

The generated interactive dashboard (`ui/alphagenome_dashboard.html`) is structured into six synchronized visual panels:

- **Header & Variant Identity Card**: Displays HGVS nomenclature, dbSNP synthetic rsID, functional classification pill, quick findings tags, dynamic active variant indicator, "Load JSON" button, and an animated regulatory severity speedometer gauge (0 to 100%).
- **Panel 1: 3D Chromatin & DNA Conformation Visualizer**: WebGL/Canvas 3D double helix with 360-degree mouse orbit, zoom, auto-spin, and dynamic Ref vs. Alt state morphing (demonstrating TF binding in wildtype vs. dissociation and mutant base pulsing in mutant).
- **Panel 2: Tissue Sensitivity Radar & Discovery Grid**: Multi-lineage sensitivity spider chart (comparing Musculoskeletal, Cardiovascular, Epithelial, Hepatic, Neural, and Hematopoietic lineages) paired with a real-time filterable discovery data table.
- **Panel 3: Synchronized Multi-Track Epigenomic Browser**: Stacked tracks for Gene Model, RNA-seq (Ref Cyan vs. Alt Orange overlay), DNase accessibility, H3K27ac, and H3K4me3 with continuous cursor crosshair coordinate tracking and zoom slider.
- **Panel 4: Interactive Sashimi Splicing Studio**: Renders RNA-seq splice junctions with Bezier arcs whose line thickness is proportional to junction read abundance ($k$). Canonical reference junctions appear in blue, while aberrant skipping junctions appear in neon coral with calculated $\Delta\Psi$ badges.
- **Panel 5: In-Silico Mutagenesis (ISM) & TF Motif Studio**: Interactive 40bp SeqLogo, single-nucleotide 4x4 substitution perturbation matrix, and JASPAR motif disruption/creation cards.
- **Panel 6: Molecular Mechanism Causal Flow & Raw JSON Inspector**: Step-by-step biological cascade diagram from variant locus to clinical outcome, plus a slide-over raw JSON data viewer with a Copy-to-Clipboard function.

---

## 7. Automated Testing

Run the automated test suite to verify all Python modules, parsing routines, and dashboard generation:

```bash
python3 tests/test_scripts.py
```

Expected output:
```text
......
----------------------------------------------------------------------
Ran 6 tests in 1.958s

OK
```

---

## 8. Data Privacy and PHI Compliance

All data files, benchmark scenarios, coordinates, and rsIDs in this repository are **100% synthetic in-silico constructs**. They contain no real patient data, protected health information (PHI), or identifiable human subjects data.
