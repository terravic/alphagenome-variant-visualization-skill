# AlphaGenome Interactive Dashboard User & Developer Guide

This document details the visual components, user interaction patterns, canvas rendering engines, and data integration interfaces of the AlphaGenome Rich UI Dashboard.

---

## 1. Dashboard Architecture

The dashboard is delivered as a standalone, zero-dependency HTML5 application (`ui/alphagenome_dashboard.html`). It operates offline and integrates directly into Antigravity artifacts, Gemini Enterprise App web previews, and standard web browsers.

```
+----------------------------------------------------------------------------------------+
|                        ALPHAGENOME VARIANT VISUALIZATION                               |
+----------------------------------------------------------------------------------------+
| [Header] Variant Identity Card | Pathogenicity Meter | Quick Findings Badge Bar        |
+----------------------------------------+-----------------------------------------------+
| PANEL 1: 3D Chromatin / Loop Model     | PANEL 2: Tissue Sensitivity Radar & Matrix    |
| - 3D Double Helix Orbit Visualizer     | - Multi-lineage Sensitivity Spider Chart      |
| - Ref vs. Alt TF Dissociation State    | - Filterable Discovery Hits Data Grid         |
+----------------------------------------+-----------------------------------------------+
| PANEL 3: Synchronized Multi-Track Epigenomic & Expression Browser                      |
| - Ref (Cyan) vs. Alt (Orange) Overlay & Differential Delta (Gold) View                 |
| - Dynamic Zoom Slider, Pan, and Synchronized Crosshair Coordinate Inspection           |
+----------------------------------------------------------------------------------------+
| PANEL 4: Interactive Sashimi Splicing Studio                                           |
| - Curved Bezier Junction Arcs with line thickness proportional to read abundance (k)   |
| - Exon Skipping vs. Canonical Junctions with Delta PSI quantification                  |
+----------------------------------------------------------------------------------------+
| PANEL 5: In-Silico Mutagenesis (ISM) & TF Motif Disruption Studio                      |
| - Interactive 40bp SeqLogo with base importance and mutant nucleotide callout          |
| - 4x4 Allele Substitution Matrix and Disrupted/Created JASPAR TF Motif Match Cards     |
+----------------------------------------------------------------------------------------+
| PANEL 6: Molecular Mechanism Causal Flow & Raw JSON Data Inspector Drawer             |
| - Step-by-Step Causal Cascade Flow | Slide-over JSON Tree Viewer with Copy Button      |
+----------------------------------------------------------------------------------------+
```

---

## 2. Panel Specifications and Interaction Mechanics

### Header and Identity Card
- **Case Selector Dropdown**: Switch between the four standard synthetic benchmarks (`syn_COL6A2_skip`, `syn_TP53_promoter`, `syn_HBA2_enhancer`, `syn_ACTB_control`) or custom uploaded variant files.
- **Regulatory Severity Meter**: An animated semi-circular speedometer gauge displaying composite perturbation scores from 0 (Benign/Neutral) to 100 (Severe Disruption).
- **Theme Toggle**: Switch between Dark Mode (`#0b0f19`) and Light Mode (`#f1f5f9`).

### Panel 1: 3D Chromatin & DNA Conformation Visualizer
- **Rendering Engine**: Canvas 3D vector projection engine running at 60 frames per second.
- **Controls**:
  - **Mouse Drag**: 360-degree rotation across horizontal and vertical axes.
  - **State Toggle Button**: Morph between **REF State** (transcription factor bound to DNA consensus motif, intact chromatin loop) and **ALT State** (mutant nucleotide highlighted in red, transcription factor dissociating with glowing particle trajectory, destabilized loop).
  - **Auto-Spin**: Toggle continuous rotation on or off.
  - **Reset Button**: Restore default camera perspective.

### Panel 2: Tissue Sensitivity Radar & Discovery Grid
- **Spider / Radar Chart**: Real-time canvas polygon rendering comparing baseline expression across six major lineages (Musculoskeletal, Cardiovascular, Epithelial, Hepatic, Neural, Hematopoietic) against predicted mutant impacts.
- **Discovery Hits Grid**: Real-time filterable data table displaying screened biosamples, modalities, raw delta scores, and quantile flags ($|\text{quantile}| \ge 0.995$). Filter options include All Hits, High Impact Only, Splicing Only, and Chromatin Only.

### Panel 3: Synchronized Multi-Track Epigenomic Browser
- **Stacked Signals**:
  1. Gene Annotation Track: Exon boxes with labels, introns, and variant locus indicator.
  2. RNA-seq Expression Track: Overlay of Ref (Cyan) and Alt (Orange) curves.
  3. DNase-seq Accessibility Track: Chromatin accessibility peaks.
  4. H3K27ac Track: Active enhancer and promoter histone modifications.
  5. H3K4me3 Track: Transcription start site histone modifications.
- **Interactivity**:
  - **Zoom Window Slider**: Adjust visible genomic window from 100% down to 20% high-resolution nucleotide scale.
  - **View Toggle**: Switch between Overlay mode and Differential Delta ($\text{Alt} - \text{Ref}$) mode.
  - **Crosshair Tracking**: Hovering over the tracks dynamically reports the exact genomic coordinate under the mouse cursor.

### Panel 4: Interactive Sashimi Splicing Studio
- **Bezier Junction Arcs**: Arcs connect exon donor and acceptor coordinates. Arc stroke width is dynamically scaled to junction read abundance ($k$).
- **Color Coding**: Reference canonical junctions in blue; aberrant skipping and cryptic junctions in neon coral/red.
- **Metric Badges**: Real-time display of $\Delta\Psi$ and Nonsense-Mediated Decay (NMD) prediction status.

### Panel 5: In-Silico Mutagenesis (ISM) & TF Motif Studio
- **SeqLogo Canvas**: 40bp sequence window with nucleotide color coding (A = Green, C = Blue, G = Amber, T = Red) and highlighted mutant position.
- **4x4 Substitution Table**: Displays predicted perturbation values for all single-base substitutions ($A, C, G, T$) around the variant locus.
- **Motif Disruption Cards**: Displays JASPAR matrix IDs, motif names, reference affinity, mutant affinity, and delta scores.

### Panel 6: Molecular Mechanism Causal Flow & Raw JSON Inspector
- **Causal Flow Diagram**: Numbered sequence tracing the biological path from variant locus through chromatin/splicing disruption to phenotypic outcome.
- **Slide-Over JSON Drawer**: Click "Raw JSON Inspector" in the top bar to inspect the complete structured data payload, copy to clipboard, or verify metrics.

---

## 3. Generating the Dashboard Programmatically

To compile an interactive dashboard from an analysis JSON file or benchmark:

```bash
python3 scripts/generate_dashboard.py \
  --input tests/synthetic_benchmarks.json \
  --case syn_COL6A2_skip \
  --output ui/alphagenome_dashboard.html
```
