# AlphaGenome Interactive Dashboard User & Developer Guide

This document details the visual components, user interaction patterns, vector graphics engines, and data integration interfaces of the AlphaGenome Rich UI Dashboard.

---

## 1. Dashboard Architecture

The dashboard is delivered as a standalone, zero-dependency HTML5 application (`ui/alphagenome_dashboard.html`). It operates offline and integrates directly into web browsers and standard artifact viewers.

```text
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
| - Curved Bezier Junction Arcs with Arc Height Zoom and Exon Structure Slider           |
| - Splicing Junction Breakdown Table with Dedicated Vertical Scroll Slider              |
+----------------------------------------------------------------------------------------+
| PANEL 5: In-Silico Mutagenesis (ISM) & TF Motif Disruption Studio                      |
| - Interactive 40bp SeqLogo with nucleotide inspection and TF binding footprint spans   |
| - Full 40bp Allele Substitution Matrix and Disrupted/Created JASPAR TF Motif Cards     |
+----------------------------------------------------------------------------------------+
| PANEL 6: Molecular Mechanism Causal Flow & Raw JSON Data Inspector Drawer             |
| - Multi-Stage Causal Cascade with Step-Through Walkthrough and Layer Badges            |
+----------------------------------------------------------------------------------------+
```

---

## 2. Panel Specifications and Interaction Mechanics

### Header and Identity Card
- **Case Selector Dropdown**: Switch between the four standard synthetic benchmarks (`syn_COL6A2_skip`, `syn_TP53_promoter`, `syn_HBA2_enhancer`, `syn_ACTB_control`) or custom uploaded variant files.
- **Regulatory Severity Meter**: An animated semi-circular speedometer gauge displaying composite perturbation scores from 0 (Benign/Neutral) to 100 (Severe Disruption).
- **Theme Selector**: Icon-only segmented control to switch between Light Mode (`#f1f5f9`), Dark Mode (`#0b0f19`), and System preference (`prefers-color-scheme`).
- **Load JSON Button**: Opens custom local JSON analysis files directly into the active workbench.

### Panel 1: 3D Chromatin & DNA Conformation Visualizer
- **Rendering Engine**: 3D vector projection engine running at 60 frames per second.
- **Controls**:
  - **Mouse Drag**: 360-degree rotation across horizontal and vertical axes.
  - **State Toggle Button**: Morph between **REF State** (transcription factor bound to DNA consensus motif, intact chromatin loop) and **ALT State** (mutant nucleotide highlighted in red, transcription factor dissociating with glowing particle trajectory, destabilized loop).
  - **Zoom In / Zoom Out / Reset Buttons**: Dedicated zoom buttons (`+`, `-`, `Reset`) and mouse wheel zoom.
  - **Auto-Spin**: Toggle continuous rotation on or off.

### Panel 2: Tissue Sensitivity Radar & Discovery Grid
- **Spider / Radar Chart**: Real-time vector polygon rendering comparing baseline expression across six major lineages (Musculoskeletal, Cardiovascular, Epithelial, Hepatic, Neural, Hematopoietic) against predicted mutant impacts.
- **Discovery Hits Grid**: Real-time filterable data table displaying screened biosamples, modalities, raw delta scores, and quantile flags ($|\text{quantile}| \ge 0.995$). Filter options include All Hits, High Impact Only, Splicing Only, and Chromatin Only.

### Panel 3: Synchronized Multi-Track Epigenomic Browser
- **Stacked Signals**:
  1. Gene Annotation Track: Exon boxes with labels, introns, and variant locus indicator.
  2. RNA-seq Expression Track: Overlay of Ref (Cyan) and Alt (Orange) curves.
  3. DNase-seq Accessibility Track: Chromatin accessibility peaks.
  4. H3K27ac Track: Active enhancer and promoter histone modifications.
  5. H3K4me3 Track: Transcription start site histone modifications.
- **Interactivity**:
  - **Track Zoom Slider**: Adjust visible genomic window from 20% to 100% of the loaded coordinate span.
  - **Vertical Track Navigation**: Scroll smoothly through all five tracks using the right-side vertical slider.
  - **View Toggle**: Switch between Overlay mode and Differential Delta ($\text{Alt} - \text{Ref}$) mode.
  - **Crosshair Tracking**: Hovering over the tracks dynamically reports the exact genomic coordinate under the mouse cursor.

### Panel 4: Interactive Sashimi Splicing Studio
- **Dual Independent Sliders**:
  - **Arc Height Zoom & Graphics Slider**: Adjust Bezier arc heights (40% to 180%) and scroll vertically across the Sashimi arc plot.
  - **Junction Breakdown Table Slider**: Scroll vertically through reference read counts ($k_\text{ref}$), mutant read counts ($k_\text{alt}$), and net shifts ($\Delta k$).
- **Color Coding**: Reference canonical junctions in blue; aberrant skipping and cryptic junctions in neon coral/red.
- **Metric Badges**: Real-time display of $\Delta\Psi$ and Nonsense-Mediated Decay (NMD) prediction status.

### Panel 5: In-Silico Mutagenesis (ISM) & TF Motif Studio
- **40bp Interactive Sequence Strip**: Click any base to inspect offset, reference nucleotide, and distance from mutation.
- **TF Motif Cards**: Click any motif card to project its exact binding footprint span across the 40bp sequence strip.
- **Full 40bp Substitution Matrix**: Displays perturbation values for all single-base substitutions ($A, C, G, T$) across the entire 40bp context, with automatic scrolling to selected positions.

### Panel 6: Molecular Mechanism Causal Cascade & Raw JSON Inspector
- **Causal Flow Diagram**: Numbered sequence tracing the biological path across 5 layers: DNA Sequence $\to$ TF Binding $\to$ Epigenetics $\to$ Splicing $\to$ Clinical Phenotype.
- **Step Through Cascade Walkthrough**: Step through each stage sequentially with automatic scrolling and panel cross-referencing.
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
