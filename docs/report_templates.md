# AlphaGenome Variant Interpretation Report Templates

This document provides standardized Markdown report templates for communicating variant findings in research and clinical discovery environments.

---

## 1. Comprehensive Molecular Variant Report Template

```markdown
# AlphaGenome Variant Interpretation Report: [VARIANT_ID]

## Executive Summary
- **Variant Identification**: `[CHROMOSOME]:[POSITION]:[REF]>[ALT]` ([RS_ID])
- **HGVS Nomenclature**: `[HGVS_EXPRESSION]`
- **Target Gene / Transcript**: **[GENE_SYMBOL]** ([GENE_ID] / [TRANSCRIPT_ID], Strand [STRAND])
- **Primary Biosample**: [BIOSAMPLE_NAME] ([ONTOLOGY_CURIE])
- **Regulatory Impact Classification**: **[TIER_CLASSIFICATION]** (Severity Score: [SCORE] / 100)

---

## Primary Molecular Findings
1. **Epigenomic Perturbation**: [DESCRIPTION OF DNASE / H3K27AC / H3K4ME3 SHIFTS]
2. **Transcriptomic Impact**: [PREDICTED EXPRESSION DELTA AND RPKM VALUES]
3. **Splicing Dynamics**: [DELTA PSI, CANONICAL VS NOVEL JUNCTIONS, NMD PREDICTION]
4. **Transcription Factor Disruption**: [JASPAR MOTIF ABLATION / CREATION DELTAS]

---

## Quantitative Evidence Summary

| Modality | Biosample | Ref Baseline | Alt Predicted | Delta Score | Quantile Score | Impact Flag |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| RNA-seq | [BIOSAMPLE] | [VAL] RPKM | [VAL] RPKM | [VAL] | [VAL] | [FLAG] |
| DNase-seq | [BIOSAMPLE] | [VAL] | [VAL] | [VAL] | [VAL] | [FLAG] |
| H3K27ac | [BIOSAMPLE] | [VAL] | [VAL] | [VAL] | [VAL] | [FLAG] |
| H3K4me3 | [BIOSAMPLE] | [VAL] | [VAL] | [VAL] | [VAL] | [FLAG] |
| Splicing | [BIOSAMPLE] | Psi=[VAL] | Psi=[VAL] | [VAL] | [VAL] | [FLAG] |

---

## Proposed Causal Mechanism
```
[STEP 1: Variant Locus] -> [STEP 2: Motif / Splice Disruption] -> [STEP 3: Chromatin Closure / Exon Skip] -> [STEP 4: Expression Loss] -> [STEP 5: Phenotypic Outcome]
```

---

## Interactive UI Dashboard Artifact
The interactive visual workbench for this variant is available in the artifact:
`[PATH_TO_HTML_DASHBOARD]`
```

---

## 2. Concise Discovery Triage Template

```markdown
### Variant Triage Summary: [VARIANT_ID] ([GENE_SYMBOL])
- **Classification**: [TIER_CLASSIFICATION] (Regulatory Severity: [SCORE]%)
- **Mechanism**: [CONCISE ONE-LINE SUMMARY OF MOLECULAR CAUSALITY]
- **Key Affected Lineages**: [LIST PRIMARY CELL TYPES OR TISSUES]
- **Recommended Follow-up**: [EXPERIMENTAL VALIDATION RECOMMENDATION]
```
