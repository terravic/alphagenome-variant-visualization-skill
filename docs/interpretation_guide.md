# AlphaGenome Variant Interpretation Guide

This guide establishes the standardized interpretation framework, numerical cutoffs, and decision criteria for evaluating genetic variants using AlphaGenome predictions.

---

## 1. Classification Framework

Variants analyzed through the AlphaGenome workflow are categorized into five regulatory tiers:

| Regulatory Impact Tier | Quantile Cutoff | Expression Delta ($\Delta\text{log}_2\text{FC}$) | Splicing Delta ($\Delta\Psi$) | Description |
| :--- | :--- | :--- | :--- | :--- |
| **Tier 1: High-Impact Disruption** | $|\text{Quantile}| \ge 0.995$ | $|\Delta| \ge 1.5$ ($>65\%$ shift) | $|\Delta\Psi| \ge 0.50$ | Severe loss of core promoter, critical TF motif, or canonical splice site leading to transcript collapse. |
| **Tier 2: Moderate Disruption** | $0.950 \le |\text{Quantile}| < 0.995$ | $0.5 \le |\Delta| < 1.5$ | $0.15 \le |\Delta\Psi| < 0.50$ | Substantial modulation of enhancer activity, partial splicing shift, or secondary promoter weakening. |
| **Tier 3: Regulatory Gain / De Novo** | $\text{Quantile} \ge 0.990$ (positive) | $\Delta \ge +1.0$ ($>100\%$ gain) | Novel junction $k_{\text{Alt}} \ge 20$ | Creation of de novo TF binding motif (e.g. GATA1, TAL1) or cryptic splice donor/acceptor site. |
| **Tier 4: Low / Uncertain Effect** | $0.800 \le |\text{Quantile}| < 0.950$ | $0.2 \le |\Delta| < 0.5$ | $|\Delta\Psi| < 0.15$ | Minor epigenetic fluctuations without definitive transcript-level perturbation. |
| **Tier 5: Benign / Neutral** | $|\text{Quantile}| < 0.800$ | $|\Delta| < 0.2$ | $|\Delta\Psi| < 0.05$ | Concordant signal between Ref and Alt alleles across all 11 modalities. |

---

## 2. Quantitative Splicing Decision Rules

When evaluating variant impact on RNA splicing:

1. **Canonical Splice Donor / Acceptor Loss**:
   - Invariant $+1/+2$ (GT) or $-1/-2$ (AG) dinucleotide mutations.
   - If canonical junction read count drops by $>90\%$ ($k_{\text{Ref}} \to k_{\text{Alt}} < 5$) and an aberrant skipping junction emerges with $k_{\text{Alt}} \ge 20$, classify as **Exon Skipping**.
2. **Exon Skipping and Reading Frame Consequences**:
   - Calculate length of skipped exon in base pairs:
     - If $\text{Exon Length} \pmod 3 \ne 0$: Splicing causes a **Frameshift Mutation**.
     - If frameshift introduces a premature termination codon (PTC) $>50\text{bp}$ upstream of the final exon junction, trigger **Nonsense-Mediated Decay (NMD)**.
     - If $\text{Exon Length} \pmod 3 = 0$: Splicing results in an **In-Frame Deletion**.
3. **Cryptic Splice Site Activation**:
   - Deep intronic or exonic variants that increase local splice consensus score by $\Delta \ge +3.0$ and produce novel junction reads ($k_{\text{Alt}} \ge 10$) are classified as **Cryptic Splice Activation** or **Pseudo-Exon Inclusion**.

---

## 3. Promoter and Enhancer Epigenomic Interpretation

1. **Core Promoter Disruption**:
   - Variant situated within $-250\text{bp}$ to $+50\text{bp}$ of the annotated Transcription Start Site (TSS).
   - Co-occurrence of DNase-seq accessibility collapse ($>75\%$ reduction) and H3K4me3 signal depletion indicates transcription initiation failure.
2. **Distal Enhancer Modulation**:
   - Variant located in intergenic or intronic non-coding space marked by baseline or de novo H3K27ac peaks.
   - Look for cell-type-specific effects (e.g. erythroid-specific GATA1 gain in K562 vs. hepatic absence).

---

## 4. In-Silico Mutagenesis (ISM) & Motif Disruption

1. **Position Weight Matrix (PWM) Delta**:
   - Score Ref and Alt sequences against JASPAR/HOCOMOCO matrices:
     $$\Delta_{\text{Motif}} = \text{Score}_{\text{Alt}} - \text{Score}_{\text{Ref}}$$
   - $\Delta_{\text{Motif}} \le -4.0$: Significant transcription factor motif ablation.
   - $\Delta_{\text{Motif}} \ge +4.0$: De novo transcription factor motif creation.
2. **Base Importance Profiling**:
   - High information content positions ($>1.5\text{ bits}$) at the mutation site corroborate functional indispensability.
