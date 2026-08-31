# AlphaGenome API & Data Model Reference

This reference document defines the technical schema, genomic modalities, coordinate conventions, and data structures utilized by the AlphaGenome Variant Visualization skill.

---

## 1. Supported Modalities and Prediction Outputs

AlphaGenome evaluates genomic sequence windows and predicts regulatory signal intensities across 11 primary molecular modalities:

| Modality Identifier | Description | Measurement Unit | Biological Relevance |
| :--- | :--- | :--- | :--- |
| `RNA_SEQ` | Steady-state transcript abundance | RPKM / TPM | Total gene expression level |
| `DNASE_SEQ` | Chromatin accessibility | Normalized Read Density | Open regulatory regions, enhancers, promoters |
| `CHIP_H3K27AC` | Histone 3 Lysine 27 Acetylation | Signal fold-over-control | Active enhancers and active promoters |
| `CHIP_H3K4ME3` | Histone 3 Lysine 4 Trimethylation | Signal fold-over-control | Active core transcription start sites (TSS) |
| `CHIP_CTCF` | CCCTC-binding factor occupancy | Read Density | Chromatin loop anchors and insulation boundaries |
| `CHIP_TF` | Specific Transcription Factor binding | Log-odds affinity / Density | Direct sequence-specific TF recruitment |
| `SPLICE_SITE_USAGE` | Splice donor and acceptor recognition | Splice site probability score | 5' and 3' splice site fidelity |
| `SPLICE_JUNCTIONS` | Junction spanning read abundance ($k$) | Read count / abundance estimate | Exon skipping, cryptic junction activation |
| `CAGE` | Cap Analysis of Gene Expression | Tag density per million | 5' transcription initiation quantification |
| `PRO_CAP` | Precision Run-On CAGE | Nascent transcription rate | Active Pol II initiation dynamics |
| `PRO_SEQ` | Precision Run-On Sequencing | Nascent elongation density | Active transcription elongation rate |

---

## 2. Genomic Coordinate Conventions

All variant coordinates and interval queries follow standard human genome assemblies:

- **Reference Genome Assembly**: Default GRCh38 / hg38.
- **Coordinate Indexing**:
  - Genomic sequence intervals and tracks use 1-based inclusive genomic coordinates for visualization and GTF alignment.
  - Splicing donor and acceptor positions are designated by their exact 1-based exon-intron junction coordinate.
  - In-silico mutagenesis sequence windows use 0-based relative indexing within the analyzed subsequence window (typically 40bp to 100bp).
- **Strand Orientation**:
  - Predictions for genes on the forward strand (`+`) and reverse strand (`-`) are aligned to genome coordinate order.

---

## 3. Differential Scoring and Statistical Metrics

AlphaGenome computes differential perturbation metrics comparing Reference (Wildtype) and Alternative (Mutant) alleles.

### 3.1 Raw Delta Score
The arithmetic difference in signal intensity or log-fold change:
$$\Delta_{\text{raw}} = \text{Signal}_{\text{Alt}} - \text{Signal}_{\text{Ref}}$$

### 3.2 Quantile Impact Score
The quantile rank of the variant effect compared against a background distribution of genome-wide variants:
$$\text{Quantile} \in [0.0, 1.0]$$
- **High Impact Threshold**: $|\text{Quantile}| \ge 0.995$ flags the top 0.5% most severe perturbations in the screened biosample.
- **Moderate Impact Threshold**: $0.95 \le |\text{Quantile}| < 0.995$.
- **Neutral / Baseline**: $|\text{Quantile}| < 0.90$.

### 3.3 Percent Spliced In (PSI / $\Psi$) and Delta PSI ($\Delta\Psi$)
$$\Psi_{\text{Ref}} = \frac{\sum k_{\text{Canonical, Ref}}}{\sum k_{\text{Canonical, Ref}} + \sum k_{\text{Aberrant, Ref}}}$$

$$\Psi_{\text{Alt}} = \frac{\sum k_{\text{Canonical, Alt}}}{\sum k_{\text{Canonical, Alt}} + \sum k_{\text{Aberrant, Alt}}}$$

$$\Delta\Psi = \Psi_{\text{Alt}} - \Psi_{\text{Ref}}$$

---

## 4. Input and Output JSON Schema

### 4.1 Variant Input Object
```json
{
  "case_id": "syn_COL6A2_skip",
  "variant_id": "chr21:46126238:G>C",
  "chromosome": "chr21",
  "position": 46126238,
  "ref": "G",
  "alt": "C",
  "gene_symbol": "COL6A2",
  "target_biosample": "Skeletal Muscle",
  "ontology_curie": "UBERON:0001134"
}
```

### 4.2 Splicing Analysis Object
```json
{
  "gene": "COL6A2",
  "psi_ref": 0.98,
  "psi_alt": 0.02,
  "delta_psi": -0.96,
  "canonical_junctions": [
    {
      "name": "Exon 2 -> Exon 3",
      "donor": 46125950,
      "acceptor": 46126120,
      "k_ref": 140.2,
      "k_alt": 3.5,
      "delta": -136.7
    }
  ],
  "aberrant_junctions": [
    {
      "name": "Exon 2 -> Exon 4 (Skipping)",
      "donor": 46125950,
      "acceptor": 46127800,
      "k_ref": 1.2,
      "k_alt": 138.9,
      "delta": 137.7,
      "type": "Exon Skipping"
    }
  ]
}
```

### 4.3 In-Silico Mutagenesis (ISM) Object
```json
{
  "window_start": 46126218,
  "window_end": 46126258,
  "ref_sequence": "CAGCCCTGTCCTCTTAGGGTAAGTGCCCTGGAGCCCAGTG",
  "position_in_window": 18,
  "ref_base": "G",
  "alt_base": "C",
  "substitution_scores": {
    "A": -0.85,
    "C": -0.98,
    "G": 0.00,
    "T": -0.91
  },
  "motifs_disrupted": [
    {
      "name": "5' Splice Donor Consensus (MAG|GTRAGT)",
      "jaspar_id": "SD_U1_01",
      "ref_score": 12.8,
      "alt_score": 1.1,
      "delta": -11.7,
      "strand": "+"
    }
  ]
}
```
