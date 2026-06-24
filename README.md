# 🧬 RNA-seq Analysis of SARS-CoV-2 Infection in NHBE Cells

![R](https://img.shields.io/badge/R-DESeq2-blue)
![Bash](https://img.shields.io/badge/Bash-Pipeline-lightgrey)
![Status](https://img.shields.io/badge/status-complete-brightgreen)
![License](https://img.shields.io/badge/license-MIT-yellow)

A complete, end-to-end RNA-seq differential expression pipeline — from raw FASTQ files to functional enrichment — investigating how **SARS-CoV-2 infection** reshapes the transcriptome of **Normal Human Bronchial Epithelial (NHBE) cells**.

📄 **[Full analysis report →](RNAseq_report.md)**

---

## 📌 Project Overview

This project investigates transcriptomic changes in NHBE cells upon SARS-CoV-2 infection using RNA-seq. The goal is to identify **differentially expressed genes (DEGs)** and the **biological pathways** disrupted during infection, using a standard short-read RNA-seq workflow built from open-source tools.

## ❓ Biological Question

> How does SARS-CoV-2 infection alter gene expression and the innate immune response in human bronchial epithelial cells?

## 🧪 Dataset

| Field | Detail |
|---|---|
| Source | [GEO: GSE147507](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147507) |
| Organism | *Homo sapiens* |
| Cell type | Normal Human Bronchial Epithelial (NHBE) cells |
| Conditions | Mock (control) vs. SARS-CoV-2 infected |
| Reference genome | GRCh38 (Gencode v50 basic annotation) |

## 🧬 Experimental Design

Each biological sample was sequenced across 4 technical runs (SRR accessions), which were merged into a single FASTQ file per biological replicate prior to alignment.

| Group | Biological Replicate | GEO Accession | SRA Runs (merged) |
|---|---|---|---|
| Mock (control) | NHBE_Mock_1 | GSM4432378 | SRR11412215–218 |
| Mock (control) | NHBE_Mock_2 | GSM4432379 | SRR11412219–222 |
| Mock (control) | NHBE_Mock_3 | GSM4432380 | SRR11412223–226 |
| SARS-CoV-2 | CoV_1 | GSM4432381 | SRR11412227–230 |
| SARS-CoV-2 | CoV_2 | GSM4432382 | SRR11412231–234 |
| SARS-CoV-2 | CoV_3 | GSM4432383 | SRR11412235–238 |

**Design:** Mock (n = 3) vs. CoV (n = 3), biological replicates.

## ⚙️ Workflow

```
Raw FASTQ (SRA)
   │  SRA Toolkit (prefetch + fasterq-dump)
   ▼
Quality Control ──────────────► FastQC + MultiQC
   │
   ▼
Merge technical replicates → one FASTQ per biological sample
   │
   ▼
Alignment to GRCh38 ──────────► HISAT2
   │
   ▼
Gene-level quantification ────► featureCounts
   │
   ▼
Differential expression ──────► DESeq2 (R)
   │  - low-count filtering (rowSums ≥ 10)
   │  - variance stabilizing transformation (VST)
   │  - significance threshold: padj < 0.05
   ▼
Functional enrichment ────────► clusterProfiler (GO + KEGG)
   │
   ▼
Visualization ─────────────────► ggplot2, pheatmap, EnhancedVolcano
```

| Step | Tool(s) |
|---|---|
| Download | SRA Toolkit |
| Quality control | FastQC, MultiQC |
| Alignment | HISAT2 |
| Quantification | featureCounts |
| Differential expression | DESeq2 (R) |
| Functional enrichment | clusterProfiler (GO, KEGG) |
| Visualization | ggplot2, pheatmap, EnhancedVolcano |

## 📊 Key Results

- **454** significant DEGs (padj < 0.05): **129 upregulated**, **325 downregulated**
- PCA shows clear, consistent separation between Mock and CoV-infected groups
- Downregulated genes are strongly enriched for **antiviral interferon signaling** (IFIT, OAS, MX families) and **innate immune / inflammatory pathways** (NF-κB, TNF, IL-17, Toll-like and NOD-like receptor signaling)
- Upregulated genes show weak, limited enrichment (epithelial differentiation / developmental terms), with no significant KEGG pathways

**Interpretation:** the transcriptional response is dominated by **suppression of antiviral interferon signaling**, a pattern consistent with reported SARS-CoV-2 immune evasion strategies — rather than a strong, balanced activation of host defense.

See **[RNAseq_report.md](RNAseq_report.md)** for the full write-up, and `results/Figures/` for PCA, volcano, MA, heatmap, and enrichment dot plots.

## 📁 Repository Structure

```
RNAseq_Project/
├── data/                    # raw, merged, and trimmed FASTQ files (not tracked — see .gitignore)
├── reference/                # GRCh38 genome, annotation, HISAT2 index (not tracked)
├── scripts/
│   ├── bash_scripts/         # download → QC → merge → align → quantify
│   └── R_scripts/            # count matrix prep → DESeq2 → annotation → enrichment
├── results/
│   ├── qc/                   # FastQC + MultiQC reports
│   ├── alignment/             # sorted, indexed BAM files
│   ├── counts/                 # featureCounts gene-level count matrix
│   ├── deg/                    # DESeq2 DEG tables (sig./up/down, annotated)
│   ├── enrichment/             # GO/KEGG enrichment tables
│   └── Figures/                # PCA, volcano, MA, heatmap, enrichment dot plots
├── metadata/samplesheet.csv
├── logs/                     # per-step pipeline logs
├── RNAseq_report.md
├── requirements.txt
└── README.md
```

> **Note:** Raw FASTQ files, the reference genome/index, and BAM files are excluded from version control (see `.gitignore`) due to size. Only scripts, results tables, figures, logs, and reports are tracked.

## 🚀 Reproducing the Analysis

```bash
# 1. Download and prepare raw reads
bash scripts/bash_scripts/01_Download.sh

# 2. Quality control
bash scripts/bash_scripts/02_fastqc.sh
bash scripts/bash_scripts/mutliqc.sh

# 3. Merge technical replicates
bash scripts/bash_scripts/03_merge.sh

# 4. Genome Indexing 
hisat2-build \
  reference/genome/GRCh38_full_analysis_set_plus_decoy_hla.fa \
  reference/index/grch38_index \
  > logs/hisat2_index.log 2>&1

# 5. Align to GRCh38
bash scripts/bash_scripts/04_alignment.sh

# 6. Generate gene-level counts
bash scripts/bash_scripts/05_feature_counts.sh

# 7. Differential expression & functional enrichment (R)
Rscript scripts/R_scripts/01_Prepare_count_matrix.R
Rscript scripts/R_scripts/02_deg_analysis.R
Rscript scripts/R_scripts/03_annotation.R
Rscript scripts/R_scripts/04_enrichment.R
```

Required R packages are listed in `requirements.txt`.

## 🛠 Tools & Technologies

- **FASTQ retrieval:** SRA Toolkit
- **QC:** FastQC, MultiQC
- **Alignment:** HISAT2
- **Quantification:** featureCounts
- **Differential expression:** DESeq2 (R)
- **Functional analysis:** clusterProfiler (GO, KEGG)
- **Visualization:** ggplot2, pheatmap, EnhancedVolcano

## 🧾 Conclusion

SARS-CoV-2 infection in NHBE cells is associated with altered innate immune signaling, marked by reduced expression of interferon-stimulated genes and antiviral pathways, alongside altered cytokine/inflammatory signaling. This is consistent with immune evasion strategies described for SARS-CoV-2 and related viruses. Full discussion in [RNAseq_report.md](RNAseq_report.md).

## 📚 Data Source / Citation

Blanco-Melo D, et al. *Imbalanced Host Response to SARS-CoV-2 Drives Development of COVID-19.* Cell, 2020. GEO accession: [GSE147507](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147507).

## 📄 License

This project is licensed under the MIT License — see [LICENSE](LICENSE) for details.

---
*Author: Pratyush — feel free to open an issue or reach out with questions/suggestions.*
