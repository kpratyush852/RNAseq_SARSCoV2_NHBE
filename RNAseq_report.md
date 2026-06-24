# RNA-seq Differential Expression Analysis
### Host Transcriptional Response of NHBE Cells to SARS-CoV-2 Infection

---

## 1. Objective

To characterize the host transcriptional response of Normal Human Bronchial Epithelial (NHBE) cells infected with SARS-CoV-2, relative to mock-treated controls, using RNA-seq.

---

## 2. Dataset

- **Source:** GEO [GSE147507](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147507)
- **Organism:** *Homo sapiens*
- **Design:** Mock (n = 3) vs. SARS-CoV-2 infected (n = 3), biological replicates, each derived from 4 merged technical SRA runs

---

## 3. Methods

| Step | Tool | Notes |
|---|---|---|
| Download | SRA Toolkit | `prefetch` + `fasterq-dump` |
| Quality control | FastQC + MultiQC | per-run and aggregated reports |
| Merging | — | technical replicates merged into one FASTQ per biological sample |
| Genome indexing | HISAT-build | GRCh38 reference genome indexed before alignment |
| Alignment | HISAT2 | reference: GRCh38 full analysis set |
| Quantification | featureCounts | gene-level, Gencode v50 basic annotation |
| Filtering | — | genes with rowSums(counts) < 10 removed |
| Differential expression | DESeq2 (R) | Wald test, default normalization |
| Transformation | VST | used for PCA and heatmap visualization |
| Significance threshold | — | padj < 0.05 |
| Functional enrichment | clusterProfiler | GO Biological Process + KEGG |

---

## 4. Exploratory Analysis

- Principal Component Analysis (PCA) on VST-transformed counts shows **clear separation** between Mock and SARS-CoV-2-infected samples along PC1.
- Biological replicates cluster tightly within their respective groups, indicating low technical variability and good data quality.
- See `results/Figures/pca_plot.png`.

---

## 5. Differential Expression Results

| Category | Count |
|---|---|
| Total significant DEGs (padj < 0.05) | **454** |
| Upregulated | 129 |
| Downregulated | 325 |

Visualization:
- **Volcano plot** (`results/Figures/Volcano_plot.png`) — global view of fold-change vs. significance
- **MA plot** (`results/Figures/MA_plot.png`) — mean expression vs. log-fold-change
- **Top 50 DEG heatmap** (`results/Figures/Top50_DEG_heatmap.png`) — sample-level clustering of the most significant genes

---

## 6. Functional Enrichment Analysis

### 6.1 Downregulated genes

**GO Biological Process:**
- Response to virus / defense response to virus
- Interferon-stimulated gene activity (IFIT, OAS, MX gene families)
- Chemokine-mediated signaling and leukocyte chemotaxis/migration
- Inflammatory and cytokine-mediated signaling

**KEGG pathways:**
- IL-17 signaling pathway
- TNF signaling pathway
- NF-κB signaling pathway
- Toll-like receptor signaling
- NOD-like receptor signaling
- Cytokine–cytokine receptor interaction

These results indicate that core antiviral and innate immune pathways are present and active in the dataset, but the genes driving them are consistently **downregulated** in infected samples relative to mock — pointing to a suppression of the normal innate immune defense program rather than its absence.

### 6.2 Upregulated genes

GO enrichment of upregulated genes returned a limited set of significant terms, primarily related to **epithelial differentiation and developmental processes**, suggesting a modest activation of cellular restructuring or tissue-repair-related programs.

No significant KEGG pathways were enriched in the upregulated gene set, likely reflecting the smaller gene count and absence of strong pathway-level clustering among upregulated genes.

**Enrichment visualizations:** `results/Figures/GO_BP_downregulated_dotplot.png`, `GO_BP_upregulated_dotplot.png`, `KEGG_downregulated_dotplot.png`, `KEGG_upregulated_dotplot.png`

---

## 7. Key Biological Insight

- Strong alteration of innate immune signaling is observed following SARS-CoV-2 infection.
- Multiple interferon-stimulated genes (IFIT, OAS, MX families) are downregulated rather than induced, despite their canonical role as the first line of antiviral defense.
- Several inflammatory signaling pathways (TNF, NF-κB, IL-17) remain transcriptionally represented, but the overall picture is one of **imbalance**: suppressed interferon signaling alongside persistent inflammatory signaling.
- This pattern — blunted interferon response paired with active inflammatory signaling — mirrors the "imbalanced host response" model described for SARS-CoV-2 and is consistent with proposed viral immune evasion mechanisms.

---

## 8. Conclusion

SARS-CoV-2 infection in NHBE cells is associated with an **imbalanced innate immune response**, characterized by:

- Downregulation of interferon-stimulated genes
- Suppression of antiviral signaling pathways
- Altered cytokine and chemokine-mediated immune signaling
- Modest activation of epithelial differentiation/repair-associated genes

Taken together, these results support a model in which SARS-CoV-2 dampens or interferes with host antiviral defenses in bronchial epithelial cells — a transcriptional signature consistent with immune evasion strategies reported for this and related viruses, and one that may contribute to the dysregulated inflammatory pathology seen in COVID-19.

---

## 9. Limitations

- Small sample size (n = 3 per group), typical of cell-line infection experiments but limiting statistical power for subtle effects.
- Single time point — the dataset does not capture the temporal dynamics of the immune response.
- Findings are based on an *in vitro* bronchial epithelial cell line and may not fully recapitulate *in vivo* tissue-level or systemic immune responses.

---

## 10. References

Blanco-Melo D, Nilsson-Payant BE, Liu WC, et al. *Imbalanced Host Response to SARS-CoV-2 Drives Development of COVID-19.* **Cell**. 2020;181(5):1036-1045.e9. GEO: [GSE147507](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147507)
