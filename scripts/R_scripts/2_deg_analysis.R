#########################################################
# RNA-seq Differential Expression Pipeline (DESeq2)
# Project: NHBE Mock vs SARS-CoV-2 infection
#########################################################

# ---------------------------
# 1. Load count matrix
# ---------------------------

count <- read.delim(
  "counts_raw.tsv",
  sep = "\t",
  row.names = 1,
  check.names = FALSE
)

dim(count)
head(count)

# ---------------------------
# 2. Create metadata
# ---------------------------

metadata <- data.frame(
  row.names = colnames(count),
  condition = c(
    "Mock", "Mock", "Mock",
    "CoV", "CoV", "CoV"
  )
)

# Check alignment
all(rownames(metadata) == colnames(count))

# Convert to factor and set reference level
metadata$condition <- factor(
  metadata$condition,
  levels = c("Mock", "CoV")
)

levels(metadata$condition)

# ---------------------------
# 3. Load DESeq2
# ---------------------------

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

if (!requireNamespace("DESeq2", quietly = TRUE))
  BiocManager::install("DESeq2")

library(DESeq2)

# ---------------------------
# 4. Create DESeq2 object
# ---------------------------

dds <- DESeqDataSetFromMatrix(
  countData = count,
  colData = metadata,
  design = ~ condition
)

# ---------------------------
# 5. Filter low-count genes
# ---------------------------

dds <- dds[rowSums(counts(dds)) >= 10, ]

# ---------------------------
# 6. Variance stabilizing transformation (PCA QC)
# ---------------------------

vsd <- vst(dds, blind = TRUE)

plotPCA(vsd, intgroup = "condition")

# ---------------------------
# 7. Differential expression analysis
# ---------------------------

dds <- DESeq(dds)

resultsNames(dds)

res <- results(
  dds,
  contrast = c("condition", "CoV", "Mock")
)

summary(res)

# ---------------------------
# 8. Filter significant DEGs
# ---------------------------

sig_DEG <- res[which(res$padj < 0.05), ]

up_DEG <- sum(sig_DEG$log2FoldChange > 0, na.rm = TRUE)
down_DEG <- sum(sig_DEG$log2FoldChange < 0, na.rm = TRUE)

cat("\nMock vs SARS-CoV-2\n")
cat("Total significant DEGs:", nrow(sig_DEG), "\n")
cat("Upregulated:", up_DEG, "\n")
cat("Downregulated:", down_DEG, "\n")

# ---------------------------
# 9. Save DEG tables
# ---------------------------

dir.create("../deg", showWarnings = FALSE)

write.csv(sig_DEG, "../deg/significant_DEGs.csv")

write.csv(
  sig_DEG[sig_DEG$log2FoldChange > 0, ],
  "../deg/upregulated_DEGs.csv"
)

write.csv(
  sig_DEG[sig_DEG$log2FoldChange < 0, ],
  "../deg/downregulated_DEGs.csv"
)

# ---------------------------
# 10. MA plot
# ---------------------------

png(
  "../deg/MA_plot.png",
  width = 1800,
  height = 1200,
  res = 200
)

plotMA(res, ylim = c(-5, 5))

dev.off()

# ---------------------------
# 11. Volcano plot
# ---------------------------

if (!requireNamespace("EnhancedVolcano", quietly = TRUE))
  BiocManager::install("EnhancedVolcano")

library(EnhancedVolcano)

png(
  "../deg/Volcano_plot.png",
  width = 2000,
  height = 1600,
  res = 200
)

EnhancedVolcano(
  res,
  lab = rownames(res),
  x = "log2FoldChange",
  y = "padj",
  pCutoff = 0.05,
  FCcutoff = 1,
  title = "SARS-CoV-2 vs Mock"
)

dev.off()

# ---------------------------
# 12. Heatmap (Top 50 DEGs)
# ---------------------------

if (!requireNamespace("pheatmap", quietly = TRUE))
  install.packages("pheatmap")

library(pheatmap)

top50 <- rownames(
  sig_DEG[order(sig_DEG$padj), ][1:50, ]
)

mat <- assay(vsd)[top50, ]

# Z-score scaling per gene
mat <- t(scale(t(mat)))

pheatmap(
  mat,
  annotation_col = metadata,
  show_rownames = TRUE,
  fontsize_row = 6,
  filename = "../deg/Top50_DEG_heatmap.png",
  width = 10,
  height = 10
)

