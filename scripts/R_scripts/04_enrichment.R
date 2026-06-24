#########################################################

# GO and KEGG Enrichment Analysis

# Upregulated and Downregulated DEGs Separately

#########################################################

# Install packages if needed

if (!requireNamespace("clusterProfiler", quietly = TRUE))
  BiocManager::install("clusterProfiler")

if (!requireNamespace("enrichplot", quietly = TRUE))
  BiocManager::install("enrichplot")
# 
if (!requireNamespace("org.Hs.eg.db", quietly = TRUE))
  BiocManager::install("org.Hs.eg.db")

library(clusterProfiler)
library(enrichplot)
library(org.Hs.eg.db)

#########################################################

# Read annotated DEG files

#########################################################

up_deg <- read.csv(
  "upregulated_DEGs_annotated.csv",
  row.names = 1
)

down_deg <- read.csv(
  "downregulated_DEGs_annotated.csv",
  row.names = 1
)

#########################################################

# Convert Gene Symbols to Entrez IDs

#########################################################

up_genes <- na.omit(
  unique(up_deg$GeneSymbol)
)

down_genes <- na.omit(
  unique(down_deg$GeneSymbol)
)

up_entrez <- bitr(
  up_genes,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

down_entrez <- bitr(
  down_genes,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

#########################################################

# GO Biological Process Enrichment

#########################################################

go_up <- enrichGO(
  gene = up_entrez$ENTREZID,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)

go_down <- enrichGO(
  gene = down_entrez$ENTREZID,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)

#########################################################

# Save GO Results

#########################################################

write.csv(
  as.data.frame(go_up),
  "../enrichment/GO_BP_upregulated.csv"
)

write.csv(
  as.data.frame(go_down),
  "../enrichment/GO_BP_downregulated.csv"
)

#########################################################

# GO Dotplots

#########################################################

png(
  "../enrichment/GO_BP_upregulated_dotplot.png",
  width = 2000,
  height = 1600,
  res = 200
)

dotplot(
  go_up,
  showCategory = 20
)

dev.off()

png(
  "../enrichment/GO_BP_downregulated_dotplot.png",
  width = 2000,
  height = 1600,
  res = 200
)

dotplot(
  go_down,
  showCategory = 20
)

dev.off()

#########################################################

# KEGG Pathway Enrichment

#########################################################

kegg_up <- enrichKEGG(
  gene = up_entrez$ENTREZID,
  organism = "hsa",
  pvalueCutoff = 0.05
)

kegg_down <- enrichKEGG(
  gene = down_entrez$ENTREZID,
  organism = "hsa",
  pvalueCutoff = 0.05
)

#########################################################

# Save KEGG Results

#########################################################

write.csv(
  as.data.frame(kegg_up),
  "../enrichment/KEGG_upregulated.csv"
)

write.csv(
  as.data.frame(kegg_down),
  "../enrichment/KEGG_downregulated.csv"
)

#########################################################

# KEGG Dotplots

#########################################################

png(
  "../enrichment/KEGG_upregulated_dotplot.png",
  width = 2000,
  height = 1600,
  res = 200
)

dotplot(
  kegg_up,
  showCategory = 20
)

dev.off()

png(
  "../enrichment/KEGG_downregulated_dotplot.png",
  width = 2000,
  height = 1600,
  res = 200
)

dotplot(
  kegg_down,
  showCategory = 20
)

dev.off()

#########################################################

# Preview top pathways

#########################################################

head(as.data.frame(go_up), 20)
head(as.data.frame(go_down), 20)

head(as.data.frame(kegg_up), 20)
head(as.data.frame(kegg_down), 20)
