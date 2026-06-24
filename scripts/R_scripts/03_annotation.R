#########################################################

# Annotate DEGs with Gene Symbols

#########################################################

# Load required packages

if (!requireNamespace("AnnotationDbi", quietly = TRUE))
  BiocManager::install("AnnotationDbi")

if (!requireNamespace("org.Hs.eg.db", quietly = TRUE))
  BiocManager::install("org.Hs.eg.db")

library(AnnotationDbi)
library(org.Hs.eg.db)

#########################################################

# 1. Annotate ALL significant DEGs

#########################################################

total_deg <- read.csv(
  "significant_DEGs.csv",
  row.names = 1
)

gene_ids <- sub("\\..*", "", rownames(total_deg))

gene_symbols <- mapIds(
  org.Hs.eg.db,
  keys = gene_ids,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

total_deg$GeneSymbol <- gene_symbols

write.csv(
  total_deg,
  "significant_DEGs_annotated.csv"
)

#########################################################

# 2. Annotate UPREGULATED DEGs

#########################################################

up_deg <- read.csv(
  "upregulated_DEGs.csv",
  row.names = 1
)

gene_ids_up <- sub("\\..*", "", rownames(up_deg))

gene_symbols_up <- mapIds(
  org.Hs.eg.db,
  keys = gene_ids_up,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

up_deg$GeneSymbol <- gene_symbols_up

write.csv(
  up_deg,
  "upregulated_DEGs_annotated.csv"
)

#########################################################

# 3. Annotate DOWNREGULATED DEGs

#########################################################

down_deg <- read.csv(
  "downregulated_DEGs.csv",
  row.names = 1
)

gene_ids_down <- sub("\\..*", "", rownames(down_deg))

gene_symbols_down <- mapIds(
  org.Hs.eg.db,
  keys = gene_ids_down,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

down_deg$GeneSymbol <- gene_symbols_down

write.csv(
  down_deg,
  "downregulated_DEGs_annotated.csv"
)

#########################################################

# Quick check

#########################################################

head(
  total_deg[
    order(total_deg$padj),
    c("GeneSymbol","log2FoldChange","padj")
  ],
  10
)

head(
  up_deg[
    order(up_deg$padj),
    c("GeneSymbol","log2FoldChange","padj")
  ],
  10
)

head(
  down_deg[
    order(down_deg$padj),
    c("GeneSymbol","log2FoldChange","padj")
  ],
  10
)

#Genes with the highest positive log2 fold change
head(
  up_deg[
    order(-up_deg$log2FoldChange),
    c("GeneSymbol","log2FoldChange","padj")
  ],
  20
)


#Check interferon/antiviral response genes
total_deg[
  grepl(
    "IFIT|ISG|OAS|MX|IFI|RSAD",
    total_deg$GeneSymbol
  ),
  c("GeneSymbol","log2FoldChange","padj")
]
