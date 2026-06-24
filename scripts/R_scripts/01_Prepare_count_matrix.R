#Read featureCounts matrix directly
install.packages("data.table")
library(data.table)

counts <- fread("gene_counts.txt")

#Remove annotation columns
counts_clean <- counts[, 7:ncol(counts)]
rownames(counts_clean) <- counts$Geneid
colnames(counts_clean)

#Rename samples properly
colnames(counts_clean) <- c(
  "NHBE_Mock_1",
  "NHBE_Mock_2",
  "NHBE_Mock_3",
  "CoV_1",
  "CoV_2",
  "CoV_3"
)

counts_clean <- cbind(
  Geneid = counts$Geneid,
  counts_clean
)

head(counts_clean)

#Save final matrix
fwrite(counts_clean, "counts_raw.tsv", sep = "\t")