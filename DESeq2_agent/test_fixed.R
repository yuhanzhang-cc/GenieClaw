library(DESeq2)
library(jsonlite)

# Read data - input is log2(count+1) transformed
counts_log <- read.csv("/home/cxsy2/.openclaw/workspace/DESeq2_agent/data/raw/TCGA-LIHC.star_counts.tsv", row.names=1, check.names=FALSE, sep="\t")
metadata <- read.csv("/home/cxsy2/.openclaw/workspace/DESeq2_agent/data/metadata.csv", row.names=1, check.names=FALSE, sep=",")

# Ensure sample order matches
counts_log <- counts_log[, rownames(metadata)]

# Convert log2(count+1) back to count
counts <- round(2^counts_log - 1)
counts[counts < 0] <- 0  # Ensure non-negative

cat("Data dimensions:", dim(counts), "\n")
cat("Sample conditions:\n")
print(table(metadata$condition))

# Create DESeq2 dataset
dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = metadata,
    design = ~ condition
)

# Pre-filtering: keep genes with total count >= 10
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]

cat("After filtering:", nrow(dds), "genes\n")

# Run DESeq2
dds <- DESeq(dds)

# Get results - tumor vs normal
res <- results(dds, contrast=c("condition", "tumor", "normal"))

# Convert to data frame
res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)
rownames(res_df) <- NULL

# Reorder columns
res_df <- res_df[, c("gene_id", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]

# Sort by padj
res_df <- res_df[order(res_df$padj), ]

# Show top 10
cat("\nTop 10 differentially expressed genes:\n")
print(head(res_df[, c("gene_id", "log2FoldChange", "padj")], 10))

# Check if ENSG00000187730.9 is in top genes
top_gene <- res_df$gene_id[1]
cat("\nMost significant gene:", top_gene, "\n")
cat("padj:", res_df$padj[1], "\n")
cat("log2FC:", res_df$log2FoldChange[1], "\n")

# Find ENSG00000187730.9
idx <- which(res_df$gene_id == "ENSG00000187730.9")
if (length(idx) > 0) {
    cat("\nENSG00000187730.9 rank:", idx, "\n")
    cat("padj:", res_df$padj[idx], "\n")
    cat("log2FC:", res_df$log2FoldChange[idx], "\n")
} else {
    cat("\nENSG00000187730.9 not found in results (filtered out)\n")
}

# Save results
outdir <- "/home/cxsy2/.openclaw/workspace/DESeq2_agent/output/TCGA-LIHC_analysis_fixed"
write.csv(res_df, file.path(outdir, "deseq2_results.csv"), row.names=FALSE)
cat("\nResults saved to:", file.path(outdir, "deseq2_results.csv"), "\n")
