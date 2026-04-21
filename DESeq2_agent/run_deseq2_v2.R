library(DESeq2)
library(jsonlite)

# Read data - input is log2(count+1) transformed
counts_log <- read.csv("/home/cxsy2/.openclaw/workspace/DESeq2_agent/data/raw/TCGA-LIHC.star_counts.tsv", row.names=1, check.names=FALSE, sep="\t")
metadata <- read.csv("/home/cxsy2/.openclaw/workspace/DESeq2_agent/data/metadata.csv", row.names=1, check.names=FALSE, sep=",")

# Ensure sample order matches
counts_log <- counts_log[, rownames(metadata)]

cat("Data dimensions:", dim(counts_log), "\n")
cat("Sample conditions:\n")
print(table(metadata$condition))

# Convert log2(count+1) back to count
counts <- round(2^counts_log - 1)
counts[counts < 0] <- 0  # Ensure non-negative

cat("\nCount data summary (after conversion):\n")
cat("Range:", range(counts), "\n")
cat("Mean:", mean(as.matrix(counts)), "\n")

# Create DESeq2 dataset
dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = metadata,
    design = ~ condition
)

# Pre-filtering: keep genes with total count >= 10
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]

cat("\nAfter filtering:", nrow(dds), "genes\n")

# Run DESeq2
cat("\nRunning DESeq2...\n")
dds <- DESeq(dds)

# Get results - tumor vs normal
cat("Extracting results...\n")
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
cat("\n=== TOP 10 DIFFERENTIALLY EXPRESSED GENES (v2 - FIXED) ===\n")
print(head(res_df[, c("gene_id", "log2FoldChange", "padj")], 10))

# Check if ENSG00000187730.9 is in top genes
top_gene <- res_df$gene_id[1]
cat("\nMost significant gene:", top_gene, "\n")
cat("padj:", res_df$padj[1], "\n")
cat("log2FC:", res_df$log2FoldChange[1], "\n")

# Find ENSG00000187730.9
idx <- which(res_df$gene_id == "ENSG00000187730.9")
if (length(idx) > 0) {
    cat("\n=== GABRD (ENSG00000187730.9) ===\n")
    cat("Rank:", idx, "\n")
    cat("padj:", res_df$padj[idx], "\n")
    cat("log2FC:", res_df$log2FoldChange[idx], "\n")
} else {
    cat("\nENSG00000187730.9 not found in results (filtered out)\n")
}

# Summary statistics
padj_threshold <- 0.05
lfc_threshold <- 1

sig_genes <- subset(res_df, padj < padj_threshold & abs(log2FoldChange) > lfc_threshold)
up_genes <- subset(sig_genes, log2FoldChange > 0)
down_genes <- subset(sig_genes, log2FoldChange < 0)

cat("\n=== SUMMARY STATISTICS (v2 - FIXED) ===\n")
cat("Total genes:", nrow(counts_log), "\n")
cat("Tested genes:", nrow(res_df), "\n")
cat("Significant DEGs (padj<0.05, |log2FC|>1):", nrow(sig_genes), "\n")
cat("  Upregulated:", nrow(up_genes), "\n")
cat("  Downregulated:", nrow(down_genes), "\n")

# Save results
outdir <- "/home/cxsy2/.openclaw/workspace/DESeq2_agent/output/TCGA-LIHC_analysis_v2_fixed"
write.csv(res_df, file.path(outdir, "deseq2_results.csv"), row.names=FALSE)

# Save summary
summary <- list(
    total_genes = as.integer(nrow(counts_log)),
    tested_genes = as.integer(nrow(res_df)),
    significant_degs = as.integer(nrow(sig_genes)),
    upregulated = as.integer(nrow(up_genes)),
    downregulated = as.integer(nrow(down_genes)),
    padj_threshold = as.numeric(padj_threshold),
    lfc_threshold = as.numeric(lfc_threshold)
)
write_json(summary, file.path(outdir, "deseq2_summary.json"), pretty=TRUE, auto_unbox=TRUE)

cat("\n=== RESULTS SAVED ===\n")
cat("Results saved to:", file.path(outdir, "deseq2_results.csv"), "\n")
