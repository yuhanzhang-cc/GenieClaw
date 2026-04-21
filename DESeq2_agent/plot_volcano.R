library(ggplot2)
library(ggrepel)

# Read v2 results
res <- read.csv("/home/cxsy2/.openclaw/workspace/DESeq2_agent/output/TCGA-LIHC_analysis_v2_fixed/deseq2_results.csv")

# Remove NA
res <- res[!is.na(res$padj), ]

# Define significance
res$significance <- "Not Significant"
res$significance[res$padj < 0.05 & abs(res$log2FoldChange) > 1] <- "Significant"
res$significance[res$padj < 0.05 & res$log2FoldChange > 1] <- "Upregulated"
res$significance[res$padj < 0.05 & res$log2FoldChange < -1] <- "Downregulated"
res$significance <- factor(res$significance, levels = c("Downregulated", "Upregulated", "Significant", "Not Significant"))

# Get top genes for labeling
top_genes <- res[order(res$padj), ][1:20, ]

# Create volcano plot
p <- ggplot(res, aes(x = log2FoldChange, y = -log10(padj), color = significance)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("Downregulated" = "#2E86AB", 
                                "Upregulated" = "#F24236", 
                                "Significant" = "gray60",
                                "Not Significant" = "gray80")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "gray50") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray50") +
  geom_text_repel(data = top_genes, 
                  aes(label = gene_id), 
                  size = 3, 
                  max.overlaps = 20,
                  box.padding = 0.5,
                  point.padding = 0.3) +
  labs(title = "DESeq2 Volcano Plot - LIHC (v2 Fixed)",
       subtitle = "Tumor vs Normal | padj < 0.05, |log2FC| > 1",
       x = "Log2 Fold Change",
       y = "-Log10 Adjusted P-value",
       color = "Significance") +
  theme_bw() +
  theme(legend.position = "right")

# Save
ggsave("/home/cxsy2/.openclaw/workspace/DESeq2_agent/output/TCGA-LIHC_analysis_v2_fixed/volcano_plot.png", 
       p, width = 12, height = 8, dpi = 300)

print("Volcano plot saved!")
print(paste("Total genes:", nrow(res)))
print(paste("Upregulated:", sum(res$significance == "Upregulated")))
print(paste("Downregulated:", sum(res$significance == "Downregulated")))
