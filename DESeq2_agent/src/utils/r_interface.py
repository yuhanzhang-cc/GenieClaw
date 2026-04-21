"""R interface for running DESeq2 analysis."""

import subprocess
import tempfile
import os
from pathlib import Path
from typing import List, Dict, Optional, Tuple
import json


class RInterface:
    """Interface to R for running DESeq2."""
    
    def __init__(self, conda_env: str = "deseq2_env"):
        """
        Initialize R interface.
        
        Args:
            conda_env: Name of conda environment with DESeq2
        """
        self.conda_env = conda_env
        self._check_r()
    
    def _check_r(self) -> None:
        """Check if R is available in conda environment."""
        cmd = f"conda run -n {self.conda_env} R --version"
        result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
        if result.returncode != 0:
            raise RuntimeError(f"R not found in conda env '{self.conda_env}'. Error: {result.stderr}")
    
    def run_deseq2(
        self,
        counts_path: Path,
        metadata_path: Path,
        condition_col: str,
        outdir: Path,
        alpha: float = 0.05,
        lfc_threshold: float = 0,
        min_count: int = 10,
        min_samples: int = 3,
    ) -> Tuple[List[Dict], Dict]:
        """
        Run DESeq2 analysis via R.
        
        Args:
            counts_path: Path to count matrix CSV
            metadata_path: Path to sample metadata CSV
            condition_col: Column name for condition
            outdir: Output directory
            alpha: Significance threshold
            lfc_threshold: Log2 fold change threshold
            min_count: Minimum count for filtering
            min_samples: Minimum samples with count > min_count
            
        Returns:
            Tuple of (results list, summary dict)
        """
        outdir.mkdir(parents=True, exist_ok=True)
        
        # Create R script
        r_script = self._generate_deseq2_script(
            counts_path=counts_path,
            metadata_path=metadata_path,
            condition_col=condition_col,
            outdir=outdir,
            alpha=alpha,
            lfc_threshold=lfc_threshold,
            min_count=min_count,
            min_samples=min_samples,
        )
        
        # Write and execute R script
        with tempfile.NamedTemporaryFile(mode='w', suffix='.R', delete=False) as f:
            f.write(r_script)
            r_script_path = f.name
        
        try:
            cmd = f"conda run -n {self.conda_env} Rscript {r_script_path}"
            result = subprocess.run(
                cmd,
                shell=True,
                capture_output=True,
                text=True,
                timeout=600,  # 10 minute timeout
            )
            
            if result.returncode != 0:
                raise RuntimeError(f"DESeq2 failed: {result.stderr}")
            
            # Parse results
            results_file = outdir / "deseq2_results.json"
            summary_file = outdir / "deseq2_summary.json"
            
            with open(results_file) as f:
                results = json.load(f)
            with open(summary_file) as f:
                summary = json.load(f)
            
            return results, summary
            
        finally:
            os.unlink(r_script_path)
    
    def _generate_deseq2_script(
        self,
        counts_path: Path,
        metadata_path: Path,
        condition_col: str,
        outdir: Path,
        alpha: float,
        lfc_threshold: float,
        min_count: int,
        min_samples: int,
    ) -> str:
        """Generate R script for DESeq2 analysis."""
        # Determine file format for R
        counts_sep = "\\t" if counts_path.suffix.lower() == '.tsv' else ","
        metadata_sep = "\\t" if metadata_path.suffix.lower() == '.tsv' else ","
        
        return f'''
library(DESeq2)
library(jsonlite)

# Read data - input is log2(count+1) transformed
counts_log <- read.csv("{counts_path}", row.names=1, check.names=FALSE, sep="{counts_sep}")
metadata <- read.csv("{metadata_path}", row.names=1, check.names=FALSE, sep="{metadata_sep}")

# Ensure sample order matches
counts_log <- counts_log[, rownames(metadata)]

# Convert log2(count+1) back to count
counts <- round(2^counts_log - 1)
counts[counts < 0] <- 0  # Ensure non-negative

# Create DESeq2 dataset
dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = metadata,
    design = as.formula(paste0("~ ", "{condition_col}"))
)

# Pre-filtering: keep genes with total count >= {min_count}
keep <- rowSums(counts(dds)) >= {min_count}
dds <- dds[keep, ]

# Run DESeq2
dds <- DESeq(dds)

# Get results
res <- results(dds, alpha={alpha}, lfcThreshold={lfc_threshold})

# Convert to data frame
res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)
rownames(res_df) <- NULL

# Reorder columns
res_df <- res_df[, c("gene_id", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]

# Save results as JSON - convert to JSON-friendly format
results_list <- lapply(1:nrow(res_df), function(i) {{
    row <- res_df[i, ]
    list(
        gene_id = as.character(row$gene_id),
        baseMean = as.numeric(row$baseMean),
        log2FoldChange = as.numeric(row$log2FoldChange),
        lfcSE = as.numeric(row$lfcSE),
        stat = as.numeric(row$stat),
        pvalue = as.numeric(row$pvalue),
        padj = if (is.na(row$padj)) NULL else as.numeric(row$padj)
    )
}})
write_json(results_list, "{outdir}/deseq2_results.json", pretty=TRUE, auto_unbox=TRUE)

# Summary statistics
padj_threshold <- 0.05
lfc_threshold <- 1

sig_genes <- subset(res_df, padj < padj_threshold & abs(log2FoldChange) > lfc_threshold)
up_genes <- subset(sig_genes, log2FoldChange > 0)
down_genes <- subset(sig_genes, log2FoldChange < 0)

summary <- list(
    total_genes = as.integer(nrow(counts)),
    tested_genes = as.integer(nrow(res_df)),
    significant_degs = as.integer(nrow(sig_genes)),
    upregulated = as.integer(nrow(up_genes)),
    downregulated = as.integer(nrow(down_genes)),
    padj_threshold = as.numeric(padj_threshold),
    lfc_threshold = as.numeric(lfc_threshold)
)
write_json(summary, "{outdir}/deseq2_summary.json", pretty=TRUE, auto_unbox=TRUE)

# Save CSV
write.csv(res_df, "{outdir}/deseq2_results.csv", row.names=FALSE)

print("DESeq2 analysis complete!")
'''
    
    def generate_volcano_plot(
        self,
        results_path: Path,
        outdir: Path,
        fc_cutoff: float = 1,
        pval_cutoff: float = 0.05,
    ) -> Path:
        """Generate volcano plot using EnhancedVolcano."""
        outdir.mkdir(parents=True, exist_ok=True)
        output_path = outdir / "volcano_plot.png"
        
        r_script = f'''
library(EnhancedVolcano)
library(ggplot2)

# Read results
res <- read.csv("{results_path}")

# Remove NA p-values
res <- res[!is.na(res$padj), ]

# Create volcano plot
p <- EnhancedVolcano(
    res,
    lab = res$gene_id,
    x = 'log2FoldChange',
    y = 'padj',
    title = 'Differential Expression',
    subtitle = 'DESeq2 Analysis',
    pCutoff = {pval_cutoff},
    FCcutoff = {fc_cutoff},
    pointSize = 2.0,
    labSize = 3.0,
    colAlpha = 0.5,
    legendPosition = 'right',
    legendLabSize = 10,
    legendIconSize = 3.0,
    drawConnectors = TRUE,
    widthConnectors = 0.5,
    colConnectors = 'black'
)

ggsave("{output_path}", p, width=10, height=8, dpi=300)
print("Volcano plot saved!")
'''
        return self._run_r_script(r_script, output_path)
    
    def generate_pca_plot(
        self,
        counts_path: Path,
        metadata_path: Path,
        condition_col: str,
        outdir: Path,
        ntop: int = 500,
    ) -> Path:
        """Generate PCA plot."""
        outdir.mkdir(parents=True, exist_ok=True)
        output_path = outdir / "pca_plot.png"
        
        # Determine file format for R
        counts_sep = "\\t" if counts_path.suffix.lower() == '.tsv' else ","
        metadata_sep = "\\t" if metadata_path.suffix.lower() == '.tsv' else ","
        
        r_script = f'''
library(DESeq2)
library(ggplot2)
library(ggrepel)

# Read data
counts <- read.csv("{counts_path}", row.names=1, check.names=FALSE, sep="{counts_sep}")
metadata <- read.csv("{metadata_path}", row.names=1, check.names=FALSE, sep="{metadata_sep}")
counts <- counts[, rownames(metadata)]

# Transform data (VST)
dds <- DESeqDataSetFromMatrix(countData=counts, colData=metadata, 
                               design=as.formula(paste0("~ ", "{condition_col}")))
# Use varianceStabilizingTransformation for small datasets
vsd <- varianceStabilizingTransformation(dds, blind=FALSE)

# PCA
pca_data <- plotPCA(vsd, intgroup="{condition_col}", returnData=TRUE, ntop={ntop})
percentVar <- round(100 * attr(pca_data, "percentVar"))

# Plot
p <- ggplot(pca_data, aes(PC1, PC2, color={condition_col})) +
    geom_point(size=3) +
    geom_text_repel(aes(label=name), size=3) +
    xlab(paste0("PC1: ", percentVar[1], "% variance")) +
    ylab(paste0("PC2: ", percentVar[2], "% variance")) +
    theme_bw() +
    ggtitle("PCA Plot")

ggsave("{output_path}", p, width=8, height=6, dpi=300)
print("PCA plot saved!")
'''
        return self._run_r_script(r_script, output_path)
    
    def generate_heatmap(
        self,
        counts_path: Path,
        metadata_path: Path,
        results_path: Path,
        condition_col: str,
        outdir: Path,
        ntop: int = 50,
    ) -> Path:
        """Generate heatmap of top DEGs."""
        outdir.mkdir(parents=True, exist_ok=True)
        output_path = outdir / "heatmap_top_degs.png"
        
        # Determine file format for R
        counts_sep = "\\t" if counts_path.suffix.lower() == '.tsv' else ","
        metadata_sep = "\\t" if metadata_path.suffix.lower() == '.tsv' else ","
        results_sep = "\\t" if results_path.suffix.lower() == '.tsv' else ","
        
        r_script = f'''
library(DESeq2)
library(pheatmap)
library(RColorBrewer)

# Read data
counts <- read.csv("{counts_path}", row.names=1, check.names=FALSE, sep="{counts_sep}")
metadata <- read.csv("{metadata_path}", row.names=1, check.names=FALSE, sep="{metadata_sep}")
results <- read.csv("{results_path}", sep="{results_sep}")

# Get top DEGs
results <- results[!is.na(results$padj), ]
results <- results[order(results$padj), ]
top_genes <- head(results$gene_id, {ntop})

# Subset counts
counts_top <- counts[top_genes, rownames(metadata)]

# Normalize (log2 transformation)
counts_log <- log2(counts_top + 1)

# Scale by row
counts_scaled <- t(scale(t(counts_log)))

# Annotation
annotation_col <- data.frame(
    Condition = metadata${condition_col}
)
rownames(annotation_col) <- rownames(metadata)

# Colors
colors <- colorRampPalette(rev(brewer.pal(9, "RdBu")))(255)

# Plot
png("{output_path}", width=10, height=12, units="in", res=300)
pheatmap(counts_scaled,
         annotation_col = annotation_col,
         color = colors,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         show_rownames = TRUE,
         show_colnames = TRUE,
         fontsize_row = 6,
         main = paste0("Top ", {ntop}, " Differentially Expressed Genes"))
dev.off()
print("Heatmap saved!")
'''
        return self._run_r_script(r_script, output_path)
    
    def _run_r_script(self, r_code: str, output_path: Path) -> Path:
        """Execute R script and return output path."""
        with tempfile.NamedTemporaryFile(mode='w', suffix='.R', delete=False) as f:
            f.write(r_code)
            r_script_path = f.name
        
        try:
            cmd = f"conda run -n {self.conda_env} Rscript {r_script_path}"
            result = subprocess.run(
                cmd,
                shell=True,
                capture_output=True,
                text=True,
                timeout=300,
            )
            
            if result.returncode != 0:
                raise RuntimeError(f"R script failed: {result.stderr}")
            
            return output_path
            
        finally:
            os.unlink(r_script_path)
