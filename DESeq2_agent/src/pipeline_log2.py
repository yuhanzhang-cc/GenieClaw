"""Modified DESeq2 pipeline for log2-transformed data (e.g., TCGA)."""

from pathlib import Path
from typing import Optional, List
import yaml
import pandas as pd
import numpy as np

from .models.schema import AnalysisResult, GeneResult, DESeq2Summary
from .agents.data_loader import DataLoader
from .agents.result_processor import ResultProcessor
from .agents.visualizer import Visualizer
from .agents.llm_interpreter import LLMInterpreter
from .utils.io import save_json, save_text


class DESeq2PipelineLog2:
    """
    DESeq2-like analysis pipeline for log2-transformed data.
    
    Uses limma-trend approach suitable for log2 CPM/counts data.
    """
    
    def __init__(
        self,
        config_path: Optional[Path] = None,
        conda_env: str = "deseq2_env",
    ):
        """
        Initialize pipeline.
        
        Args:
            config_path: Path to YAML configuration
            conda_env: Name of conda environment with R packages
        """
        self.config = self._load_config(config_path)
        self.conda_env = conda_env
        
        # Initialize agents
        self.data_loader = DataLoader()
        self.processor = ResultProcessor()
        self.visualizer = Visualizer(conda_env=conda_env)
        self.interpreter = LLMInterpreter(mock_mode=self.config.get("llm", {}).get("mock_mode", True))
    
    def _load_config(self, config_path: Optional[Path]) -> dict:
        """Load configuration from YAML."""
        default_config = {
            "filtering": {
                "min_expression": 1,  # Min log2 expression
                "min_samples": 10,
            },
            "analysis": {
                "alpha": 0.05,
                "lfc_threshold": 0,
            },
            "results": {
                "padj_threshold": 0.05,
                "lfc_threshold": 1,
                "top_n": 50,
            },
            "visualization": {
                "volcano": {
                    "fc_cutoff": 1,
                    "pval_cutoff": 0.05,
                },
                "pca": {
                    "ntop": 500,
                },
                "heatmap": {
                    "ntop": 50,
                },
            },
            "llm": {
                "mock_mode": True,
            },
        }
        
        if config_path and config_path.exists():
            import yaml
            with open(config_path) as f:
                user_config = yaml.safe_load(f)
                if user_config:
                    for key, value in user_config.items():
                        if isinstance(value, dict) and key in default_config:
                            default_config[key].update(value)
                        else:
                            default_config[key] = value
        
        return default_config
    
    def run(
        self,
        counts_path: Path,
        metadata_path: Path,
        condition_col: str,
        outdir: Path,
        contrast: Optional[List[str]] = None,
    ) -> AnalysisResult:
        """
        Run limma-trend analysis pipeline for log2 data.
        
        Args:
            counts_path: Path to log2 count matrix TSV
            metadata_path: Path to sample metadata TSV
            condition_col: Column name for condition comparison
            outdir: Output directory
            contrast: Contrast conditions [numerator, denominator]. If None, auto-detected.
            
        Returns:
            AnalysisResult object
        """
        print("=" * 60)
        print("DESeq2-like Analysis Pipeline (for log2 data)")
        print("=" * 60)
        
        # Create output directory
        outdir.mkdir(parents=True, exist_ok=True)
        
        # Step 1: Load and validate data
        print("\n[Step 1/5] Loading and validating data...")
        counts, metadata = self.data_loader.load(
            counts_path=counts_path,
            metadata_path=metadata_path,
            condition_col=condition_col,
        )
        data_summary = self.data_loader.get_summary()
        print(f"  Loaded {data_summary['n_genes']} genes, {data_summary['n_samples']} samples")
        
        # Auto-detect contrast if not provided
        if contrast is None:
            conditions = metadata[condition_col].unique().tolist()
            # Filter out 'unknown' if present
            conditions = [c for c in conditions if c != 'unknown']
            if len(conditions) != 2:
                raise ValueError(f"Auto-detection requires exactly 2 conditions, found: {conditions}")
            contrast = conditions
            print(f"  Auto-detected contrast: {contrast[0]} vs {contrast[1]}")
        
        # Step 2: Run limma-trend analysis via R
        print("\n[Step 2/5] Running limma-trend analysis...")
        results, summary = self._run_limma_analysis(
            counts_path=counts_path,
            metadata_path=metadata_path,
            condition_col=condition_col,
            outdir=outdir,
        )
        
        # Step 3: Process results
        print("\n[Step 3/5] Processing results...")
        top_degs = self._get_top_degs(
            results=results,
            n=self.config["results"]["top_n"],
            padj_threshold=self.config["results"]["padj_threshold"],
            lfc_threshold=self.config["results"]["lfc_threshold"],
        )
        
        # Export top DEGs table
        top_degs_path = outdir / "top50_degs.csv"
        self.processor.export_top_degs_table(
            results=results,
            output_path=top_degs_path,
            n=self.config["results"]["top_n"],
        )
        
        # Step 4: Generate visualizations
        print("\n[Step 4/5] Generating visualizations...")
        results_csv_path = outdir / "deseq2_results.csv"
        plots = self.visualizer.generate_all_plots(
            counts_path=counts_path,
            metadata_path=metadata_path,
            results_path=results_csv_path,
            condition_col=condition_col,
            outdir=outdir,
            fc_cutoff=self.config["visualization"]["volcano"]["fc_cutoff"],
            pval_cutoff=self.config["visualization"]["volcano"]["pval_cutoff"],
            ntop_pca=self.config["visualization"]["pca"]["ntop"],
            ntop_heatmap=self.config["visualization"]["heatmap"]["ntop"],
        )
        
        # Step 5: Generate interpretation
        print("\n[Step 5/5] Generating interpretation...")
        interpretation = self.interpreter.interpret(
            summary=summary,
            top_degs=top_degs,
            condition_col=condition_col,
            contrast=contrast,
        )
        
        summary_text = self.interpreter.generate_summary_text(summary, contrast)
        
        # Save reports
        interpretation_path = outdir / "interpretation.txt"
        save_text(interpretation, interpretation_path)
        
        summary_path = outdir / "summary.txt"
        save_text(summary_text, summary_path)
        
        # Build result object
        result = AnalysisResult(
            condition_col=condition_col,
            contrast=contrast,
            summary=summary,
            all_results=results,
            top_degs=top_degs,
            output_files={
                "results_csv": str(results_csv_path),
                "top_degs_csv": str(top_degs_path),
                "volcano_plot": str(plots["volcano"]),
                "pca_plot": str(plots["pca"]),
                "heatmap": str(plots["heatmap"]),
                "summary": str(summary_path),
                "interpretation": str(interpretation_path),
            },
            interpretation=interpretation,
        )
        
        # Save JSON report
        report_path = outdir / "report.json"
        save_json(result.to_dict(), report_path)
        
        print("\n" + "=" * 60)
        print("Analysis Complete!")
        print("=" * 60)
        print(f"Output directory: {outdir}")
        print(f"\nGenerated files:")
        for name, path in result.output_files.items():
            print(f"  - {name}: {path}")
        print("=" * 60)
        
        return result
    
    def _run_limma_analysis(
        self,
        counts_path: Path,
        metadata_path: Path,
        condition_col: str,
        outdir: Path,
    ) -> tuple:
        """Run limma-trend analysis via R."""
        import subprocess
        import tempfile
        import json
        
        # Determine file format for R
        counts_sep = "\\t" if counts_path.suffix.lower() == '.tsv' else ","
        metadata_sep = "\\t" if metadata_path.suffix.lower() == '.tsv' else ","
        
        r_script = f'''
library(limma)
library(jsonlite)

# Read log2 data
data <- read.csv("{counts_path}", row.names=1, check.names=FALSE, sep="{counts_sep}")
metadata <- read.csv("{metadata_path}", row.names=1, check.names=FALSE, sep="{metadata_sep}")

# Ensure sample order matches
data <- data[, rownames(metadata)]

# Remove unknown samples
metadata <- metadata[metadata${condition_col} != "unknown", ]
data <- data[, rownames(metadata)]

# Filter lowly expressed genes
keep <- rowSums(data > 1) >= 10
data <- data[keep, ]

# Create design matrix
group <- factor(metadata${condition_col})
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)

# Fit linear model
fit <- lmFit(data, design)

# Create contrasts
contrast <- makeContrasts(contrasts=paste0(levels(group)[1], "-", levels(group)[2]), levels=design)
fit2 <- contrasts.fit(fit, contrast)
fit2 <- eBayes(fit2, trend=TRUE)

# Get results
res <- topTable(fit2, number=Inf, sort.by="p")
res$gene_id <- rownames(res)
rownames(res) <- NULL

# Rename columns to match DESeq2 output
names(res)[names(res) == "logFC"] <- "log2FoldChange"
names(res)[names(res) == "AveExpr"] <- "baseMean"
names(res)[names(res) == "t"] <- "stat"
names(res)[names(res) == "P.Value"] <- "pvalue"
names(res)[names(res) == "adj.P.Val"] <- "padj"
res$lfcSE <- sqrt(fit2$s2.post) * sqrt(contrast[1,1]^2 + contrast[2,1]^2)

# Reorder columns
res <- res[, c("gene_id", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]

# Save results as JSON
results_list <- lapply(1:nrow(res), function(i) {{
    row <- res[i, ]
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

sig_genes <- subset(res, padj < padj_threshold & abs(log2FoldChange) > lfc_threshold)
up_genes <- subset(sig_genes, log2FoldChange > 0)
down_genes <- subset(sig_genes, log2FoldChange < 0)

summary <- list(
    total_genes = nrow(data),
    tested_genes = nrow(res),
    significant_degs = nrow(sig_genes),
    upregulated = nrow(up_genes),
    downregulated = nrow(down_genes),
    padj_threshold = as.numeric(padj_threshold),
    lfc_threshold = as.numeric(lfc_threshold)
)
write_json(summary, "{outdir}/deseq2_summary.json", pretty=TRUE, auto_unbox=TRUE)

# Save CSV
write.csv(res, "{outdir}/deseq2_results.csv", row.names=FALSE)

print("Limma-trend analysis complete!")
'''
        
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
                timeout=600,
            )
            
            if result.returncode != 0:
                raise RuntimeError(f"Limma analysis failed: {result.stderr}")
            
            # Parse results
            results_file = outdir / "deseq2_results.json"
            summary_file = outdir / "deseq2_summary.json"
            
            with open(results_file) as f:
                raw_results = json.load(f)
            with open(summary_file) as f:
                raw_summary = json.load(f)
            
            # Convert to model objects
            from .models.schema import GeneResult, DESeq2Summary
            
            results = [
                GeneResult(
                    gene_id=r["gene_id"],
                    base_mean=r["baseMean"],
                    log2_fold_change=r["log2FoldChange"],
                    lfc_se=r.get("lfcSE", 0),
                    stat=r.get("stat", 0),
                    pvalue=r.get("pvalue", 1),
                    padj=r.get("padj"),
                )
                for r in raw_results
            ]
            
            summary = DESeq2Summary(
                total_genes=raw_summary["total_genes"],
                tested_genes=raw_summary["tested_genes"],
                significant_degs=raw_summary["significant_degs"],
                upregulated=raw_summary["upregulated"],
                downregulated=raw_summary["downregulated"],
                padj_threshold=raw_summary["padj_threshold"],
                lfc_threshold=raw_summary["lfc_threshold"],
            )
            
            print(f"Analysis complete!")
            print(f"  Total genes: {summary.total_genes}")
            print(f"  Tested genes: {summary.tested_genes}")
            print(f"  Significant DEGs: {summary.significant_degs}")
            print(f"    - Upregulated: {summary.upregulated}")
            print(f"    - Downregulated: {summary.downregulated}")
            
            return results, summary
            
        finally:
            import os
            os.unlink(r_script_path)
    
    def _get_top_degs(
        self,
        results: List[GeneResult],
        n: int = 50,
        padj_threshold: float = 0.05,
        lfc_threshold: float = 1,
    ) -> List[GeneResult]:
        """Get top N differentially expressed genes."""
        # Filter significant genes
        sig_results = [
            r for r in results
            if r.padj is not None 
            and r.padj < padj_threshold 
            and abs(r.log2_fold_change) > lfc_threshold
        ]
        
        # Sort by padj
        sig_results.sort(key=lambda x: x.padj if x.padj is not None else 1)
        
        return sig_results[:n]
