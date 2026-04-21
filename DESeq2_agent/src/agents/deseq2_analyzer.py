"""Agent 2: DESeq2 analyzer using R interface."""

from pathlib import Path
from typing import Tuple, Dict, List

from ..utils.r_interface import RInterface
from ..models.schema import GeneResult, DESeq2Summary


class DESeq2Analyzer:
    """Runs DESeq2 differential expression analysis."""
    
    def __init__(self, conda_env: str = "deseq2_env"):
        """
        Initialize analyzer.
        
        Args:
            conda_env: Name of conda environment with DESeq2
        """
        self.r_interface = RInterface(conda_env=conda_env)
        self.results = None
        self.summary = None
    
    def analyze(
        self,
        counts_path: Path,
        metadata_path: Path,
        condition_col: str,
        outdir: Path,
        alpha: float = 0.05,
        lfc_threshold: float = 0,
        min_count: int = 10,
        min_samples: int = 3,
    ) -> Tuple[List[GeneResult], DESeq2Summary]:
        """
        Run DESeq2 analysis.
        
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
            Tuple of (list of GeneResult, DESeq2Summary)
        """
        print("Running DESeq2 analysis via R...")
        
        raw_results, raw_summary = self.r_interface.run_deseq2(
            counts_path=counts_path,
            metadata_path=metadata_path,
            condition_col=condition_col,
            outdir=outdir,
            alpha=alpha,
            lfc_threshold=lfc_threshold,
            min_count=min_count,
            min_samples=min_samples,
        )
        
        # Convert to model objects
        self.results = [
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
        
        self.summary = DESeq2Summary(
            total_genes=raw_summary["total_genes"],
            tested_genes=raw_summary["tested_genes"],
            significant_degs=raw_summary["significant_degs"],
            upregulated=raw_summary["upregulated"],
            downregulated=raw_summary["downregulated"],
            padj_threshold=raw_summary["padj_threshold"],
            lfc_threshold=raw_summary["lfc_threshold"],
        )
        
        print(f"DESeq2 analysis complete!")
        print(f"  Total genes: {self.summary.total_genes}")
        print(f"  Tested genes: {self.summary.tested_genes}")
        print(f"  Significant DEGs: {self.summary.significant_degs}")
        print(f"    - Upregulated: {self.summary.upregulated}")
        print(f"    - Downregulated: {self.summary.downregulated}")
        
        return self.results, self.summary
    
    def get_top_degs(
        self,
        n: int = 50,
        padj_threshold: float = 0.05,
        lfc_threshold: float = 1,
    ) -> List[GeneResult]:
        """
        Get top N differentially expressed genes.
        
        Args:
            n: Number of top genes to return
            padj_threshold: Adjusted p-value threshold
            lfc_threshold: Log2 fold change threshold
            
        Returns:
            List of top GeneResult objects
        """
        if self.results is None:
            raise ValueError("Analysis not run yet. Call analyze() first.")
        
        # Filter significant genes
        sig_results = [
            r for r in self.results
            if r.padj is not None and r.padj < padj_threshold and abs(r.log2_fold_change) > lfc_threshold
        ]
        
        # Sort by padj
        sig_results.sort(key=lambda x: x.padj if x.padj is not None else 1)
        
        return sig_results[:n]
