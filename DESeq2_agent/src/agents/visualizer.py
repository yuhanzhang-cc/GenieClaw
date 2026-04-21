"""Agent 4: Visualization generator."""

from pathlib import Path
from typing import List

from ..utils.r_interface import RInterface
from ..models.schema import GeneResult


class Visualizer:
    """Generates visualization plots."""
    
    def __init__(self, conda_env: str = "deseq2_env"):
        """
        Initialize visualizer.
        
        Args:
            conda_env: Name of conda environment with visualization packages
        """
        self.r_interface = RInterface(conda_env=conda_env)
    
    def generate_all_plots(
        self,
        counts_path: Path,
        metadata_path: Path,
        results_path: Path,
        condition_col: str,
        outdir: Path,
        fc_cutoff: float = 1,
        pval_cutoff: float = 0.05,
        ntop_pca: int = 500,
        ntop_heatmap: int = 50,
    ) -> dict:
        """
        Generate all visualization plots.
        
        Args:
            counts_path: Path to count matrix
            metadata_path: Path to metadata
            results_path: Path to DESeq2 results CSV
            condition_col: Condition column name
            outdir: Output directory
            fc_cutoff: Fold change cutoff for volcano plot
            pval_cutoff: P-value cutoff for volcano plot
            ntop_pca: Number of top genes for PCA
            ntop_heatmap: Number of top DEGs for heatmap
            
        Returns:
            Dictionary mapping plot names to file paths
        """
        print("Generating visualizations...")
        
        plots = {}
        
        # Volcano plot
        print("  Creating volcano plot...")
        plots["volcano"] = self.r_interface.generate_volcano_plot(
            results_path=results_path,
            outdir=outdir,
            fc_cutoff=fc_cutoff,
            pval_cutoff=pval_cutoff,
        )
        
        # PCA plot
        print("  Creating PCA plot...")
        plots["pca"] = self.r_interface.generate_pca_plot(
            counts_path=counts_path,
            metadata_path=metadata_path,
            condition_col=condition_col,
            outdir=outdir,
            ntop=ntop_pca,
        )
        
        # Heatmap
        print("  Creating heatmap...")
        plots["heatmap"] = self.r_interface.generate_heatmap(
            counts_path=counts_path,
            metadata_path=metadata_path,
            results_path=results_path,
            condition_col=condition_col,
            outdir=outdir,
            ntop=ntop_heatmap,
        )
        
        print("Visualization complete!")
        return plots
