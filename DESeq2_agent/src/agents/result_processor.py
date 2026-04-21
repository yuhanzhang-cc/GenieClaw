"""Agent 3: Result processor."""

from pathlib import Path
from typing import List
import pandas as pd

from ..models.schema import GeneResult, DEGStatus


class ResultProcessor:
    """Processes and filters DESeq2 results."""
    
    def __init__(self):
        pass
    
    def filter_results(
        self,
        results: List[GeneResult],
        padj_threshold: float = 0.05,
        lfc_threshold: float = 1,
    ) -> List[GeneResult]:
        """
        Filter results by significance thresholds.
        
        Args:
            results: List of GeneResult objects
            padj_threshold: Adjusted p-value threshold
            lfc_threshold: Log2 fold change threshold
            
        Returns:
            Filtered list of significant GeneResult objects
        """
        filtered = [
            r for r in results
            if r.padj is not None 
            and r.padj < padj_threshold 
            and abs(r.log2_fold_change) > lfc_threshold
        ]
        
        # Sort by padj
        filtered.sort(key=lambda x: x.padj if x.padj is not None else 1)
        
        return filtered
    
    def classify_results(
        self,
        results: List[GeneResult],
        padj_threshold: float = 0.05,
        lfc_threshold: float = 1,
    ) -> dict:
        """
        Classify results by regulation direction.
        
        Args:
            results: List of GeneResult objects
            padj_threshold: Adjusted p-value threshold
            lfc_threshold: Log2 fold change threshold
            
        Returns:
            Dictionary with classification counts
        """
        up = [r for r in results if r.status == DEGStatus.UP]
        down = [r for r in results if r.status == DEGStatus.DOWN]
        not_sig = [r for r in results if r.status == DEGStatus.NOT_SIG]
        
        return {
            "upregulated": len(up),
            "downregulated": len(down),
            "not_significant": len(not_sig),
            "upregulated_genes": [r.gene_id for r in up[:10]],  # Top 10
            "downregulated_genes": [r.gene_id for r in down[:10]],  # Top 10
        }
    
    def export_top_degs_table(
        self,
        results: List[GeneResult],
        output_path: Path,
        n: int = 50,
    ) -> Path:
        """
        Export top N DEGs to CSV.
        
        Args:
            results: List of GeneResult objects
            output_path: Output CSV path
            n: Number of genes to export
            
        Returns:
            Path to output file
        """
        # Sort by padj and take top N
        sorted_results = sorted(
            results,
            key=lambda x: x.padj if x.padj is not None else 1
        )[:n]
        
        # Convert to DataFrame
        df = pd.DataFrame([r.to_dict() for r in sorted_results])
        
        # Add status column
        df['status'] = [r.status.value for r in sorted_results]
        
        # Reorder columns
        cols = ['gene_id', 'log2_fold_change', 'padj', 'pvalue', 'base_mean', 'status']
        df = df[[c for c in cols if c in df.columns]]
        
        # Save
        df.to_csv(output_path, index=False)
        print(f"Top {n} DEGs saved to {output_path}")
        
        return output_path
