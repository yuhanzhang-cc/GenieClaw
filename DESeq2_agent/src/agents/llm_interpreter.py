"""Agent 5: LLM interpretation generator."""

from typing import List, Optional
from pathlib import Path

from ..models.schema import GeneResult, DESeq2Summary


class LLMInterpreter:
    """Generates natural language interpretation of DESeq2 results."""
    
    def __init__(self, mock_mode: bool = True):
        """
        Initialize interpreter.
        
        Args:
            mock_mode: If True, use deterministic text generation instead of LLM
        """
        self.mock_mode = mock_mode
    
    def interpret(
        self,
        summary: DESeq2Summary,
        top_degs: List[GeneResult],
        condition_col: str,
        contrast: List[str],
    ) -> str:
        """
        Generate interpretation of DESeq2 results.
        
        Args:
            summary: DESeq2Summary object
            top_degs: List of top DEGs
            condition_col: Condition column name
            contrast: Contrast conditions [numerator, denominator]
            
        Returns:
            Interpretation text
        """
        if self.mock_mode:
            return self._generate_mock_interpretation(summary, top_degs, condition_col, contrast)
        else:
            return self._generate_llm_interpretation(summary, top_degs, condition_col, contrast)
    
    def _generate_mock_interpretation(
        self,
        summary: DESeq2Summary,
        top_degs: List[GeneResult],
        condition_col: str,
        contrast: List[str],
    ) -> str:
        """Generate deterministic interpretation."""
        lines = [
            "=" * 60,
            "DESeq2 Analysis Interpretation",
            "=" * 60,
            "",
            f"Comparison: {contrast[0]} vs {contrast[1]}",
            f"Condition variable: {condition_col}",
            "",
            "Summary:",
            f"  Out of {summary.total_genes} genes, {summary.tested_genes} were tested for differential expression.",
            f"  {summary.significant_degs} genes showed significant differential expression",
            f"  (adjusted p-value < {summary.padj_threshold}, |log2FC| > {summary.lfc_threshold}).",
            "",
            f"  - Upregulated in {contrast[0]}: {summary.upregulated} genes",
            f"  - Downregulated in {contrast[0]}: {summary.downregulated} genes",
            "",
        ]
        
        if top_degs:
            lines.extend([
                "Top Differentially Expressed Genes:",
                "-" * 40,
            ])
            
            for i, gene in enumerate(top_degs[:10], 1):
                direction = "up" if gene.log2_fold_change > 0 else "down"
                lines.append(
                    f"{i}. {gene.gene_id}: {gene.log2_fold_change:+.2f} log2FC "
                    f"(padj = {gene.padj:.2e}) [{direction}]"
                )
            
            lines.append("")
        
        # Biological interpretation
        if summary.significant_degs == 0:
            lines.append(
                "No significant differential expression was detected between the two conditions. "
                "This suggests minimal transcriptional changes or high sample variability."
            )
        elif summary.significant_degs < 100:
            lines.append(
                f"The relatively small number of DEGs ({summary.significant_degs}) suggests "
                f"a targeted transcriptional response rather than global expression changes."
            )
        else:
            lines.append(
                f"The large number of DEGs ({summary.significant_degs}) indicates "
                f"substantial transcriptional reprogramming between conditions."
            )
        
        lines.extend([
            "",
            "=" * 60,
        ])
        
        return "\n".join(lines)
    
    def _generate_llm_interpretation(
        self,
        summary: DESeq2Summary,
        top_degs: List[GeneResult],
        condition_col: str,
        contrast: List[str],
    ) -> str:
        """Generate interpretation using LLM (placeholder for actual LLM integration)."""
        # This would call an actual LLM API
        # For now, fall back to mock
        return self._generate_mock_interpretation(summary, top_degs, condition_col, contrast)
    
    def generate_summary_text(
        self,
        summary: DESeq2Summary,
        contrast: List[str],
    ) -> str:
        """Generate concise summary text."""
        return f"""
DESeq2 Differential Expression Analysis
========================================

Comparison: {contrast[0]} vs {contrast[1]}

Results Summary:
  Total genes analyzed: {summary.total_genes}
  Genes passing filters: {summary.tested_genes}
  Significant DEGs: {summary.significant_degs}
    - Upregulated: {summary.upregulated}
    - Downregulated: {summary.downregulated}

Thresholds:
  Adjusted p-value < {summary.padj_threshold}
  |Log2 Fold Change| > {summary.lfc_threshold}
"""
