"""Data models for DESeq2 analysis."""

from dataclasses import dataclass, field
from typing import List, Optional, Dict, Any
from enum import Enum


class DEGStatus(Enum):
    """Differential expression status."""
    UP = "upregulated"
    DOWN = "downregulated"
    NOT_SIG = "not_significant"


@dataclass
class GeneResult:
    """Single gene DESeq2 result."""
    gene_id: str
    base_mean: float
    log2_fold_change: float
    lfc_se: float
    stat: float
    pvalue: float
    padj: Optional[float]
    
    def is_significant(self, padj_threshold: float = 0.05, lfc_threshold: float = 1) -> bool:
        """Check if gene is significantly differentially expressed."""
        if self.padj is None:
            return False
        return self.padj < padj_threshold and abs(self.log2_fold_change) > lfc_threshold
    
    def get_status(self, padj_threshold: float = 0.05, lfc_threshold: float = 1) -> DEGStatus:
        """Get differential expression status."""
        if not self.is_significant(padj_threshold, lfc_threshold):
            return DEGStatus.NOT_SIG
        return DEGStatus.UP if self.log2_fold_change > 0 else DEGStatus.DOWN
    
    @property
    def status(self) -> DEGStatus:
        """Get differential expression status with default thresholds."""
        return self.get_status()
    
    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary."""
        return {
            "gene_id": self.gene_id,
            "base_mean": self.base_mean,
            "log2_fold_change": self.log2_fold_change,
            "lfc_se": self.lfc_se,
            "stat": self.stat,
            "pvalue": self.pvalue,
            "padj": self.padj,
        }


@dataclass
class DESeq2Summary:
    """Summary statistics from DESeq2 analysis."""
    total_genes: int
    tested_genes: int
    significant_degs: int
    upregulated: int
    downregulated: int
    padj_threshold: float
    lfc_threshold: float
    
    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary."""
        return {
            "total_genes": self.total_genes,
            "tested_genes": self.tested_genes,
            "significant_degs": self.significant_degs,
            "upregulated": self.upregulated,
            "downregulated": self.downregulated,
            "padj_threshold": self.padj_threshold,
            "lfc_threshold": self.lfc_threshold,
        }


@dataclass
class AnalysisResult:
    """Complete DESeq2 analysis result."""
    condition_col: str
    contrast: List[str]  # [numerator, denominator]
    summary: DESeq2Summary
    all_results: List[GeneResult]
    top_degs: List[GeneResult]
    output_files: Dict[str, str] = field(default_factory=dict)
    interpretation: Optional[str] = None
    
    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary."""
        return {
            "condition_col": self.condition_col,
            "contrast": self.contrast,
            "summary": self.summary.to_dict(),
            "all_results": [r.to_dict() for r in self.all_results],
            "top_degs": [r.to_dict() for r in self.top_degs],
            "output_files": self.output_files,
            "interpretation": self.interpretation,
        }
