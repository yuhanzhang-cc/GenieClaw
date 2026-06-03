"""
Annotator Protocol

Defines the interface that all genomic context annotators must implement.

An Annotator enriches off-target sites with gene, regulatory region,
and functional impact information.
"""

from typing import Protocol, List, Dict, Any, Optional
from pathlib import Path


class AnnotatorProtocol(Protocol):
    """
    Protocol for genomic context annotation engines.
    
    Implementations include:
      - GenomicContextAnnotator (bedtools-based)
      - EnsemblVEPAnnotator (Variant Effect Predictor)
      - SnpEffAnnotator
    """
    
    def annotate(
        self,
        sites: List,
        annotation_path: Path,
        **kwargs,
    ) -> List:
        """
        Annotate a list of off-target sites with genomic context.
        
        Args:
            sites: List of OffTargetSite-like objects with at minimum:
                   chrom, start, end, name, strand.
            annotation_path: Path to genome annotation file (GTF/GFF/BED).
            **kwargs: Additional annotator-specific parameters.
            
        Returns:
            List of AnnotatedSite-like objects enriched with:
            region_type, gene_name, gene_id, distance_to_gene.
        """
        ...
    
    def get_name(self) -> str:
        """
        Return the annotator implementation name.
        
        Returns:
            Human-readable annotator name (e.g., "bedtools-intersect v2.30").
        """
        ...
