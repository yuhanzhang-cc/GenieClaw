"""
Scorer Protocol

Defines the interface that all off-target scorers must implement.

A Scorer computes a cleavage probability score for a given
guide:off-target pair, taking into account mismatch count,
position, identity, and optionally chromatin context.
"""

from typing import Protocol, List, Dict


class ScorerProtocol(Protocol):
    """
    Protocol for off-target cleavage scoring engines.
    
    Implementations include:
      - CFDScorer (Doench et al. 2016)
      - MITScorer (Hsu et al. 2013)
      - SITESeqScorer (Cameron et al. 2017)
      - CRISPRoff (deep learning based)
      - Elevation (machine learning based)
    """
    
    def score(
        self,
        guide_sequence: str,
        off_target_sequence: str,
        **kwargs,
    ) -> float:
        """
        Compute cleavage probability score.
        
        Args:
            guide_sequence: 20-nt sgRNA spacer (5' → 3').
            off_target_sequence: 20-nt genomic protospacer (5' → 3').
            **kwargs: Scorer-specific additional parameters
                      (e.g., pam_sequence, chromatin_context).
            
        Returns:
            Score in [0, 1]. Higher = more likely cleavage.
            1.0 = perfect match, 0.0 = no cleavage expected.
        """
        ...
    
    def get_name(self) -> str:
        """
        Return the scorer implementation name.
        
        Returns:
            Human-readable scorer name (e.g., "CFD (Doench 2016)").
        """
        ...
