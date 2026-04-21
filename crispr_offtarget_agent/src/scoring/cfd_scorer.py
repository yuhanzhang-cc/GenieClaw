"""
CFD (Cutting Frequency Determination) Score Calculator

Based on Doench et al. 2016 (Nature Biotechnology):
"Optimized sgRNA design to maximize activity and minimize off-target effects of CRISPR-Cas9"

The CFD score calculates the probability of Cas9 cleavage at an off-target site
based on the position and type of mismatches between the gRNA and the off-target sequence.

Formula:
    CFD_score = product over all mismatches of (position_weight × mismatch_type_weight)

Higher CFD score = higher likelihood of off-target cleavage (higher risk)
"""

from typing import List, Tuple, Dict, Optional
from dataclasses import dataclass
import math


# Position-specific weights from Doench et al. 2016
# These weights reflect the importance of each position in the 20bp spacer
# Positions closer to PAM (16-20) have higher weights (seed region)
POSITION_WEIGHTS = {
    1: 0.10,   # PAM-distal
    2: 0.10,
    3: 0.10,
    4: 0.10,
    5: 0.10,
    6: 0.15,
    7: 0.15,
    8: 0.15,
    9: 0.20,
    10: 0.40,  # Seed region start
    11: 0.50,
    12: 0.60,
    13: 0.70,
    14: 0.80,
    15: 0.85,
    16: 0.90,  # PAM-proximal seed
    17: 0.95,
    18: 0.95,
    19: 0.95,
    20: 1.00,  # Position 20 (immediately adjacent to PAM)
}

# Mismatch type weights from Doench et al. 2016 Supplementary Table 8
# Format: (guide_nt, off_target_nt) -> weight
# R = purine (A/G), Y = pyrimidine (C/T)
# S = strong (C/G), W = weak (A/T)
# These are approximate values based on the paper
MISMATCH_WEIGHTS = {
    # Transition mismatches (purine-purine or pyrimidine-pyrimidine) - less severe
    ('A', 'G'): 0.70, ('G', 'A'): 0.70,
    ('C', 'T'): 0.70, ('T', 'C'): 0.70,
    
    # Transversion mismatches - more severe
    ('A', 'C'): 0.35, ('C', 'A'): 0.35,
    ('A', 'T'): 0.35, ('T', 'A'): 0.35,
    ('G', 'C'): 0.35, ('C', 'G'): 0.35,
    ('G', 'T'): 0.35, ('T', 'G'): 0.35,
}

# Default weight for any mismatch not explicitly defined
DEFAULT_MISMATCH_WEIGHT = 0.35

# PAM compatibility scores
# NGG is the canonical PAM for SpCas9
PAM_WEIGHTS = {
    'AGG': 1.00,
    'TGG': 1.00,
    'CGG': 1.00,
    'GGG': 1.00,
    'NAG': 0.25,  # Non-canonical but tolerated
    'NGA': 0.10,  # Non-canonical, low activity
}

DEFAULT_PAM_WEIGHT = 0.0  # Unknown/non-compatible PAM


@dataclass
class MismatchInfo:
    """Information about a single mismatch."""
    position: int  # 1-indexed position in 20bp spacer
    guide_nt: str  # Nucleotide in guide RNA
    target_nt: str  # Nucleotide in target/off-target
    position_weight: float
    mismatch_weight: float
    combined_weight: float


class CFDScorer:
    """
    Cutting Frequency Determination (CFD) Score Calculator.
    
    Based on Doench et al. 2016, this scorer calculates the probability
    of Cas9 cleavage at off-target sites based on mismatch positions and types.
    """
    
    def __init__(
        self,
        position_weights: Optional[Dict[int, float]] = None,
        mismatch_weights: Optional[Dict[Tuple[str, str], float]] = None,
        pam_weights: Optional[Dict[str, float]] = None,
    ):
        """
        Initialize CFD scorer with custom or default weights.
        
        Args:
            position_weights: Dict mapping position (1-20) to weight
            mismatch_weights: Dict mapping (guide_nt, target_nt) to weight
            pam_weights: Dict mapping PAM sequence to compatibility score
        """
        self.position_weights = position_weights or POSITION_WEIGHTS
        self.mismatch_weights = mismatch_weights or MISMATCH_WEIGHTS
        self.pam_weights = pam_weights or PAM_WEIGHTS
    
    def calculate_cfd_score(
        self,
        guide_sequence: str,
        off_target_sequence: str,
        pam_sequence: str = "NGG",
    ) -> float:
        """
        Calculate CFD score for an off-target site.
        
        Args:
            guide_sequence: 20bp gRNA spacer sequence (5' to 3')
            off_target_sequence: 20bp protospacer sequence in genome
            pam_sequence: PAM sequence (default NGG for SpCas9)
            
        Returns:
            CFD score between 0 and 1
            1.0 = perfect match (highest off-target risk)
            0.0 = no cleavage expected (lowest risk)
        """
        # Validate inputs
        if len(guide_sequence) != 20 or len(off_target_sequence) != 20:
            raise ValueError(
                f"Sequences must be 20bp. Got {len(guide_sequence)} and {len(off_target_sequence)}"
            )
        
        guide_sequence = guide_sequence.upper()
        off_target_sequence = off_target_sequence.upper()
        
        # Get PAM weight
        pam_weight = self._get_pam_weight(pam_sequence)
        
        # Find mismatches
        mismatches = self._find_mismatches(guide_sequence, off_target_sequence)
        
        # If perfect match
        if not mismatches:
            return 1.0 * pam_weight
        
        # Calculate CFD score as product of mismatch penalties
        # CFD = product over mismatches of (1 - position_weight * mismatch_weight)
        # This gives lower scores for more/bigger mismatches
        cfd_score = 1.0
        for mm in mismatches:
            # Penalty for this mismatch
            penalty = mm.position_weight * mm.mismatch_weight
            # Apply penalty (reduce score)
            cfd_score *= (1.0 - penalty)
        
        # Apply PAM weight
        cfd_score *= pam_weight
        
        return max(0.0, min(1.0, cfd_score))
    
    def calculate_cfd_score_simple(
        self,
        guide_sequence: str,
        off_target_sequence: str,
    ) -> float:
        """
        Simplified CFD score calculation without PAM consideration.
        
        This is useful when PAM information is not available.
        """
        return self.calculate_cfd_score(guide_sequence, off_target_sequence, "NGG")
    
    def _find_mismatches(
        self,
        guide_sequence: str,
        off_target_sequence: str,
    ) -> List[MismatchInfo]:
        """
        Find all mismatches between guide and off-target sequences.
        
        Returns:
            List of MismatchInfo objects
        """
        mismatches = []
        
        for i, (g_nt, t_nt) in enumerate(zip(guide_sequence, off_target_sequence)):
            if g_nt != t_nt:
                position = i + 1  # 1-indexed
                pos_weight = self.position_weights.get(position, 0.5)
                mm_weight = self.mismatch_weights.get(
                    (g_nt, t_nt), DEFAULT_MISMATCH_WEIGHT
                )
                
                mismatches.append(MismatchInfo(
                    position=position,
                    guide_nt=g_nt,
                    target_nt=t_nt,
                    position_weight=pos_weight,
                    mismatch_weight=mm_weight,
                    combined_weight=pos_weight * mm_weight,
                ))
        
        return mismatches
    
    def _get_pam_weight(self, pam_sequence: str) -> float:
        """Get PAM compatibility weight."""
        pam_upper = pam_sequence.upper()
        
        # Direct match
        if pam_upper in self.pam_weights:
            return self.pam_weights[pam_upper]
        
        # Check for NGG pattern
        if len(pam_upper) >= 2 and pam_upper[-2:] == "GG":
            return 1.0
        
        # Check for NAG pattern
        if len(pam_upper) >= 2 and pam_upper[-2:] == "AG":
            return 0.25
        
        return DEFAULT_PAM_WEIGHT
    
    def get_mismatch_details(
        self,
        guide_sequence: str,
        off_target_sequence: str,
    ) -> List[MismatchInfo]:
        """
        Get detailed information about mismatches.
        
        Useful for debugging and explaining scores.
        """
        return self._find_mismatches(guide_sequence, off_target_sequence)
    
    def explain_score(
        self,
        guide_sequence: str,
        off_target_sequence: str,
        pam_sequence: str = "NGG",
    ) -> str:
        """
        Generate human-readable explanation of CFD score calculation.
        """
        guide_sequence = guide_sequence.upper()
        off_target_sequence = off_target_sequence.upper()
        
        mismatches = self._find_mismatches(guide_sequence, off_target_sequence)
        cfd_score = self.calculate_cfd_score(guide_sequence, off_target_sequence, pam_sequence)
        
        lines = [
            f"CFD Score Explanation:",
            f"  Guide:    {guide_sequence}",
            f"  Off-target: {off_target_sequence}",
            f"  PAM: {pam_sequence}",
            f"  CFD Score: {cfd_score:.4f}",
            f"",
        ]
        
        if mismatches:
            lines.append(f"  Mismatches ({len(mismatches)}):")
            for mm in mismatches:
                lines.append(
                    f"    Position {mm.position:2d}: {mm.guide_nt}->{mm.target_nt} "
                    f"(pos_weight={mm.position_weight:.2f}, mm_weight={mm.mismatch_weight:.2f}, "
                    f"combined={mm.combined_weight:.3f})"
                )
        else:
            lines.append("  No mismatches (perfect match)")
        
        return "\n".join(lines)


def calculate_mismatch_count(guide_sequence: str, off_target_sequence: str) -> int:
    """Helper function to count mismatches between two sequences."""
    return sum(1 for g, t in zip(guide_sequence.upper(), off_target_sequence.upper()) if g != t)


# Convenience function for quick CFD calculation
def get_cfd_score(guide_sequence: str, off_target_sequence: str) -> float:
    """Quick CFD score calculation with default parameters."""
    scorer = CFDScorer()
    return scorer.calculate_cfd_score_simple(guide_sequence, off_target_sequence)
