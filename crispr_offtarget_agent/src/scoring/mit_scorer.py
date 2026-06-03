"""
MIT/Hsu-Zhang Off-Target Scoring System

Based on Hsu et al. 2013 (Nature Biotechnology):
"DNA targeting specificity of RNA-guided Cas9 nucleases"

The MIT score estimates the likelihood that SpCas9 will cleave at an off-target site
based on the number, position, and identity of mismatches between the sgRNA and the
genomic target site.

Key insight: PAM-proximal mismatches (positions 13-20) are far more destabilizing
than PAM-distal mismatches (positions 1-8). The seed region (positions 9-12) 
represents a transition zone.

The score ranges from 0 (no cleavage expected) to 1 (perfect match, highest risk).
"""

from typing import List, Tuple, Dict, Optional, Union
from dataclasses import dataclass, field
import math


# ──────────────────────────────────────────────────────────────────
# Position-specific weights derived from Hsu et al. 2013
# These weights reflect the importance of each position for
# Cas9:sgRNA:DNA complex stability.
#
# PAM-distal (1-8):     Low weight   — mismatches tolerated
# Seed transition (9-12): Mod weight   — partial destabilization  
# PAM-proximal (13-20):  High weight  — mismatches strongly disrupt
# ──────────────────────────────────────────────────────────────────

MIT_POSITION_WEIGHTS: Dict[int, float] = {
    1:  0.000,   # Highly tolerant of mismatches
    2:  0.000,
    3:  0.000,
    4:  0.000,
    5:  0.005,
    6:  0.005,
    7:  0.010,
    8:  0.010,
    9:  0.050,   # Seed transition begins
    10: 0.100,
    11: 0.150,
    12: 0.200,
    13: 0.400,   # PAM-proximal — mismatches here are critical
    14: 0.500,
    15: 0.600,
    16: 0.700,
    17: 0.800,
    18: 0.900,
    19: 0.950,
    20: 1.000,   # Immediately adjacent to PAM — most critical
}

# Alternative / legacy weight set (original Hsu 2013 with simpler profile)
MIT_POSITION_WEIGHTS_ALT: Dict[int, float] = {
    1:  0.00,
    2:  0.00,
    3:  0.00,
    4:  0.00,
    5:  0.00,
    6:  0.01,
    7:  0.01,
    8:  0.02,
    9:  0.04,
    10: 0.08,
    11: 0.16,
    12: 0.32,
    13: 0.40,
    14: 0.50,
    15: 0.60,
    16: 0.70,
    17: 0.80,
    18: 0.90,
    19: 0.95,
    20: 1.00,
}

# Mismatch identity penalties — transversions are worse than transitions
# Based on the observation that rG:dT wobble pairs are more stable
MIT_MISMATCH_PENALTIES: Dict[Tuple[str, str], float] = {
    # Transitions (purine↔purine or pyrimidine↔pyrimidine) — less severe
    ('A', 'G'): 0.6, ('G', 'A'): 0.6,
    ('C', 'T'): 0.5, ('T', 'C'): 0.5,
    
    # Transversions — more severe
    ('A', 'C'): 0.9, ('C', 'A'): 0.9,
    ('A', 'T'): 0.8, ('T', 'A'): 0.8,
    ('G', 'C'): 0.9, ('C', 'G'): 0.9,
    ('G', 'T'): 0.7, ('T', 'G'): 0.7,
}

# Default mismatch penalty for pairs not explicitly listed
MIT_DEFAULT_MISMATCH_PENALTY: float = 0.8

# DNA/RNA bulge penalties (insertions/deletions relative to guide)
MIT_BULGE_PENALTY: float = 0.85

# Minimum score before treating as effectively zero activity
MIT_MIN_SCORE: float = 1e-6


@dataclass
class MITMismatchDetail:
    """Detailed information about a single mismatch for MIT scoring."""
    position: int          # 1-indexed in the 20-nt spacer
    guide_nt: str          # Nucleotide in the sgRNA
    target_nt: str         # Nucleotide in the genomic target
    position_weight: float # How critical this position is
    mismatch_penalty: float # How destabilizing this base change is
    contribution: float    # position_weight * (1 - mismatch_penalty) — survival factor


class MITScorer:
    """
    MIT/Hsu-Zhang off-target scoring system.
    
    Estimates the probability that SpCas9 will cleave a given off-target
    site based on mismatch count, position, and identity.
    
    The algorithm:
      1. For each mismatch, compute survival = 1 - (pos_weight × mismatch_penalty)
      2. MIT score = product of all survival factors
      3. Apply bulge penalties for indels
      4. Clamp to [0, 1]
    
    A score of 1.0 means perfect match (certain cleavage).
    A score near 0 means cleavage is vanishingly unlikely.
    """
    
    def __init__(
        self,
        position_weights: Optional[Dict[int, float]] = None,
        mismatch_penalties: Optional[Dict[Tuple[str, str], float]] = None,
        bulge_penalty: float = MIT_BULGE_PENALTY,
        use_alt_weights: bool = False,
    ):
        """
        Initialize MIT scorer.
        
        Args:
            position_weights: Custom position weight dict (1-20 → float).
            mismatch_penalties: Custom mismatch penalty dict.
            bulge_penalty: Penalty factor for RNA/DNA bulges (0-1).
            use_alt_weights: If True, use MIT_POSITION_WEIGHTS_ALT.
        """
        if position_weights is not None:
            self.position_weights = position_weights
        elif use_alt_weights:
            self.position_weights = MIT_POSITION_WEIGHTS_ALT
        else:
            self.position_weights = MIT_POSITION_WEIGHTS
        
        self.mismatch_penalties = mismatch_penalties or MIT_MISMATCH_PENALTIES
        self.bulge_penalty = bulge_penalty
    
    def calculate_mit_score(
        self,
        guide_sequence: str,
        off_target_sequence: str,
        has_bulge: bool = False,
        bulge_count: int = 0,
    ) -> float:
        """
        Calculate MIT off-target score.
        
        Args:
            guide_sequence: 20-nt sgRNA spacer (5'→3').
            off_target_sequence: 20-nt genomic protospacer.
            has_bulge: Whether an RNA/DNA bulge (indel) is present.
            bulge_count: Number of bulge positions.
            
        Returns:
            MIT score in [0, 1].
            
        Raises:
            ValueError: If sequences are not 20 nt long.
        """
        guide_seq = guide_sequence.upper()
        target_seq = off_target_sequence.upper()
        
        if len(guide_seq) != 20 or len(target_seq) != 20:
            raise ValueError(
                f"Both sequences must be 20 nt. "
                f"Got guide={len(guide_seq)}, target={len(target_seq)}"
            )
        
        # Find all mismatches
        mismatches = self._find_mismatches(guide_seq, target_seq)
        
        # Perfect match → score = 1.0
        if not mismatches:
            score = 1.0
            if has_bulge:
                score *= self.bulge_penalty ** bulge_count
            return max(0.0, min(1.0, score))
        
        # Compute survival factor for each mismatch
        # survival_i = 1 - (pos_weight_i × mismatch_penalty_i)
        # MIT score = product of all survival factors
        score = 1.0
        for mm in mismatches:
            survival = 1.0 - (mm.position_weight * mm.mismatch_penalty)
            survival = max(0.0, survival)  # can't go negative
            score *= survival
        
        # Apply bulge penalties
        if has_bulge and bulge_count > 0:
            score *= self.bulge_penalty ** bulge_count
        
        # Clamp and return
        return max(0.0, min(1.0, score))
    
    def get_mismatch_details(
        self,
        guide_sequence: str,
        off_target_sequence: str,
    ) -> List[MITMismatchDetail]:
        """
        Get detailed breakdown of every mismatch.
        
        Args:
            guide_sequence: 20-nt sgRNA spacer.
            off_target_sequence: 20-nt genomic protospacer.
            
        Returns:
            List of MITMismatchDetail objects.
        """
        guide_seq = guide_sequence.upper()
        target_seq = off_target_sequence.upper()
        
        return self._find_mismatches(guide_seq, target_seq)
    
    def explain_score(
        self,
        guide_sequence: str,
        off_target_sequence: str,
        has_bulge: bool = False,
        bulge_count: int = 0,
    ) -> str:
        """
        Generate a human-readable explanation of the MIT score calculation.
        
        Args:
            guide_sequence: 20-nt sgRNA spacer.
            off_target_sequence: 20-nt genomic protospacer.
            has_bulge: Whether bulges are present.
            bulge_count: Number of bulge positions.
            
        Returns:
            Multi-line explanation string.
        """
        guide_seq = guide_sequence.upper()
        target_seq = off_target_sequence.upper()
        
        mismatches = self._find_mismatches(guide_seq, target_seq)
        score = self.calculate_mit_score(
            guide_seq, target_seq, has_bulge, bulge_count
        )
        
        lines = [
            "═" * 62,
            "  MIT Off-Target Score Explanation",
            "═" * 62,
            f"  Guide RNA:       {guide_seq}",
            f"  Off-Target DNA:  {target_seq}",
            f"  Mismatches:      {len(mismatches)}",
        ]
        
        if has_bulge:
            lines.append(f"  Bulges:          {bulge_count}")
        
        lines.append(f"  MIT Score:       {score:.6f}")
        lines.append("")
        
        if not mismatches:
            lines.append("  ✓ Perfect match — no mismatches detected.")
        else:
            # Color-code the alignment
            alignment = "  Alignment:       "
            for i, (g, t) in enumerate(zip(guide_seq, target_seq)):
                if g == t:
                    alignment += "|"
                else:
                    alignment += "·"
            lines.append(f"  Guide:           {guide_seq}")
            lines.append(alignment)
            lines.append(f"  Target:          {target_seq}")
            lines.append("")
            lines.append(f"  Mismatch Details ({len(mismatches)}):")
            lines.append(f"  {'Pos':<5} {'G→T':<6} {'PosWt':<8} {'Penalty':<9} {'Survival':<10} {'Region'}")
            lines.append(f"  {'-'*5} {'-'*6} {'-'*8} {'-'*9} {'-'*10} {'-'*15}")
            
            for mm in mismatches:
                survival = max(0.0, 1.0 - mm.position_weight * mm.mismatch_penalty)
                region = _classify_position(mm.position)
                lines.append(
                    f"  {mm.position:<5} "
                    f"{mm.guide_nt}→{mm.target_nt:<4} "
                    f"{mm.position_weight:<8.3f} "
                    f"{mm.mismatch_penalty:<9.3f} "
                    f"{survival:<10.6f} "
                    f"{region}"
                )
            
            # Show score computation
            lines.append("")
            lines.append("  Score computation (product of survival factors):")
            factors = []
            for mm in mismatches:
                survival = max(0.0, 1.0 - mm.position_weight * mm.mismatch_penalty)
                factors.append(f"{survival:.6f}")
            lines.append(f"    MIT = {' × '.join(factors)}")
            if has_bulge:
                lines.append(f"         × {self.bulge_penalty}^{bulge_count} (bulge penalty)")
            lines.append(f"        = {score:.6f}")
        
        # Risk interpretation
        lines.append("")
        lines.append("  Risk Interpretation:")
        if score > 0.5:
            lines.append("    ⚠ HIGH RISK — Strong cleavage probability")
        elif score > 0.1:
            lines.append("    ⚡ MEDIUM RISK — Moderate cleavage probability")
        elif score > MIT_MIN_SCORE:
            lines.append("    ✓ LOW RISK — Weak cleavage probability")
        else:
            lines.append("    ✓ NEGLIGIBLE — Cleavage extremely unlikely")
        
        lines.append("═" * 62)
        
        return "\n".join(lines)
    
    # ── internal helpers ──────────────────────────────────────────
    
    def _find_mismatches(
        self,
        guide_seq: str,
        target_seq: str,
    ) -> List[MITMismatchDetail]:
        """Find and characterize all mismatches."""
        mismatches = []
        
        for i, (g_nt, t_nt) in enumerate(zip(guide_seq, target_seq)):
            if g_nt == t_nt:
                continue
            
            position = i + 1  # 1-indexed
            pos_weight = self.position_weights.get(position, 0.5)
            
            # Look up mismatch penalty; default if not found
            mm_penalty = self.mismatch_penalties.get(
                (g_nt, t_nt), MIT_DEFAULT_MISMATCH_PENALTY
            )
            
            # Contribution = survival factor = 1 - pos_weight × mm_penalty
            contribution = max(0.0, 1.0 - pos_weight * mm_penalty)
            
            mismatches.append(MITMismatchDetail(
                position=position,
                guide_nt=g_nt,
                target_nt=t_nt,
                position_weight=pos_weight,
                mismatch_penalty=mm_penalty,
                contribution=contribution,
            ))
        
        return mismatches
    
    def get_name(self) -> str:
        """Return scorer name."""
        return "MIT/Hsu-Zhang (2013)"


def _classify_position(pos: int) -> str:
    """Classify a spacer position for human-readable output."""
    if pos <= 8:
        return "PAM-distal"
    elif pos <= 12:
        return "Seed transition"
    else:
        return "PAM-proximal ★"


# ── Convenience function ──────────────────────────────────────────

def get_mit_score(
    guide_sequence: str,
    off_target_sequence: str,
    has_bulge: bool = False,
    bulge_count: int = 0,
) -> float:
    """
    Quick MIT score calculation with default parameters.
    
    Args:
        guide_sequence: 20-nt sgRNA spacer.
        off_target_sequence: 20-nt genomic target.
        has_bulge: Whether RNA/DNA bulge present.
        bulge_count: Number of bulge positions.
        
    Returns:
        MIT score in [0, 1].
    """
    scorer = MITScorer()
    return scorer.calculate_mit_score(
        guide_sequence, off_target_sequence, has_bulge, bulge_count
    )
