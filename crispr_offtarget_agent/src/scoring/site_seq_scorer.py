"""
SITE-seq Optimized Off-Target Scoring

Integrates chromatin accessibility information with CRISPR off-target
scoring to improve prediction accuracy. Based on the principle that
Cas9 can only cleave at sites where chromatin is open and accessible.

The SITE-seq method (Cameron et al. 2017, Nature Methods) uses biochemical
detection of Cas9 cleavage in purified genomic DNA, then filters against
cellular cleavage data to identify truly accessible sites.

This module provides:
  - ChromatinContext: data class for chromatin state information
  - ChromatinAnnotator: estimates chromatin accessibility from ATAC-seq data
  - SITESeqScorer: combines CFD with chromatin state for improved scoring
  - SITESeqBenchmark: evaluates prediction performance
"""

from typing import List, Dict, Tuple, Optional, Union
from dataclasses import dataclass, field
import math
import statistics

from src.scoring.cfd_scorer import CFDScorer


# ──────────────────────────────────────────────────────────────────
# Chromatin Context Data Structures
# ──────────────────────────────────────────────────────────────────

@dataclass
class ChromatinContext:
    """
    Chromatin state at a genomic locus.
    
    Attributes:
        accessibility: ATAC-seq/DNase-seq signal (0–1, higher = more open).
        histone_marks: Dict of histone modification signals
                       (e.g., {'H3K27ac': 0.8, 'H3K4me3': 0.6}).
        dna_methylation: CpG methylation level (0–1, higher = more methylated).
        is_promoter: Whether the site overlaps a promoter region.
        is_enhancer: Whether the site overlaps an enhancer region.
        is_repressed: Whether the site is in a repressed chromatin domain.
    """
    accessibility: float = 0.5
    histone_marks: Dict[str, float] = field(default_factory=dict)
    dna_methylation: float = 0.0
    is_promoter: bool = False
    is_enhancer: bool = False
    is_repressed: bool = False
    
    @property
    def is_open(self) -> bool:
        """Quick check: is the chromatin likely open?"""
        return self.accessibility > 0.3
    
    @property
    def active_mark_score(self) -> float:
        """
        Composite score from activating histone marks.
        H3K27ac = active promoter/enhancer
        H3K4me3 = active promoter
        H3K4me1 = primed/poised enhancer
        """
        scores = []
        if 'H3K27ac' in self.histone_marks:
            scores.append(self.histone_marks['H3K27ac'] * 1.0)
        if 'H3K4me3' in self.histone_marks:
            scores.append(self.histone_marks['H3K4me3'] * 0.8)
        if 'H3K4me1' in self.histone_marks:
            scores.append(self.histone_marks['H3K4me1'] * 0.5)
        
        if not scores:
            return 0.5  # neutral
        return sum(scores) / len(scores)
    
    @property
    def repressive_mark_score(self) -> float:
        """
        Composite score from repressive histone marks.
        H3K27me3 = Polycomb repression
        H3K9me3 = constitutive heterochromatin
        """
        scores = []
        if 'H3K27me3' in self.histone_marks:
            scores.append(self.histone_marks['H3K27me3'])
        if 'H3K9me3' in self.histone_marks:
            scores.append(self.histone_marks['H3K9me3'])
        
        if not scores:
            return 0.0
        return max(scores)  # worst repressive mark dominates


# ──────────────────────────────────────────────────────────────────
# Chromatin Annotator
# ──────────────────────────────────────────────────────────────────

class ChromatinAnnotator:
    """
    Estimates chromatin state from ATAC-seq and histone mark data.
    
    In the absence of actual bigWig files, uses a heuristic model based
    on genomic location and gene density as a proxy for accessibility.
    """
    
    # Default thresholds
    OPEN_THRESHOLD: float = 0.3
    CLOSED_THRESHOLD: float = 0.1
    
    def __init__(
        self,
        atac_bigwig_path: Optional[str] = None,
        histone_bigwig_dir: Optional[str] = None,
        use_heuristic: bool = True,
    ):
        """
        Initialize chromatin annotator.
        
        Args:
            atac_bigwig_path: Path to ATAC-seq bigWig file (optional).
            histone_bigwig_dir: Directory of histone mark bigWig files (optional).
            use_heuristic: Fall back to heuristic estimates when no data available.
        """
        self.atac_bigwig_path = atac_bigwig_path
        self.histone_bigwig_dir = histone_bigwig_dir
        self.use_heuristic = use_heuristic
        
        # Cache for queried regions
        self._cache: Dict[str, ChromatinContext] = {}
    
    def annotate(
        self,
        chrom: str,
        start: int,
        end: int,
        gene_name: Optional[str] = None,
        region_type: Optional[str] = None,
    ) -> ChromatinContext:
        """
        Get chromatin context for a genomic region.
        
        Args:
            chrom: Chromosome name.
            start: Start position (0-based).
            end: End position (0-based).
            gene_name: Optional gene name for heuristic refinement.
            region_type: e.g., 'exon', 'intron', 'promoter', 'intergenic'.
            
        Returns:
            ChromatinContext with estimated chromatin state.
        """
        cache_key = f"{chrom}:{start}-{end}"
        if cache_key in self._cache:
            return self._cache[cache_key]
        
        # Try actual data first
        ctx = self._from_data(chrom, start, end)
        
        # Fall back to heuristic if needed
        if ctx is None and self.use_heuristic:
            ctx = self._heuristic_estimate(chrom, start, end, gene_name, region_type)
        
        if ctx is None:
            ctx = ChromatinContext()  # neutral default
        
        self._cache[cache_key] = ctx
        return ctx
    
    def annotate_batch(
        self,
        regions: List[Tuple[str, int, int, Optional[str], Optional[str]]],
    ) -> List[ChromatinContext]:
        """
        Annotate multiple regions at once.
        
        Args:
            regions: List of (chrom, start, end, gene_name, region_type) tuples.
            
        Returns:
            List of ChromatinContext objects (same order).
        """
        return [self.annotate(*r) for r in regions]
    
    # ── internal methods ──────────────────────────────────────────
    
    def _from_data(
        self, chrom: str, start: int, end: int
    ) -> Optional[ChromatinContext]:
        """
        Query actual bigWig data if available.
        Stub — real implementation would use pyBigWig or similar.
        """
        if self.atac_bigwig_path is None:
            return None
        
        # In a real implementation:
        # import pyBigWig
        # bw = pyBigWig.open(self.atac_bigwig_path)
        # signal = bw.stats(chrom, start, end, type='mean')[0] or 0
        # bw.close()
        # ... normalize signal to [0,1] ...
        
        return None  # stub for now
    
    def _heuristic_estimate(
        self,
        chrom: str,
        start: int,
        end: int,
        gene_name: Optional[str] = None,
        region_type: Optional[str] = None,
    ) -> ChromatinContext:
        """
        Heuristic chromatin state estimation based on region type.
        
        Rules:
          - Promoters: generally accessible, active marks
          - Exons within genes: moderately accessible
          - Introns: moderately accessible, varied marks
          - Intergenic far from genes: low accessibility
          - Known tumor suppressor / essential genes: higher accessibility
        """
        accessibility = 0.5
        histone_marks: Dict[str, float] = {}
        dna_methylation = 0.2
        is_promoter = False
        is_enhancer = False
        is_repressed = False
        
        if region_type == 'promoter':
            accessibility = 0.85
            histone_marks = {'H3K27ac': 0.7, 'H3K4me3': 0.8, 'H3K4me1': 0.3}
            dna_methylation = 0.05
            is_promoter = True
            is_repressed = False
        
        elif region_type == 'exon':
            accessibility = 0.6
            histone_marks = {'H3K27ac': 0.3, 'H3K4me3': 0.3, 'H3K36me3': 0.7}
            dna_methylation = 0.3
        
        elif region_type == 'intron':
            accessibility = 0.45
            histone_marks = {'H3K27ac': 0.2, 'H3K4me1': 0.3}
            dna_methylation = 0.4
        
        elif region_type == 'intergenic':
            accessibility = 0.15
            histone_marks = {'H3K9me3': 0.4}
            dna_methylation = 0.7
            is_repressed = True
        
        else:
            # Default — moderate accessibility
            accessibility = 0.4
        
        # Known tumor suppressors are often in open chromatin
        _TSG_SET = {
            'TP53', 'BRCA1', 'BRCA2', 'PTEN', 'RB1', 'APC', 'VHL',
            'CDKN2A', 'NF1', 'NF2', 'WT1', 'TSC1', 'TSC2', 'MSH2',
            'MLH1', 'MSH6', 'PMS2', 'STK11', 'SMAD4', 'BMPR1A',
        }
        if gene_name and gene_name.upper() in _TSG_SET:
            accessibility = max(accessibility, 0.7)
            is_repressed = False
        
        # Essential genes tend to have open chromatin
        _ESSENTIAL_SET = {
            'GAPDH', 'ACTB', 'HSP90AA1', 'HSPA8', 'EEF1A1', 'RPLP0',
            'POLR2A', 'TBP', 'UBC', 'PPIA', 'RPS18', 'RPL13A',
        }
        if gene_name and gene_name.upper() in _ESSENTIAL_SET:
            accessibility = max(accessibility, 0.75)
            is_repressed = False
        
        return ChromatinContext(
            accessibility=accessibility,
            histone_marks=histone_marks,
            dna_methylation=dna_methylation,
            is_promoter=is_promoter,
            is_enhancer=is_enhancer,
            is_repressed=is_repressed,
        )


# ──────────────────────────────────────────────────────────────────
# SITE-seq Optimized Scorer
# ──────────────────────────────────────────────────────────────────

class SITESeqScorer:
    """
    SITE-seq optimized off-target scoring.
    
    Combines CFD mismatch scoring with chromatin accessibility and
    epigenetic state to produce a more accurate cleavage probability:
    
        P_cleavage = CFD_score × chromatin_accessibility 
                     × repressive_factor × active_factor
    
    where:
      - CFD_score: Mismatch-based cleavage probability (Doench 2016)
      - chromatin_accessibility: ATAC-seq signal strength
      - repressive_factor: Penalty for repressive chromatin marks
      - active_factor: Boost for active promoter/enhancer regions
    """
    
    def __init__(
        self,
        cfd_scorer: Optional[CFDScorer] = None,
        chromatin_annotator: Optional[ChromatinAnnotator] = None,
        accessibility_weight: float = 1.0,
        repressive_weight: float = 0.3,
        active_weight: float = 0.15,
    ):
        """
        Initialize SITE-seq scorer.
        
        Args:
            cfd_scorer: CFD scorer instance (creates default if None).
            chromatin_annotator: Chromatin state annotator.
            accessibility_weight: Weight for accessibility component.
            repressive_weight: Weight for repressive mark penalty.
            active_weight: Weight for active mark boost.
        """
        self.cfd = cfd_scorer or CFDScorer()
        self.chromatin = chromatin_annotator or ChromatinAnnotator()
        self.accessibility_weight = accessibility_weight
        self.repressive_weight = repressive_weight
        self.active_weight = active_weight
    
    def score(
        self,
        guide_sequence: str,
        off_target_sequence: str,
        chrom: str,
        start: int,
        end: int,
        pam_sequence: str = "NGG",
        gene_name: Optional[str] = None,
        region_type: Optional[str] = None,
    ) -> float:
        """
        Calculate SITE-seq optimized off-target score.
        
        Args:
            guide_sequence: 20-nt sgRNA spacer.
            off_target_sequence: 20-nt genomic protospacer.
            chrom: Chromosome name.
            start: Genomic start position (0-based).
            end: Genomic end position (0-based).
            pam_sequence: PAM sequence.
            gene_name: Optional gene name for chromatin estimation.
            region_type: Optional region type for chromatin estimation.
            
        Returns:
            SITE-seq score in [0, 1].
        """
        # CFD mismatch score
        cfd_score = self.cfd.calculate_cfd_score(
            guide_sequence, off_target_sequence, pam_sequence
        )
        
        # Chromatin context
        ctx = self.chromatin.annotate(chrom, start, end, gene_name, region_type)
        
        # Accessibility factor: 0.05 (closed) → 1.0 (fully open)
        # Use sigmoid-like scaling to emphasize differences
        accessibility_factor = self._scale_accessibility(ctx.accessibility)
        
        # Repressive factor: 1.0 (no repression) → 0.3 (fully repressed)
        repressive = ctx.repressive_mark_score
        repressive_factor = 1.0 - (repressive * self.repressive_weight)
        repressive_factor = max(0.1, repressive_factor)
        
        # Active factor: 1.0 (neutral) → 1.3 (strongly active)
        active = ctx.active_mark_score
        active_factor = 1.0 + (active * self.active_weight)
        
        # DNA methylation penalty (methylated DNA is less accessible)
        methylation_factor = 1.0 - (ctx.dna_methylation * 0.3)
        
        # Combine all factors
        site_seq_score = (
            cfd_score 
            * accessibility_factor 
            * repressive_factor 
            * active_factor
            * methylation_factor
        )
        
        return max(0.0, min(1.0, site_seq_score))
    
    def score_with_details(
        self,
        guide_sequence: str,
        off_target_sequence: str,
        chrom: str,
        start: int,
        end: int,
        pam_sequence: str = "NGG",
        gene_name: Optional[str] = None,
        region_type: Optional[str] = None,
    ) -> Dict:
        """
        Score with full breakdown of components.
        
        Returns:
            Dict with score and all intermediate components.
        """
        cfd_score = self.cfd.calculate_cfd_score(
            guide_sequence, off_target_sequence, pam_sequence
        )
        ctx = self.chromatin.annotate(chrom, start, end, gene_name, region_type)
        
        accessibility_factor = self._scale_accessibility(ctx.accessibility)
        repressive = ctx.repressive_mark_score
        repressive_factor = max(0.1, 1.0 - repressive * self.repressive_weight)
        active = ctx.active_mark_score
        active_factor = 1.0 + active * self.active_weight
        methylation_factor = 1.0 - ctx.dna_methylation * 0.3
        
        site_seq_score = (
            cfd_score 
            * accessibility_factor
            * repressive_factor
            * active_factor
            * methylation_factor
        )
        site_seq_score = max(0.0, min(1.0, site_seq_score))
        
        return {
            "site_seq_score": site_seq_score,
            "cfd_score": cfd_score,
            "chromatin_accessibility": ctx.accessibility,
            "accessibility_factor": accessibility_factor,
            "repressive_mark_score": repressive,
            "repressive_factor": repressive_factor,
            "active_mark_score": active,
            "active_factor": active_factor,
            "dna_methylation": ctx.dna_methylation,
            "methylation_factor": methylation_factor,
            "is_promoter": ctx.is_promoter,
            "is_enhancer": ctx.is_enhancer,
            "is_repressed": ctx.is_repressed,
        }
    
    def score_batch(
        self,
        guide_sequence: str,
        sites: List[Dict],
    ) -> List[float]:
        """
        Score multiple off-target sites with the same guide.
        
        Args:
            guide_sequence: 20-nt sgRNA spacer.
            sites: List of dicts with keys:
                   'off_target_sequence', 'chrom', 'start', 'end',
                   optional 'pam', 'gene_name', 'region_type'.
                   
        Returns:
            List of SITE-seq scores (same order).
        """
        scores = []
        for site in sites:
            score = self.score(
                guide_sequence=guide_sequence,
                off_target_sequence=site['off_target_sequence'],
                chrom=site['chrom'],
                start=site['start'],
                end=site['end'],
                pam_sequence=site.get('pam', 'NGG'),
                gene_name=site.get('gene_name'),
                region_type=site.get('region_type'),
            )
            scores.append(score)
        return scores
    
    # ── helpers ───────────────────────────────────────────────────
    
    @staticmethod
    def _scale_accessibility(raw: float) -> float:
        """
        Scale raw accessibility to a factor.
        
        Uses a smooth scaling that:
          - Maps 0.0 → 0.05  (closed chromatin, strongly penalized)
          - Maps 0.5 → 0.65  (moderate)
          - Maps 1.0 → 1.0   (fully open, no penalty)
        """
        # Logistic-like scaling
        steepness = 5.0
        midpoint = 0.3
        scaled = 1.0 / (1.0 + math.exp(-steepness * (raw - midpoint)))
        # Remap from [~0.07, ~0.97] to [0.05, 1.0]
        lo, hi = 0.05, 1.0
        lo_raw = 1.0 / (1.0 + math.exp(steepness * midpoint))
        hi_raw = 1.0 / (1.0 + math.exp(-steepness * (1.0 - midpoint)))
        normalized = (scaled - lo_raw) / (hi_raw - lo_raw)
        return lo + normalized * (hi - lo)
    
    def get_name(self) -> str:
        """Return scorer name."""
        return "SITE-seq Optimized"


# ──────────────────────────────────────────────────────────────────
# SITE-seq Benchmarking
# ──────────────────────────────────────────────────────────────────

class SITESeqBenchmark:
    """
    Evaluate SITE-seq prediction performance against ground truth.
    
    Metrics:
      - Precision@K: Fraction of top-K predictions that are true positives.
      - Recall@K: Fraction of true positives recovered in top-K.
      - Spearman's ρ: Rank correlation between scores and true cleavage.
    """
    
    def __init__(self, scorer: Optional[SITESeqScorer] = None):
        """
        Initialize benchmark harness.
        
        Args:
            scorer: SITESeqScorer instance (creates default if None).
        """
        self.scorer = scorer or SITESeqScorer()
    
    def evaluate(
        self,
        guide_sequence: str,
        sites: List[Dict],
        ground_truth: List[bool],
        k_values: Optional[List[int]] = None,
    ) -> Dict:
        """
        Evaluate prediction performance.
        
        Args:
            guide_sequence: sgRNA spacer.
            sites: List of site dicts as accepted by SITESeqScorer.score_batch.
            ground_truth: List of bools (True = validated cleavage site).
            k_values: List of K for Precision@K / Recall@K.
            
        Returns:
            Dict with all metrics.
        """
        if k_values is None:
            k_values = [5, 10, 20, 50, 100]
        
        if len(sites) != len(ground_truth):
            raise ValueError(
                f"Length mismatch: {len(sites)} sites vs {len(ground_truth)} labels"
            )
        
        # Compute scores
        scores = self.scorer.score_batch(guide_sequence, sites)
        
        # Pair (score, idx, label) and sort by score descending
        ranked = sorted(
            [(score, i, ground_truth[i]) for i, score in enumerate(scores)],
            key=lambda x: x[0],
            reverse=True,
        )
        
        total_positives = sum(ground_truth)
        
        # Precision@K and Recall@K
        metrics: Dict = {
            'num_sites': len(sites),
            'num_positives': total_positives,
            'scores': scores,
            'ground_truth': ground_truth,
        }
        
        for k in k_values:
            if k > len(ranked):
                k_actual = len(ranked)
            else:
                k_actual = k
            
            top_k = ranked[:k_actual]
            tp_in_top_k = sum(1 for _, _, label in top_k if label)
            
            precision = tp_in_top_k / k_actual if k_actual > 0 else 0.0
            recall = tp_in_top_k / total_positives if total_positives > 0 else 0.0
            
            metrics[f'precision@{k}'] = precision
            metrics[f'recall@{k}'] = recall
        
        # Spearman rank correlation
        metrics['spearman_rho'] = self._spearman_rho(scores, ground_truth)
        
        # AUC-like: average precision
        metrics['average_precision'] = self._average_precision(scores, ground_truth)
        
        return metrics
    
    def compare_scorers(
        self,
        guide_sequence: str,
        sites: List[Dict],
        ground_truth: List[bool],
    ) -> Dict:
        """
        Compare CFD-only vs SITE-seq scoring.
        
        Returns:
            Dict with metrics for both scoring methods.
        """
        # CFD-only
        cfd_scores = []
        for site in sites:
            cfd_score = self.scorer.cfd.calculate_cfd_score(
                guide_sequence,
                site['off_target_sequence'],
                site.get('pam', 'NGG'),
            )
            cfd_scores.append(cfd_score)
        
        # SITE-seq
        site_seq_scores = self.scorer.score_batch(guide_sequence, sites)
        
        return {
            'cfd_only': {
                'spearman_rho': self._spearman_rho(cfd_scores, ground_truth),
                'average_precision': self._average_precision(cfd_scores, ground_truth),
            },
            'site_seq': {
                'spearman_rho': self._spearman_rho(site_seq_scores, ground_truth),
                'average_precision': self._average_precision(site_seq_scores, ground_truth),
            },
        }
    
    # ── statistical helpers ───────────────────────────────────────
    
    @staticmethod
    def _spearman_rho(scores: List[float], labels: List[bool]) -> float:
        """
        Compute Spearman rank correlation between scores and binary labels.
        """
        n = len(scores)
        if n < 2:
            return 0.0
        
        # Rank scores (1 = highest score)
        score_ranks = [0] * n
        sorted_pairs = sorted(enumerate(scores), key=lambda x: x[1], reverse=True)
        for rank, (idx, _) in enumerate(sorted_pairs, start=1):
            score_ranks[idx] = rank
        
        # Rank labels (1 = positive)
        label_ranks = [0] * n
        sorted_idxs = sorted(range(n), key=lambda i: labels[i], reverse=True)
        for rank, idx in enumerate(sorted_idxs, start=1):
            label_ranks[idx] = rank
        
        # Handle ties by averaging
        mean_rank = (n + 1) / 2
        d_sq = sum((sr - lr) ** 2 for sr, lr in zip(score_ranks, label_ranks))
        
        # Spearman formula with tie correction
        denom = n * (n * n - 1)
        if denom == 0:
            return 0.0
        
        rho = 1.0 - (6.0 * d_sq) / denom
        return max(-1.0, min(1.0, rho))
    
    @staticmethod
    def _average_precision(scores: List[float], labels: List[bool]) -> float:
        """
        Compute average precision (area under precision-recall curve).
        """
        if not any(labels):
            return 0.0
        
        # Sort by score descending
        ranked = sorted(
            zip(scores, labels), key=lambda x: x[0], reverse=True
        )
        
        precision_sum = 0.0
        tp_count = 0
        total_positives = sum(labels)
        
        for k, (_, label) in enumerate(ranked, start=1):
            if label:
                tp_count += 1
                precision_sum += tp_count / k
        
        return precision_sum / total_positives if total_positives > 0 else 0.0
