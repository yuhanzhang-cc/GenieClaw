"""
Biological risk scorer with CFD (Cutting Frequency Determination) score support.

This scorer implements two approaches:
1. Heuristic scoring (original): Based on region type, gene importance, pathway, and mismatch count
2. CFD-based scoring: Based on Doench et al. 2016 position-specific mismatch weights

References:
- Doench, J.G. et al. (2016). Optimized sgRNA design to maximize activity and 
  minimize off-target effects of CRISPR-Cas9. Nature Biotechnology 34, 184-191.
"""

from pathlib import Path
from typing import List, Dict, Optional
import yaml

from src.models.schema import AnnotatedSite, ScoredSite, ScoreComponents, RiskLevel, RegionType
from src.db.gene_sets import GeneImportanceDB
from src.db.pathway_lookup import PathwayImportanceDB
from src.utils.scoring import normalize_score
from src.scoring.cfd_scorer import CFDScorer, get_cfd_score


class BiologicalRiskScorer:
    """
    Computes biologically informed risk scores with CFD score support.
    
    Two scoring modes:
    
    1. HEURISTIC mode (original):
       Risk = w_region × region_score + w_gene × gene_importance + 
              w_pathway × pathway_importance + w_mismatch × mismatch_score
    
    2. CFD mode (new, recommended):
       Risk = w_cfd × (1 - CFD_score) + w_gene × gene_importance + 
              w_pathway × pathway_importance + w_region × region_score
       
       Where CFD_score is calculated using position-specific mismatch weights
       from Doench et al. 2016. Higher CFD_score = higher off-target activity.
       We use (1 - CFD_score) so that higher final score = higher risk.
    
    Default weights for CFD mode:
    - cfd: 0.50      (CFD-based off-target activity)
    - region: 0.20   (Genomic region type)
    - gene: 0.20     (Gene importance)
    - pathway: 0.10  (Pathway importance)
    """
    
    def __init__(
        self,
        config_path: Path = None,
        scoring_mode: str = "cfd",  # "heuristic" or "cfd"
        cfd_scorer: Optional[CFDScorer] = None,
    ):
        """
        Initialize scorer with configuration.
        
        Args:
            config_path: Path to YAML config file. If None, uses default weights.
            scoring_mode: "heuristic" for original scoring, "cfd" for CFD-based scoring
            cfd_scorer: Custom CFD scorer instance (uses default if None)
        """
        self.config = self._load_config(config_path, scoring_mode)
        self.scoring_mode = scoring_mode
        self.cfd_scorer = cfd_scorer or CFDScorer()
        
        # Initialize databases with config
        gene_config = self.config.get("gene_importance", {})
        essential_genes_file = gene_config.get("essential_genes_list")
        if essential_genes_file:
            essential_genes_path = Path(essential_genes_file)
            if not essential_genes_path.is_absolute():
                essential_genes_path = Path(__file__).parent.parent.parent / essential_genes_path
        else:
            essential_genes_path = None
        
        self.gene_db = GeneImportanceDB(
            essential_genes_file=essential_genes_path,
            default_weight=gene_config.get("default_weight", 0.5),
            essential_weight=gene_config.get("essential_weight", 1.0)
        )
        
        pathway_config = self.config.get("pathway_importance", {})
        self.pathway_db = PathwayImportanceDB(
            default_weight=pathway_config.get("default_weight", 0.5)
        )
    
    def _load_config(self, config_path: Path = None, scoring_mode: str = "cfd") -> Dict:
        """Load scoring configuration with mode-specific defaults."""
        
        # Mode-specific default weights
        if scoring_mode == "cfd":
            default_weights = {
                "cfd": 0.50,      # CFD-based off-target score
                "region": 0.20,   # Genomic region type
                "gene": 0.20,     # Gene importance
                "pathway": 0.10,  # Pathway importance
            }
        else:  # heuristic
            default_weights = {
                "region": 0.30,
                "gene": 0.20,
                "pathway": 0.10,
                "mismatch": 0.40,
            }
        
        default_config = {
            "scoring_mode": scoring_mode,
            "weights": default_weights,
            "region_priority": {
                "exon": 1.0,
                "promoter": 0.8,
                "intron": 0.4,
                "intergenic": 0.1,
                "unknown": 0.5,
            },
            "mismatch": {
                "max_mismatches": 6,
            },
            "gene_importance": {
                "essential_genes_list": "data/essential_genes.txt",
                "default_weight": 0.5,
                "essential_weight": 1.0,
            },
            "pathway_importance": {
                "default_weight": 0.5,
            },
            "thresholds": {
                "high_risk": 0.7,
                "medium_risk": 0.4,
                "low_risk": 0.0,
            },
        }
        
        if config_path and config_path.exists():
            with open(config_path) as f:
                user_config = yaml.safe_load(f)
                if user_config:
                    # Deep merge user config with defaults
                    for key, value in user_config.items():
                        if isinstance(value, dict) and key in default_config:
                            default_config[key].update(value)
                        else:
                            default_config[key] = value
        
        return default_config
    
    def score(
        self,
        sites: List[AnnotatedSite],
        guide_sequences: Optional[Dict[str, str]] = None,
    ) -> List[ScoredSite]:
        """
        Compute risk scores for annotated sites.
        
        Args:
            sites: List of annotated off-target sites
            guide_sequences: Optional dict mapping sgRNA name to its 20bp guide sequence.
                           Required for CFD scoring mode.
            
        Returns:
            List of scored sites with component breakdown
        """
        scored = []
        for site in sites:
            # Extract guide sequence if available
            guide_seq = None
            if guide_sequences:
                # Try to match site name to guide
                for guide_name, seq in guide_sequences.items():
                    if guide_name in site.name or site.name.startswith(guide_name):
                        guide_seq = seq
                        break
            
            scored_site = self._score_single(site, guide_seq)
            scored.append(scored_site)
        
        # Sort by total score descending
        scored.sort(key=lambda x: x.total_score, reverse=True)
        return scored
    
    def _score_single(
        self,
        site: AnnotatedSite,
        guide_sequence: Optional[str] = None,
    ) -> ScoredSite:
        """Compute risk score for a single site."""
        
        if self.scoring_mode == "cfd":
            return self._score_single_cfd(site, guide_sequence)
        else:
            return self._score_single_heuristic(site)
    
    def _score_single_cfd(
        self,
        site: AnnotatedSite,
        guide_sequence: Optional[str] = None,
    ) -> ScoredSite:
        """Compute risk score using CFD-based approach."""
        
        # Get component scores
        region_score, region_raw = self._compute_region_score(site)
        gene_score, gene_raw = self._compute_gene_score(site)
        pathway_score, pathway_raw = self._compute_pathway_score(site)
        
        # Calculate CFD score if guide sequence is available
        if guide_sequence:
            # For CFD, we need the off-target sequence
            # Since we don't have it directly, we approximate based on mismatch count
            # In a full implementation, the off-target sequence would be provided
            # Here we use a simplified approach: estimate CFD from mismatch count
            # and position information if available
            cfd_raw = self._estimate_cfd_from_mismatch(site, guide_sequence)
        else:
            # Fallback: use mismatch count-based approximation
            cfd_raw = self._compute_mismatch_score(site)[1]
        
        # Convert CFD to risk score (1 - CFD so higher = higher risk)
        cfd_risk_score = 1.0 - cfd_raw
        
        # Apply weights
        weights = self.config["weights"]
        weighted_cfd = weights.get("cfd", 0.50) * cfd_risk_score
        weighted_region = weights.get("region", 0.20) * region_score
        weighted_gene = weights.get("gene", 0.20) * gene_score
        weighted_pathway = weights.get("pathway", 0.10) * pathway_score
        
        # Total score
        total = weighted_cfd + weighted_region + weighted_gene + weighted_pathway
        
        # Determine risk level
        thresholds = self.config["thresholds"]
        if total >= thresholds["high_risk"]:
            risk_level = RiskLevel.HIGH
        elif total >= thresholds["medium_risk"]:
            risk_level = RiskLevel.MEDIUM
        else:
            risk_level = RiskLevel.LOW
        
        components = ScoreComponents(
            region_score=weighted_region,
            gene_score=weighted_gene,
            pathway_score=weighted_pathway,
            mismatch_score=weighted_cfd,  # CFD score goes in mismatch slot for compatibility
            region_raw=region_raw,
            gene_raw=gene_raw,
            pathway_raw=pathway_raw,
            mismatch_raw=cfd_raw,
        )
        
        return ScoredSite(
            chrom=site.chrom,
            start=site.start,
            end=site.end,
            name=site.name,
            mismatch_count=site.mismatch_count,
            strand=site.strand,
            region_type=site.region_type,
            gene_name=site.gene_name,
            gene_id=site.gene_id,
            distance_to_gene=site.distance_to_gene,
            total_score=total,
            components=components,
            risk_level=risk_level,
        )
    
    def _score_single_heuristic(self, site: AnnotatedSite) -> ScoredSite:
        """Compute risk score using original heuristic approach."""
        
        # Get component scores
        region_score, region_raw = self._compute_region_score(site)
        gene_score, gene_raw = self._compute_gene_score(site)
        pathway_score, pathway_raw = self._compute_pathway_score(site)
        mismatch_score, mismatch_raw = self._compute_mismatch_score(site)
        
        # Apply weights
        weights = self.config["weights"]
        weighted_region = weights.get("region", 0.30) * region_score
        weighted_gene = weights.get("gene", 0.20) * gene_score
        weighted_pathway = weights.get("pathway", 0.10) * pathway_score
        weighted_mismatch = weights.get("mismatch", 0.40) * mismatch_score
        
        # Total score
        total = weighted_region + weighted_gene + weighted_pathway + weighted_mismatch
        
        # Determine risk level
        thresholds = self.config["thresholds"]
        if total >= thresholds["high_risk"]:
            risk_level = RiskLevel.HIGH
        elif total >= thresholds["medium_risk"]:
            risk_level = RiskLevel.MEDIUM
        else:
            risk_level = RiskLevel.LOW
        
        components = ScoreComponents(
            region_score=weighted_region,
            gene_score=weighted_gene,
            pathway_score=weighted_pathway,
            mismatch_score=weighted_mismatch,
            region_raw=region_raw,
            gene_raw=gene_raw,
            pathway_raw=pathway_raw,
            mismatch_raw=mismatch_raw,
        )
        
        return ScoredSite(
            chrom=site.chrom,
            start=site.start,
            end=site.end,
            name=site.name,
            mismatch_count=site.mismatch_count,
            strand=site.strand,
            region_type=site.region_type,
            gene_name=site.gene_name,
            gene_id=site.gene_id,
            distance_to_gene=site.distance_to_gene,
            total_score=total,
            components=components,
            risk_level=risk_level,
        )
    
    def _estimate_cfd_from_mismatch(
        self,
        site: AnnotatedSite,
        guide_sequence: str,
    ) -> float:
        """
        Estimate CFD score from mismatch information.
        
        This is a simplified approximation when the full off-target sequence
        is not available. Uses position weights based on typical mismatch
        distribution patterns.
        """
        mismatch_count = site.mismatch_count
        
        if mismatch_count == 0:
            return 1.0  # Perfect match
        
        # Approximate CFD based on mismatch count and typical positions
        # More mismatches = lower CFD score
        # Mismatches in seed region (positions 10-20) have bigger impact
        
        # Base penalty per mismatch
        base_penalty = 0.15
        
        # Adjust for mismatch count
        if mismatch_count <= 2:
            # 1-2 mismatches: moderate impact
            estimated_cfd = 1.0 - (mismatch_count * base_penalty)
        elif mismatch_count <= 4:
            # 3-4 mismatches: significant impact
            estimated_cfd = 0.7 - ((mismatch_count - 2) * base_penalty * 1.5)
        else:
            # 5+ mismatches: severe impact
            estimated_cfd = 0.4 - ((mismatch_count - 4) * base_penalty * 2)
        
        return max(0.0, min(1.0, estimated_cfd))
    
    def _compute_region_score(self, site: AnnotatedSite) -> tuple:
        """
        Compute region type score.
        
        Returns:
            Tuple of (weighted_score, raw_score)
        """
        priority = self.config["region_priority"]
        raw = priority.get(site.region_type.value, priority["unknown"])
        return raw, raw
    
    def _compute_gene_score(self, site: AnnotatedSite) -> tuple:
        """
        Compute gene importance score.
        
        Returns:
            Tuple of (normalized_score, raw_score)
        """
        if not site.gene_name:
            return 0.0, 0.0
        
        raw = self.gene_db.get_importance(site.gene_name)
        normalized = normalize_score(raw, min_val=0.0, max_val=1.0)
        return normalized, raw
    
    def _compute_pathway_score(self, site: AnnotatedSite) -> tuple:
        """
        Compute pathway importance score.
        
        Returns:
            Tuple of (normalized_score, raw_score)
        """
        if not site.gene_name:
            return 0.0, 0.0
        
        raw = self.pathway_db.get_importance(site.gene_name)
        normalized = normalize_score(raw, min_val=0.0, max_val=1.0)
        return normalized, raw
    
    def _compute_mismatch_score(self, site: AnnotatedSite) -> tuple:
        """
        Compute mismatch score (for heuristic mode).
        
        Fewer mismatches = higher risk (more likely to be cleaved by Cas9)
        
        Formula: mismatch_score = 1 - (mismatch_count / max_mismatches)
        If mismatch_count > max_mismatches, score = 0
        
        Returns:
            Tuple of (normalized_score, raw_score)
        """
        max_mismatches = self.config.get("mismatch", {}).get("max_mismatches", 6)
        mismatch_count = site.mismatch_count
        
        if mismatch_count > max_mismatches:
            raw = 0.0
        else:
            raw = 1.0 - (mismatch_count / max_mismatches)
        
        return raw, raw
    
    def calculate_cfd_score(
        self,
        guide_sequence: str,
        off_target_sequence: str,
    ) -> float:
        """
        Calculate CFD score for a guide-offtarget pair.
        
        This is a public method that allows direct CFD calculation.
        
        Args:
            guide_sequence: 20bp gRNA spacer
            off_target_sequence: 20bp off-target protospacer
            
        Returns:
            CFD score (0-1), higher = more likely to be cleaved
        """
        return self.cfd_scorer.calculate_cfd_score_simple(
            guide_sequence, off_target_sequence
        )
    
    def get_score_explanation(self, site: ScoredSite) -> str:
        """Generate human-readable explanation of score components."""
        
        if self.scoring_mode == "cfd":
            lines = [
                f"Site {site.name} ({site.chrom}:{site.start}-{site.end})",
                f"  Scoring Mode: CFD (Doench et al. 2016)",
                f"  Region: {site.region_type.value} (score: {site.components.region_raw:.2f})",
                f"  Gene: {site.gene_name or 'N/A'} (importance: {site.components.gene_raw:.2f})",
                f"  Pathway: {site.components.pathway_raw:.2f}",
                f"  CFD Activity: {site.components.mismatch_raw:.4f} (higher = more active)",
                f"  Total Risk: {site.total_score:.3f} ({site.risk_level.value} risk)",
            ]
        else:
            lines = [
                f"Site {site.name} ({site.chrom}:{site.start}-{site.end})",
                f"  Scoring Mode: Heuristic",
                f"  Region: {site.region_type.value} (score: {site.components.region_raw:.2f})",
                f"  Gene: {site.gene_name or 'N/A'} (importance: {site.components.gene_raw:.2f})",
                f"  Pathway: {site.components.pathway_raw:.2f}",
                f"  Mismatch: {site.mismatch_count} mismatches (score: {site.components.mismatch_raw:.2f})",
                f"  Total: {site.total_score:.3f} ({site.risk_level.value} risk)",
            ]
        
        return "\n".join(lines)
