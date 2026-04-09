"""Pathway importance database adapter."""

from typing import Dict, Set, Optional
from pathlib import Path


class PathwayImportanceDB:
    """
    Local pathway importance database.
    
    In production, would connect to:
    - KEGG pathways
    - Reactome
    - Gene Ontology
    - Disease pathway databases
    """
    
    # Mock data: pathway -> set of genes
    _PATHWAYS: Dict[str, Set[str]] = {
        "p53_signaling": {"TP53", "MDM2", "CDKN1A", "BAX", "ATM", "CHEK2"},
        "PI3K_AKT_mTOR": {"PIK3CA", "AKT1", "MTOR", "PTEN", "TSC1", "TSC2", "PIK3CB"},
        "RAS_RAF_MEK_ERK": {"KRAS", "HRAS", "NRAS", "BRAF", "MAPK1", "MAPK3", "EGFR"},
        "cell_cycle": {"CDK4", "CDK6", "CCND1", "RB1", "TP53", "CDKN2A", "E2F1"},
        "DNA_repair": {"BRCA1", "BRCA2", "ATM", "ATR", "CHEK2", "RAD51", "PALB2"},
        "apoptosis": {"BCL2", "BAX", "BAK1", "CASP9", "CASP3", "FAS", "TNFR1"},
        "stem_cell_pluripotency": {"SOX2", "OCT4", "NANOG", "MYC", "KLF4"},
        "Wnt_signaling": {"APC", "CTNNB1", "GSK3B", "AXIN1", "TCF7L2"},
        "TGF_beta_signaling": {"TGFBR1", "TGFBR2", "SMAD2", "SMAD3", "SMAD4"},
        "JAK_STAT_signaling": {"JAK1", "JAK2", "STAT3", "STAT5A", "STAT5B"},
        "NF_kappa_B_signaling": {"NFKB1", "RELA", "IKBKB", "TNF", "TRAF6"},
        "Hippo_signaling": {"YAP1", "TAZ", "LATS1", "LATS2", "MST1", "MST2"},
    }
    
    # Pathway importance scores
    _PATHWAY_IMPORTANCE: Dict[str, float] = {
        "p53_signaling": 1.0,
        "PI3K_AKT_mTOR": 0.95,
        "RAS_RAF_MEK_ERK": 0.95,
        "cell_cycle": 0.9,
        "DNA_repair": 0.9,
        "apoptosis": 0.85,
        "stem_cell_pluripotency": 0.9,
        "Wnt_signaling": 0.85,
        "TGF_beta_signaling": 0.8,
        "JAK_STAT_signaling": 0.8,
        "NF_kappa_B_signaling": 0.75,
        "Hippo_signaling": 0.8,
    }
    
    def __init__(self, default_weight: float = 0.5):
        """
        Initialize database.
        
        Args:
            default_weight: Default importance score for genes not in known pathways
        """
        self.default_weight = default_weight
        self._gene_to_pathways: Dict[str, Set[str]] = {}
        self._build_gene_index()
    
    def _build_gene_index(self):
        """Build reverse index from gene to pathways."""
        for pathway, genes in self._PATHWAYS.items():
            for gene in genes:
                gene = gene.upper()
                if gene not in self._gene_to_pathways:
                    self._gene_to_pathways[gene] = set()
                self._gene_to_pathways[gene].add(pathway)
    
    def get_pathways_for_gene(self, gene_name: str) -> Set[str]:
        """
        Get all pathways a gene belongs to.
        
        Args:
            gene_name: HGNC gene symbol
            
        Returns:
            Set of pathway names
        """
        if not gene_name:
            return set()
        gene_name = gene_name.upper().strip()
        return self._gene_to_pathways.get(gene_name, set())
    
    def get_importance(self, gene_name: str) -> float:
        """
        Get pathway-based importance for a gene.
        
        Returns max importance across all pathways the gene belongs to.
        Returns default_weight if gene is not in any known pathway.
        """
        if not gene_name:
            return self.default_weight
        
        gene_name = gene_name.upper().strip()
        pathways = self.get_pathways_for_gene(gene_name)
        
        if not pathways:
            return self.default_weight
        
        # Return max importance across all pathways
        return max(
            self._PATHWAY_IMPORTANCE.get(p, self.default_weight)
            for p in pathways
        )
    
    def get_pathway_details(self, gene_name: str) -> Dict[str, float]:
        """
        Get detailed pathway information for a gene.
        
        Returns:
            Dict mapping pathway name to importance score
        """
        if not gene_name:
            return {}
        
        gene_name = gene_name.upper().strip()
        pathways = self.get_pathways_for_gene(gene_name)
        
        return {
            p: self._PATHWAY_IMPORTANCE.get(p, self.default_weight)
            for p in pathways
        }
    
    def is_in_pathway(self, gene_name: str, pathway: str) -> bool:
        """Check if gene is in specific pathway."""
        if not gene_name:
            return False
        gene_name = gene_name.upper().strip()
        pathway = pathway.lower()
        pathways = self.get_pathways_for_gene(gene_name)
        return any(p.lower() == pathway for p in pathways)
    
    def get_all_pathways(self) -> Dict[str, Set[str]]:
        """Return all pathways and their genes."""
        return self._PATHWAYS.copy()
