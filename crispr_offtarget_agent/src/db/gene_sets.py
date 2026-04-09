"""Gene importance database adapter."""

from pathlib import Path
from typing import Optional, Dict, Set


class GeneImportanceDB:
    """
    Local gene importance database.
    
    Loads essential genes from file and provides importance scoring.
    In production, this would connect to external databases like:
    - OMIM (morbid genes)
    - Cancer Gene Census
    - Essential gene databases
    """
    
    # Fallback mock data: gene -> importance score (0-1)
    _IMPORTANCE_DATA: Dict[str, float] = {
        # Tumor suppressors (high importance)
        "TP53": 1.0,
        "PTEN": 0.95,
        "BRCA1": 0.95,
        "BRCA2": 0.95,
        "RB1": 0.9,
        "APC": 0.9,
        
        # Oncogenes (high importance)
        "MYC": 0.95,
        "KRAS": 0.95,
        "EGFR": 0.9,
        "BRAF": 0.9,
        "PIK3CA": 0.85,
        
        # Signaling pathway genes
        "AKT1": 0.8,
        "MTOR": 0.8,
        "PTK2": 0.7,
        "SRC": 0.75,
        
        # Housekeeping genes (moderate importance)
        "ACTB": 0.5,
        "GAPDH": 0.5,
        "TUBB": 0.5,
        
        # Developmental regulators
        "SOX2": 0.85,
        "OCT4": 0.85,
        "NANOG": 0.85,
    }
    
    def __init__(self, essential_genes_file: Optional[Path] = None, 
                 default_weight: float = 0.5, 
                 essential_weight: float = 1.0):
        """
        Initialize database connection.
        
        Args:
            essential_genes_file: Path to file containing essential gene symbols
            default_weight: Default importance score for non-essential genes
            essential_weight: Importance score for essential genes
        """
        self.default_weight = default_weight
        self.essential_weight = essential_weight
        self._cache = {}
        self._essential_genes: Set[str] = set()
        
        # Load essential genes from file if provided
        if essential_genes_file and essential_genes_file.exists():
            self._load_essential_genes(essential_genes_file)
        else:
            # Use fallback data as essential genes
            self._essential_genes = set(self._IMPORTANCE_DATA.keys())
    
    def _load_essential_genes(self, file_path: Path):
        """Load essential genes from file."""
        self._essential_genes = set()
        with open(file_path) as f:
            for line in f:
                line = line.strip()
                # Skip comments and empty lines
                if line and not line.startswith('#'):
                    self._essential_genes.add(line.upper())
        print(f"Loaded {len(self._essential_genes)} essential genes from {file_path}")
    
    def get_importance(self, gene_name: str) -> float:
        """
        Get importance score for a gene.
        
        Args:
            gene_name: HGNC gene symbol
            
        Returns:
            Importance score (0-1)
            - essential_weight (default 1.0) if gene is in essential list
            - default_weight (default 0.5) otherwise
        """
        if not gene_name:
            return self.default_weight
        
        # Normalize gene name
        gene_name = gene_name.upper().strip()
        
        # Check cache first
        if gene_name in self._cache:
            return self._cache[gene_name]
        
        # Check if gene is in essential list
        if gene_name in self._essential_genes:
            score = self.essential_weight
        else:
            # Check fallback data for specific scores
            score = self._IMPORTANCE_DATA.get(gene_name, self.default_weight)
        
        # Cache result
        self._cache[gene_name] = score
        
        return score
    
    def is_essential(self, gene_name: str) -> bool:
        """Check if gene is considered essential/important."""
        if not gene_name:
            return False
        gene_name = gene_name.upper().strip()
        return gene_name in self._essential_genes
    
    def get_all_genes(self) -> list:
        """Return list of all essential genes."""
        return sorted(list(self._essential_genes))
    
    def add_essential_gene(self, gene_name: str):
        """Add a gene to the essential list."""
        self._essential_genes.add(gene_name.upper().strip())
        # Clear cache for this gene if exists
        self._cache.pop(gene_name.upper().strip(), None)
