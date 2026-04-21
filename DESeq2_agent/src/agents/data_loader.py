"""Agent 1: Data loading and validation."""

import pandas as pd
from pathlib import Path
from typing import Tuple

from ..utils.io import load_count_matrix, load_metadata, validate_data


class DataLoader:
    """Loads and validates input data for DESeq2 analysis."""
    
    def __init__(self):
        self.counts = None
        self.metadata = None
    
    def load(
        self,
        counts_path: Path,
        metadata_path: Path,
        condition_col: str,
    ) -> Tuple[pd.DataFrame, pd.DataFrame]:
        """
        Load and validate count matrix and metadata.
        
        Args:
            counts_path: Path to count matrix CSV
            metadata_path: Path to sample metadata CSV
            condition_col: Column name for condition comparison
            
        Returns:
            Tuple of (counts DataFrame, metadata DataFrame)
        """
        print(f"Loading count matrix from {counts_path}...")
        self.counts = load_count_matrix(counts_path)
        
        print(f"Loading metadata from {metadata_path}...")
        self.metadata = load_metadata(metadata_path)
        
        print("Validating data...")
        validate_data(self.counts, self.metadata, condition_col)
        
        return self.counts, self.metadata
    
    def get_summary(self) -> dict:
        """Get summary of loaded data."""
        if self.counts is None or self.metadata is None:
            raise ValueError("Data not loaded yet. Call load() first.")
        
        return {
            "n_genes": len(self.counts),
            "n_samples": len(self.counts.columns),
            "total_counts": int(self.counts.sum().sum()),
            "mean_counts_per_sample": float(self.counts.sum().mean()),
        }
