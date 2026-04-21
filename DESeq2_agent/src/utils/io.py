"""File I/O utilities."""

import pandas as pd
from pathlib import Path
from typing import Tuple, List, Dict
import csv
import json


def load_count_matrix(path: Path) -> pd.DataFrame:
    """
    Load count matrix from CSV or TSV.
    
    Expected format:
    - First column: gene_id
    - Other columns: sample names
    - Values: raw counts (integers)
    
    Args:
        path: Path to count matrix file (.csv or .tsv)
        
    Returns:
        DataFrame with genes as rows, samples as columns
    """
    # Auto-detect separator based on file extension
    if path.suffix.lower() == '.tsv':
        df = pd.read_csv(path, index_col=0, sep='\t')
    else:
        df = pd.read_csv(path, index_col=0)
    
    # Validate
    if df.empty:
        raise ValueError("Count matrix is empty")
    
    if df.isnull().values.any():
        raise ValueError("Count matrix contains NA values")
    
    # Check if all values are numeric
    if not df.apply(lambda s: pd.to_numeric(s, errors='coerce').notnull().all()).all():
        raise ValueError("Count matrix contains non-numeric values")
    
    return df


def load_metadata(path: Path) -> pd.DataFrame:
    """
    Load sample metadata from CSV or TSV.
    
    Expected format:
    - First column: sample_id (must match count matrix column names)
    - Other columns: sample attributes
    
    Args:
        path: Path to metadata file (.csv or .tsv)
        
    Returns:
        DataFrame with samples as rows
    """
    # Auto-detect separator based on file extension
    if path.suffix.lower() == '.tsv':
        df = pd.read_csv(path, index_col=0, sep='\t')
    else:
        df = pd.read_csv(path, index_col=0)
    
    if df.empty:
        raise ValueError("Metadata is empty")
    
    return df


def validate_data(counts: pd.DataFrame, metadata: pd.DataFrame, condition_col: str) -> None:
    """
    Validate that counts and metadata are compatible.
    
    Args:
        counts: Count matrix DataFrame
        metadata: Metadata DataFrame
        condition_col: Column name for condition
        
    Raises:
        ValueError: If validation fails
    """
    # Check sample names match
    count_samples = set(counts.columns)
    meta_samples = set(metadata.index)
    
    if count_samples != meta_samples:
        missing_in_meta = count_samples - meta_samples
        missing_in_counts = meta_samples - count_samples
        
        error_msg = "Sample names do not match between count matrix and metadata."
        if missing_in_meta:
            error_msg += f"\nSamples in counts but not metadata: {missing_in_meta}"
        if missing_in_counts:
            error_msg += f"\nSamples in metadata but not counts: {missing_in_counts}"
        raise ValueError(error_msg)
    
    # Check condition column exists
    if condition_col not in metadata.columns:
        raise ValueError(f"Condition column '{condition_col}' not found in metadata. "
                        f"Available columns: {list(metadata.columns)}")
    
    # Check at least 2 conditions
    conditions = metadata[condition_col].unique()
    if len(conditions) < 2:
        raise ValueError(f"Need at least 2 conditions for comparison. Found: {conditions}")
    
    # Check for replicates
    condition_counts = metadata[condition_col].value_counts()
    if condition_counts.min() < 2:
        low_rep_conditions = condition_counts[condition_counts < 2].index.tolist()
        raise ValueError(f"Conditions with fewer than 2 replicates: {low_rep_conditions}. "
                        "DESeq2 requires replicates for proper dispersion estimation.")
    
    print(f"Validation passed:")
    print(f"  - {len(counts)} genes")
    print(f"  - {len(counts.columns)} samples")
    print(f"  - {len(conditions)} conditions: {list(conditions)}")
    print(f"  - Replicates per condition: {dict(condition_counts)}")


def save_results_table(results: List[Dict], path: Path) -> None:
    """Save results to CSV."""
    df = pd.DataFrame(results)
    df.to_csv(path, index=False)


def save_json(data: Dict, path: Path) -> None:
    """Save data to JSON."""
    with open(path, 'w') as f:
        json.dump(data, f, indent=2)


def save_text(text: str, path: Path) -> None:
    """Save text to file."""
    with open(path, 'w') as f:
        f.write(text)
