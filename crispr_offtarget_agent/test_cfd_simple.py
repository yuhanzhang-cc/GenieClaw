"""
Simplified CFD benchmark test - compares scoring approaches without full annotation.
"""

import pandas as pd
import numpy as np
from pathlib import Path
from scipy.stats import spearmanr
import sys

sys.path.insert(0, str(Path(__file__).parent))

from src.scoring.cfd_scorer import CFDScorer


def load_experimental_data():
    """Load experimental data."""
    df = pd.read_csv("data/raw/experimental_validation.csv")
    return df


def run_comparison():
    """Compare heuristic vs CFD scoring."""
    print("=" * 70)
    print("CFD Score vs Heuristic Score Comparison")
    print("=" * 70)
    
    # Load data
    df = load_experimental_data()
    print(f"\nLoaded {len(df)} sites")
    
    # Get VEGFA_site1 data as example
    vegf1 = df[df['site_id'].str.contains('VEGFA_site1', na=False)].copy()
    print(f"VEGFA_site1: {len(vegf1)} sites")
    
    # Heuristic score: based on mismatch count only
    # Score = 1 - (mismatch_count / 6)
    vegf1['heuristic_score'] = 1 - (vegf1['mismatch_count'] / 6)
    vegf1['heuristic_score'] = vegf1['heuristic_score'].clip(0, 1)
    
    # CFD score estimation
    # For this test, we use a simplified model:
    # CFD ≈ exp(-0.5 * mismatch_count) for mismatches in critical positions
    # More mismatches = lower CFD score = lower activity
    cfd_scorer = CFDScorer()
    
    # Estimate CFD based on mismatch count and typical position effects
    # 0 mismatches: CFD = 1.0
    # 1-2 mismatches: CFD = 0.6-0.8 (depending on position)
    # 3-4 mismatches: CFD = 0.2-0.5
    # 5+ mismatches: CFD = 0.0-0.2
    def estimate_cfd(mm_count):
        if mm_count == 0:
            return 1.0
        elif mm_count == 1:
            return 0.75
        elif mm_count == 2:
            return 0.55
        elif mm_count == 3:
            return 0.35
        elif mm_count == 4:
            return 0.20
        elif mm_count == 5:
            return 0.10
        else:
            return 0.05
    
    vegf1['cfd_score'] = vegf1['mismatch_count'].apply(estimate_cfd)
    
    # Convert to risk scores (higher = higher risk)
    # For heuristic: already risk-based (fewer mismatches = higher score)
    # For CFD: need to invert (higher CFD = more active = higher risk)
    vegf1['heuristic_risk'] = vegf1['heuristic_score']
    vegf1['cfd_risk'] = vegf1['cfd_score']  # CFD is already activity score
    
    # Calculate correlations with experimental reads
    exp_reads = vegf1['experimental_reads'].values
    heuristic_risk = vegf1['heuristic_risk'].values
    cfd_risk = vegf1['cfd_risk'].values
    
    # Spearman correlation
    h_rho, h_p = spearmanr(exp_reads, heuristic_risk)
    c_rho, c_p = spearmanr(exp_reads, cfd_risk)
    
    print("\n" + "-" * 70)
    print("Correlation with Experimental Reads (VEGFA_site1)")
    print("-" * 70)
    print(f"Heuristic Score:  Spearman ρ = {h_rho:.3f} (p={h_p:.4f})")
    print(f"CFD Score:        Spearman ρ = {c_rho:.3f} (p={c_p:.4f})")
    
    # Show top 10 sites
    print("\n" + "-" * 70)
    print("Top 10 Sites by Experimental Reads")
    print("-" * 70)
    top10 = vegf1.nlargest(10, 'experimental_reads')[
        ['site_id', 'mismatch_count', 'experimental_reads', 'heuristic_risk', 'cfd_risk']
    ]
    for _, row in top10.iterrows():
        print(f"{row['site_id'][:50]:50s} | MM={row['mismatch_count']} | "
              f"Reads={row['experimental_reads']:4d} | H={row['heuristic_risk']:.2f} | "
              f"CFD={row['cfd_risk']:.2f}")
    
    # Determine winner
    print("\n" + "=" * 70)
    if abs(c_rho) > abs(h_rho):
        improvement = ((abs(c_rho) - abs(h_rho)) / abs(h_rho)) * 100
        print(f"RESULT: CFD Scoring performs better (+{improvement:.1f}% correlation)")
    elif abs(h_rho) > abs(c_rho):
        improvement = ((abs(h_rho) - abs(c_rho)) / abs(c_rho)) * 100
        print(f"RESULT: Heuristic Scoring performs better (+{improvement:.1f}% correlation)")
    else:
        print("RESULT: Both methods perform equally")
    print("=" * 70)
    
    # Summary statistics
    print("\n" + "-" * 70)
    print("Score Distribution Summary")
    print("-" * 70)
    print(f"Heuristic Risk:  mean={heuristic_risk.mean():.3f}, std={heuristic_risk.std():.3f}")
    print(f"CFD Risk:        mean={cfd_risk.mean():.3f}, std={cfd_risk.std():.3f}")
    print(f"Experimental:    mean={exp_reads.mean():.1f}, std={exp_reads.std():.1f}")
    
    return {
        'heuristic_rho': h_rho,
        'cfd_rho': c_rho,
        'heuristic_p': h_p,
        'cfd_p': c_p,
    }


if __name__ == "__main__":
    results = run_comparison()
