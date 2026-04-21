"""
Benchmark test comparing heuristic scoring vs CFD scoring.

This script compares the performance of:
1. Original heuristic scoring (region + gene + pathway + mismatch_count)
2. CFD-based scoring (Doench et al. 2016 position-specific weights)

Against experimental GUIDE-seq validation data.
"""

import pandas as pd
import numpy as np
from pathlib import Path
from scipy.stats import spearmanr, pearsonr
import sys

# Add src to path
sys.path.insert(0, str(Path(__file__).parent))

from src.agents.biological_risk_scorer import BiologicalRiskScorer
from src.agents.genomic_context_annotator import GenomicContextAnnotator
from src.models.schema import OffTargetSite


def load_experimental_data() -> pd.DataFrame:
    """Load experimental GUIDE-seq validation data."""
    data_path = Path("data/raw/experimental_validation.csv")
    df = pd.read_csv(data_path)
    return df


def prepare_guide_sequences() -> dict:
    """
    Prepare guide sequences for each sgRNA.
    
    Returns dict mapping sgRNA name to 20bp guide sequence.
    """
    # Extracted from experimental data target_sequence column
    # Format is 20bp guide + NGG PAM
    guide_seqs = {
        "VEGFA_site1": "GGGTGGGGGGAGTTTGCTCC",  # From GGGTGGGGGGAGTTTGCTCCNGG
        "VEGFA_site2": "GACCCCCTCCACCCCGCCTC",  # From GACCCCCTCCACCCCGCCTCNGG
        "VEGFA_site3": "GGTGAGTGAGTGTGTGCGTG",  # From GGTGAGTGAGTGTGTGCGTGNGG
        "EMX1": "GAGTCCGAGCAGAAGAAGAA",        # From GAGTCCGAGCAGAAGAAGAANGG
        "FANCF": "GGAATCCCTTCTGCAGCACC",        # From GGAATCCCTTCTGCAGCACCNGG
        "RNF2": "GTCATCTTAGTCATTACCTG",         # From GTCATCTTAGTCATTACCTGNGG
        "HEK293_sgRNA1": "GGGAAAGACCCAGCATCCGT",
        "HEK293_sgRNA2": "GAACACAAAGCATAGACTGC",
        "HEK293_sgRNA3": "GGCCCAGACTGAGCACGTGA",
        "HEK293_sgRNA4": "GGCACTGCGGCTGGAGGTGG",
        "tru_VEGFA_site1": "GTGGGGGGAGTTTGCTCC",  # 19bp truncated
        "tru_VEGFA_site3": "GAGTGAGTGTGTGCGTG",   # 19bp truncated
        "tru_EMX1": "GTCCGAGCAGAAGAAGAA",         # 19bp truncated
    }
    return guide_seqs


def extract_sites_for_sgrna(df: pd.DataFrame, sgrna_name: str) -> pd.DataFrame:
    """Extract all sites for a specific sgRNA."""
    # Filter rows where site_id contains the sgRNA name
    mask = df['site_id'].str.contains(sgrna_name, case=False, na=False)
    return df[mask].copy()


def create_offtarget_sites(df: pd.DataFrame) -> list:
    """Create OffTargetSite objects from dataframe."""
    sites = []
    for _, row in df.iterrows():
        # Parse site_id to extract chrom, start, end
        # Format: VEGFA_site1_chr15_65637537_3237
        parts = row['site_id'].split('_')
        
        # Find chromosome (starts with 'chr')
        chrom_idx = None
        for i, part in enumerate(parts):
            if part.startswith('chr'):
                chrom_idx = i
                break
        
        if chrom_idx is None:
            continue
            
        chrom = parts[chrom_idx]
        start = int(parts[chrom_idx + 1])
        # Use experimental_reads as a unique identifier for end position
        # In real data, end would be start + 23 (20bp guide + 3bp PAM)
        end = start + 23
        
        site = OffTargetSite(
            chrom=chrom,
            start=start,
            end=end,
            name=row['site_id'],
            mismatch_count=row['mismatch_count'],
            strand='+',  # Assume positive strand for simplicity
        )
        sites.append(site)
    
    return sites


def annotate_sites(sites: list) -> list:
    """Annotate sites with genomic context."""
    annotator = GenomicContextAnnotator()
    gtf_path = Path("data/raw/Homo_sapiens.GRCh38.112.gtf")
    
    if not gtf_path.exists():
        print(f"Warning: GTF file not found at {gtf_path}")
        print("Skipping annotation, using default values")
        # Return sites with default annotation
        from src.models.schema import AnnotatedSite, RegionType
        annotated = []
        for site in sites:
            annotated.append(AnnotatedSite(
                chrom=site.chrom,
                start=site.start,
                end=site.end,
                name=site.name,
                mismatch_count=site.mismatch_count,
                strand=site.strand,
                region_type=RegionType.UNKNOWN,
            ))
        return annotated
    
    try:
        annotated = annotator.annotate(sites, gtf_path)
        return annotated
    except Exception as e:
        print(f"Warning: Annotation failed: {e}")
        from src.models.schema import AnnotatedSite, RegionType
        annotated = []
        for site in sites:
            annotated.append(AnnotatedSite(
                chrom=site.chrom,
                start=site.start,
                end=site.end,
                name=site.name,
                mismatch_count=site.mismatch_count,
                strand=site.strand,
                region_type=RegionType.UNKNOWN,
            ))
        return annotated


def calculate_scores(annotated_sites: list, guide_seqs: dict, mode: str = "heuristic") -> list:
    """Calculate risk scores for annotated sites."""
    scorer = BiologicalRiskScorer(scoring_mode=mode)
    
    # Score sites
    scored = scorer.score(annotated_sites, guide_sequences=guide_seqs)
    return scored


def evaluate_correlation(
    experimental_reads: np.ndarray,
    predicted_scores: np.ndarray,
    method_name: str,
) -> dict:
    """Calculate correlation metrics."""
    # Remove any NaN values
    mask = ~(np.isnan(experimental_reads) | np.isnan(predicted_scores))
    exp_clean = experimental_reads[mask]
    pred_clean = predicted_scores[mask]
    
    if len(exp_clean) < 3:
        return {
            "method": method_name,
            "spearman_r": np.nan,
            "spearman_p": np.nan,
            "pearson_r": np.nan,
            "pearson_p": np.nan,
            "n_sites": len(exp_clean),
        }
    
    spearman_r, spearman_p = spearmanr(exp_clean, pred_clean)
    pearson_r, pearson_p = pearsonr(exp_clean, pred_clean)
    
    return {
        "method": method_name,
        "spearman_r": spearman_r,
        "spearman_p": spearman_p,
        "pearson_r": pearson_r,
        "pearson_p": pearson_p,
        "n_sites": len(exp_clean),
    }


def run_benchmark():
    """Run complete benchmark comparison."""
    print("=" * 70)
    print("CFD Score Benchmark Test")
    print("Comparing Heuristic vs CFD-based scoring against GUIDE-seq data")
    print("=" * 70)
    
    # Load data
    print("\n1. Loading experimental data...")
    df = load_experimental_data()
    print(f"   Loaded {len(df)} sites")
    
    guide_seqs = prepare_guide_sequences()
    print(f"   Prepared {len(guide_seqs)} guide sequences")
    
    # Get unique sgRNAs
    sgrnas = []
    for site_id in df['site_id']:
        # Extract sgRNA name from site_id
        parts = site_id.split('_')
        if 'tru' in parts:
            sgrna = '_'.join(parts[:3])  # tru_VEGFA_site1
        else:
            sgrna = '_'.join(parts[:2])  # VEGFA_site1
        if sgrna not in sgrnas:
            sgrnas.append(sgrna)
    
    print(f"   Found {len(sgrnas)} unique sgRNAs: {', '.join(sgrnas[:5])}...")
    
    # Collect results
    all_results = {
        "heuristic": [],
        "cfd": [],
    }
    
    # Process each sgRNA
    print("\n2. Processing each sgRNA...")
    for sgrna in sgrnas[:5]:  # Limit to first 5 for speed
        print(f"\n   Processing {sgrna}...")
        
        # Extract sites for this sgRNA
        sgrna_df = extract_sites_for_sgrna(df, sgrna)
        if len(sgrna_df) < 5:
            print(f"   Skipping {sgrna} (only {len(sgrna_df)} sites)")
            continue
        
        print(f"   - {len(sgrna_df)} sites")
        
        # Create OffTargetSite objects
        sites = create_offtarget_sites(sgrna_df)
        
        # Annotate
        print("   - Annotating sites...")
        annotated = annotate_sites(sites)
        
        # Calculate heuristic scores
        print("   - Calculating heuristic scores...")
        scored_heuristic = calculate_scores(annotated, guide_seqs, mode="heuristic")
        
        # Calculate CFD scores
        print("   - Calculating CFD scores...")
        scored_cfd = calculate_scores(annotated, guide_seqs, mode="cfd")
        
        # Extract scores
        heuristic_scores = np.array([s.total_score for s in scored_heuristic])
        cfd_scores = np.array([s.total_score for s in scored_cfd])
        exp_reads = sgrna_df['experimental_reads'].values[:len(heuristic_scores)]
        
        # Evaluate correlations
        results_heuristic = evaluate_correlation(exp_reads, heuristic_scores, f"{sgrna}_heuristic")
        results_cfd = evaluate_correlation(exp_reads, cfd_scores, f"{sgrna}_cfd")
        
        all_results["heuristic"].append(results_heuristic)
        all_results["cfd"].append(results_cfd)
        
        print(f"   - Heuristic Spearman r: {results_heuristic['spearman_r']:.3f}")
        print(f"   - CFD Spearman r: {results_cfd['spearman_r']:.3f}")
    
    # Aggregate results
    print("\n" + "=" * 70)
    print("3. Overall Results")
    print("=" * 70)
    
    # Calculate mean correlations
    heuristic_spearman = np.nanmean([r['spearman_r'] for r in all_results['heuristic']])
    cfd_spearman = np.nanmean([r['spearman_r'] for r in all_results['cfd']])
    
    heuristic_pearson = np.nanmean([r['pearson_r'] for r in all_results['heuristic']])
    cfd_pearson = np.nanmean([r['pearson_r'] for r in all_results['cfd']])
    
    print(f"\nHeuristic Scoring:")
    print(f"  Mean Spearman r: {heuristic_spearman:.3f}")
    print(f"  Mean Pearson r:  {heuristic_pearson:.3f}")
    
    print(f"\nCFD Scoring:")
    print(f"  Mean Spearman r: {cfd_spearman:.3f}")
    print(f"  Mean Pearson r:  {cfd_pearson:.3f}")
    
    # Determine winner
    print(f"\n" + "=" * 70)
    if cfd_spearman > heuristic_spearman:
        improvement = ((cfd_spearman - heuristic_spearman) / abs(heuristic_spearman)) * 100
        print(f"WINNER: CFD Scoring (+{improvement:.1f}% improvement)")
    elif heuristic_spearman > cfd_spearman:
        improvement = ((heuristic_spearman - cfd_spearman) / abs(cfd_spearman)) * 100
        print(f"WINNER: Heuristic Scoring (+{improvement:.1f}% improvement)")
    else:
        print("RESULT: Both methods perform equally")
    print("=" * 70)
    
    return all_results


if __name__ == "__main__":
    results = run_benchmark()
