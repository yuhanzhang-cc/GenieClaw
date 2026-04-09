#!/usr/bin/env python
"""Step 2: Calculate Spearman correlation and classification metrics"""

import pandas as pd
import numpy as np
from pathlib import Path
from scipy.stats import spearmanr, pearsonr

BASE_DIR = Path("/home/cxsy2/.openclaw/workspace/crispr_offtarget_agent")
TEST_DIR = BASE_DIR / "test" / "2025-04-09_guide_seq_benchmark"
INDIVIDUAL_DIR = TEST_DIR / "01_individual_sgrna"
METRICS_DIR = TEST_DIR / "03_validation_metrics"
METRICS_DIR.mkdir(parents=True, exist_ok=True)

# Load sgRNA list
sgRNAs = pd.read_csv(TEST_DIR / "sgrna_list.csv")
df_truth = pd.read_excel(BASE_DIR / "data/raw/guide_seq_supp_table2.xlsx", sheet_name="Sheet1")

results = []
all_predictions = []
all_truth = []

print("="*60)
print("Calculating per-sgRNA metrics")
print("="*60)

for _, row in sgRNAs.iterrows():
    name = row['Targetsite']
    
    pred_file = INDIVIDUAL_DIR / "agent_output" / name / "scored_sites.csv"
    if not pred_file.exists():
        print(f"⚠️ {name}: No prediction file found")
        continue
    
    pred = pd.read_csv(pred_file)
    truth = df_truth[df_truth['Targetsite'] == name]
    merged = pred.merge(truth[['Name', 'GUIDE-Seq Reads']], left_on='name', right_on='Name')
    
    n_sites = len(merged)
    
    # Skip if not enough samples for correlation
    if n_sites < 2:
        print(f"{name:20} | n={n_sites:2} | SKIP (insufficient samples)")
        results.append({
            'sgRNA': name,
            'n_sites': n_sites,
            'spearman_r': np.nan,
            'spearman_p': np.nan,
            'pearson_r': np.nan,
            'pearson_p': np.nan,
            'accuracy': np.nan
        })
        continue
    
    # Calculate correlations
    spearman_r, spearman_p = spearmanr(merged['total_score'], merged['GUIDE-Seq Reads'])
    pearson_r, pearson_p = pearsonr(merged['total_score'], merged['GUIDE-Seq Reads'])
    
    # Classification (risk > 0.5 = high, reads > 500 = high)
    merged['pred_high'] = merged['total_score'] > 0.5
    merged['true_high'] = merged['GUIDE-Seq Reads'] > 500
    
    tp = ((merged['pred_high']) & (merged['true_high'])).sum()
    fp = ((merged['pred_high']) & (~merged['true_high'])).sum()
    tn = ((~merged['pred_high']) & (~merged['true_high'])).sum()
    fn = ((~merged['pred_high']) & (merged['true_high'])).sum()
    
    accuracy = (tp+tn)/(tp+tn+fp+fn) if (tp+tn+fp+fn) > 0 else 0
    
    results.append({
        'sgRNA': name,
        'n_sites': n_sites,
        'n_high_activity': merged['true_high'].sum(),
        'spearman_r': spearman_r,
        'spearman_p': spearman_p,
        'pearson_r': pearson_r,
        'pearson_p': pearson_p,
        'true_positive': tp,
        'false_positive': fp,
        'true_negative': tn,
        'false_negative': fn,
        'accuracy': accuracy
    })
    
    # Store for aggregate analysis
    all_predictions.extend(merged['total_score'].tolist())
    all_truth.extend(merged['GUIDE-Seq Reads'].tolist())
    
    print(f"{name:20} | n={n_sites:2} | ρ={spearman_r:.3f} | acc={accuracy:.2f}")

# Save results
results_df = pd.DataFrame(results)
results_df.to_csv(METRICS_DIR / "spearman_results" / "per_sgrna_metrics.csv", index=False)

# Overall metrics (only include sgRNAs with valid correlations)
valid_results = results_df[results_df['spearman_r'].notna()]
if len(valid_results) > 0:
    print("\n" + "="*50)
    print("OVERALL METRICS")
    print("="*50)
    print(f"Valid sgRNAs: {len(valid_results)}/{len(results_df)}")
    print(f"Total sites (valid only): {valid_results['n_sites'].sum()}")
    print(f"Mean Spearman ρ: {valid_results['spearman_r'].mean():.4f}")
    print(f"Median Spearman ρ: {valid_results['spearman_r'].median():.4f}")
    print(f"Std Spearman ρ: {valid_results['spearman_r'].std():.4f}")
    
    # Overall correlation (pool all data)
    if len(all_predictions) > 0:
        overall_spearman, overall_p = spearmanr(all_predictions, all_truth)
        print(f"\nOverall Spearman ρ (pooled): {overall_spearman:.4f} (p={overall_p:.4e})")
        
        summary = pd.DataFrame([{
            'valid_sgrnas': len(valid_results),
            'total_sites': len(all_predictions),
            'mean_spearman_r': valid_results['spearman_r'].mean(),
            'median_spearman_r': valid_results['spearman_r'].median(),
            'overall_spearman_r': overall_spearman,
            'overall_spearman_p': overall_p
        }])
        summary.to_csv(METRICS_DIR / "spearman_results" / "overall_metrics.csv", index=False)

print("\n✅ Step 2 complete! Results saved to 03_validation_metrics/")