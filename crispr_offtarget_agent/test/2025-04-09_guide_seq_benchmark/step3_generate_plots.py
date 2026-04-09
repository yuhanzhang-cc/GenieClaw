#!/usr/bin/env python
"""Step 3: Generate all visualizations"""

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path

BASE_DIR = Path("/home/cxsy2/.openclaw/workspace/crispr_offtarget_agent")
TEST_DIR = BASE_DIR / "test" / "2025-04-09_guide_seq_benchmark"
INDIVIDUAL_DIR = TEST_DIR / "01_individual_sgrna"
AGGREGATED_DIR = TEST_DIR / "02_aggregated_results"
AGGREGATED_DIR.mkdir(parents=True, exist_ok=True)

# Load metrics
metrics = pd.read_csv(TEST_DIR / "03_validation_metrics" / "spearman_results" / "per_sgrna_metrics.csv")
df_truth = pd.read_excel(BASE_DIR / "data/raw/guide_seq_supp_table2.xlsx", sheet_name="Sheet1")

print("Generating visualizations...")

# Figure 1: Per-sgRNA performance
fig, ax = plt.subplots(figsize=(10, 6))
colors = ['green' if x > 0.5 else 'orange' if x > 0.3 else 'red' for x in metrics['spearman_r']]
ax.barh(metrics['sgRNA'], metrics['spearman_r'], color=colors)
ax.axvline(x=0.5, color='green', linestyle='--', alpha=0.7, label='Good (ρ>0.5)')
ax.axvline(x=0.3, color='orange', linestyle='--', alpha=0.7, label='Moderate (ρ>0.3)')
ax.set_xlabel('Spearman Correlation (ρ)', fontsize=12)
ax.set_title('Per-sgRNA Prediction Performance', fontsize=14)
ax.legend()
plt.tight_layout()
plt.savefig(AGGREGATED_DIR / "per_sgrna_performance.png", dpi=150)
print("  ✅ per_sgrna_performance.png")

# Figure 2: Accuracy vs Sample size
fig, ax = plt.subplots(figsize=(8, 6))
ax.scatter(metrics['n_sites'], metrics['accuracy'], s=100, alpha=0.6)
for _, row in metrics.iterrows():
    ax.annotate(row['sgRNA'][:15], (row['n_sites'], row['accuracy']), fontsize=8)
ax.set_xlabel('Number of Off-target Sites', fontsize=12)
ax.set_ylabel('Accuracy', fontsize=12)
ax.set_title('Accuracy vs Sample Size', fontsize=14)
plt.tight_layout()
plt.savefig(AGGREGATED_DIR / "accuracy_vs_samplesize.png", dpi=150)
print("  ✅ accuracy_vs_samplesize.png")

# Figure 3: Correlation distribution
fig, ax = plt.subplots(figsize=(8, 5))
ax.hist(metrics['spearman_r'], bins=10, edgecolor='black', color='steelblue')
ax.axvline(x=metrics['spearman_r'].mean(), color='red', linestyle='--', label=f"Mean: {metrics['spearman_r'].mean():.3f}")
ax.set_xlabel('Spearman Correlation (ρ)', fontsize=12)
ax.set_ylabel('Frequency', fontsize=12)
ax.set_title('Distribution of Per-sgRNA Correlations', fontsize=14)
ax.legend()
plt.tight_layout()
plt.savefig(AGGREGATED_DIR / "correlation_distribution.png", dpi=150)
print("  ✅ correlation_distribution.png")

# Figure 4: Overall scatter plot (collect all data)
all_scores = []
all_reads = []
for _, row in metrics.iterrows():
    name = row['sgRNA']
    pred_file = INDIVIDUAL_DIR / "agent_output" / name / "scored_sites.csv"
    if not pred_file.exists():
        continue
    pred = pd.read_csv(pred_file)
    truth = df_truth[df_truth['Targetsite'] == name]
    merged = pred.merge(truth[['Name', 'GUIDE-Seq Reads']], left_on='name', right_on='Name')
    all_scores.extend(merged['total_score'].tolist())
    all_reads.extend(merged['GUIDE-Seq Reads'].tolist())

fig, ax = plt.subplots(figsize=(8, 6))
ax.scatter(all_scores, all_reads, alpha=0.4, s=50)
ax.set_xlabel('Predicted Risk Score', fontsize=12)
ax.set_ylabel('GUIDE-seq Reads (Experimental)', fontsize=12)
ax.set_title(f'Overall Correlation (n={len(all_scores)})', fontsize=14)
plt.tight_layout()
plt.savefig(AGGREGATED_DIR / "overall_scatter.png", dpi=150)
print("  ✅ overall_scatter.png")

print("\n✅ Step 3 complete! Visualizations saved to 02_aggregated_results/")