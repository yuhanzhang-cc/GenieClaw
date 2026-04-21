#!/usr/bin/env python3
"""
Compare DESeq2 results: v1 (buggy) vs v2 (fixed)
"""

import pandas as pd
from pathlib import Path

def load_results(path):
    """Load DESeq2 results."""
    df = pd.read_csv(path)
    df = df.dropna(subset=['padj'])
    df = df.sort_values('padj')
    return df

def compare_results():
    """Compare two versions of results."""
    
    # Paths
    v1_path = Path("/home/cxsy2/.openclaw/workspace/DESeq2_agent/output/TCGA-LIHC_analysis/deseq2_results.csv")
    v2_path = Path("/home/cxsy2/.openclaw/workspace/DESeq2_agent/output/TCGA-LIHC_analysis_v2_fixed/deseq2_results.csv")
    
    if not v2_path.exists():
        print("v2 results not ready yet. Please wait for analysis to complete.")
        return
    
    # Load results
    print("Loading v1 results (buggy - no log2 conversion)...")
    v1 = load_results(v1_path)
    print(f"  v1: {len(v1)} genes")
    
    print("\nLoading v2 results (fixed - with log2->count conversion)...")
    v2 = load_results(v2_path)
    print(f"  v2: {len(v2)} genes")
    
    # Top 10 comparison
    print("\n" + "="*80)
    print("TOP 10 DIFFERENTIALLY EXPRESSED GENES COMPARISON")
    print("="*80)
    
    print("\n【v1 - BUGGY (direct log2 values)】")
    print("-"*60)
    for i, row in v1.head(10).iterrows():
        print(f"{row.name+1:2d}. {row['gene_id']:<25} | log2FC: {row['log2FoldChange']:>7.2f} | padj: {row['padj']:.2e}")
    
    print("\n【v2 - FIXED (log2->count conversion)】")
    print("-"*60)
    for i, row in v2.head(10).iterrows():
        print(f"{row.name+1:2d}. {row['gene_id']:<25} | log2FC: {row['log2FoldChange']:>7.2f} | padj: {row['padj']:.2e}")
    
    # Check GABRD/ENSG00000187730.9
    print("\n" + "="*80)
    print("GABRD (ENSG00000187730.9) COMPARISON")
    print("="*80)
    
    target_gene = "ENSG00000187730.9"
    
    v1_gene = v1[v1['gene_id'] == target_gene]
    v2_gene = v2[v2['gene_id'] == target_gene]
    
    if len(v1_gene) > 0:
        v1_rank = v1.index.get_loc(v1_gene.index[0]) + 1
        print(f"\n【v1】Rank: {v1_rank}")
        print(f"  log2FC: {v1_gene.iloc[0]['log2FoldChange']:.4f}")
        print(f"  padj: {v1_gene.iloc[0]['padj']:.2e}")
    else:
        print(f"\n【v1】{target_gene} not found")
    
    if len(v2_gene) > 0:
        v2_rank = v2.index.get_loc(v2_gene.index[0]) + 1
        print(f"\n【v2】Rank: {v2_rank}")
        print(f"  log2FC: {v2_gene.iloc[0]['log2FoldChange']:.4f}")
        print(f"  padj: {v2_gene.iloc[0]['padj']:.2e}")
    else:
        print(f"\n【v2】{target_gene} not found")
    
    # Summary statistics
    print("\n" + "="*80)
    print("SUMMARY STATISTICS")
    print("="*80)
    
    padj_threshold = 0.05
    lfc_threshold = 1
    
    v1_sig = v1[(v1['padj'] < padj_threshold) & (abs(v1['log2FoldChange']) > lfc_threshold)]
    v2_sig = v2[(v2['padj'] < padj_threshold) & (abs(v2['log2FoldChange']) > lfc_threshold)]
    
    print(f"\nv1 (buggy):")
    print(f"  Total genes: {len(v1)}")
    print(f"  Significant DEGs (padj<0.05, |log2FC|>1): {len(v1_sig)}")
    print(f"  Upregulated: {len(v1_sig[v1_sig['log2FoldChange'] > 0])}")
    print(f"  Downregulated: {len(v1_sig[v1_sig['log2FoldChange'] < 0])}")
    
    print(f"\nv2 (fixed):")
    print(f"  Total genes: {len(v2)}")
    print(f"  Significant DEGs (padj<0.05, |log2FC|>1): {len(v2_sig)}")
    print(f"  Upregulated: {len(v2_sig[v2_sig['log2FoldChange'] > 0])}")
    print(f"  Downregulated: {len(v2_sig[v2_sig['log2FoldChange'] < 0])}")
    
    # Overlap analysis
    print("\n" + "="*80)
    print("OVERLAP ANALYSIS")
    print("="*80)
    
    v1_sig_genes = set(v1_sig['gene_id'])
    v2_sig_genes = set(v2_sig['gene_id'])
    
    common = v1_sig_genes & v2_sig_genes
    v1_only = v1_sig_genes - v2_sig_genes
    v2_only = v2_sig_genes - v1_sig_genes
    
    print(f"\nCommon significant genes: {len(common)}")
    print(f"Only in v1 (buggy): {len(v1_only)}")
    print(f"Only in v2 (fixed): {len(v2_only)}")
    
    if len(v1_only) > 0:
        print(f"\nTop 5 genes only significant in v1:")
        for gene in list(v1_only)[:5]:
            print(f"  - {gene}")
    
    if len(v2_only) > 0:
        print(f"\nTop 5 genes only significant in v2:")
        for gene in list(v2_only)[:5]:
            print(f"  - {gene}")
    
    print("\n" + "="*80)
    print("CONCLUSION")
    print("="*80)
    print("""
v1 (buggy): 直接将 log2(count+1) 值输入 DESeq2，违反 DESeq2 的假设
v2 (fixed): 先将 log2(count+1) 转换为 count，再输入 DESeq2

v2 的结果更符合统计学原理，应该作为最终分析结果。
""")

if __name__ == "__main__":
    compare_results()
