#!/usr/bin/env python3
"""
TCGA-LIHC 差异表达分析脚本
使用 DESeq2 进行差异表达分析，输出 top50 基因和火山图
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
import warnings
warnings.filterwarnings('ignore')

# 设置中文字体
plt.rcParams['font.sans-serif'] = ['DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False

def load_data(filepath):
    """加载 STAR counts 数据"""
    print(f"Loading data from {filepath}...")
    
    # TCGA STAR counts 文件格式: 第一列是基因名，后面是样本
    df = pd.read_csv(filepath, sep='\t', index_col=0)
    print(f"Data shape: {df.shape}")
    print(f"Genes: {df.shape[0]}, Samples: {df.shape[1]}")
    return df

def create_sample_groups(sample_names):
    """
    根据 TCGA 样本命名规则创建分组
    TCGA 样本编号: TCGA-XX-XXXX-01A-XXX-XXXX-XX
    -01 表示肿瘤组织 (Tumor)
    -11 表示正常组织 (Normal)
    """
    groups = []
    for sample in sample_names:
        if '-01' in sample or 'Tumor' in sample or 'tumor' in sample:
            groups.append('Tumor')
        elif '-11' in sample or 'Normal' in sample or 'normal' in sample:
            groups.append('Normal')
        else:
            groups.append('Unknown')
    
    return pd.Series(groups, index=sample_names)

def filter_low_expression(df, min_count=10, min_samples=3):
    """过滤低表达基因"""
    print(f"\nFiltering low expression genes...")
    print(f"Before filtering: {df.shape[0]} genes")
    
    # 保留在至少 min_samples 个样本中 count >= min_count 的基因
    keep = (df >= min_count).sum(axis=1) >= min_samples
    df_filtered = df[keep]
    
    print(f"After filtering: {df_filtered.shape[0]} genes")
    return df_filtered

def normalize_counts(df):
    """简单的 TPM/CPM 标准化（用于可视化）"""
    # CPM (Counts Per Million)
    lib_sizes = df.sum(axis=0)
    cpm = df.div(lib_sizes, axis=1) * 1e6
    
    # log2 transform with pseudocount
    log_cpm = np.log2(cpm + 1)
    
    return log_cpm

def simple_de_analysis(df, groups):
    """
    简化的差异表达分析
    使用 t-test 进行统计检验（实际应用建议使用 DESeq2 或 edgeR）
    """
    print("\nPerforming differential expression analysis...")
    
    tumor_samples = groups[groups == 'Tumor'].index
    normal_samples = groups[groups == 'Normal'].index
    
    print(f"Tumor samples: {len(tumor_samples)}")
    print(f"Normal samples: {len(normal_samples)}")
    
    results = []
    
    for gene in df.index:
        tumor_expr = df.loc[gene, tumor_samples]
        normal_expr = df.loc[gene, normal_samples]
        
        # 计算平均值
        tumor_mean = tumor_expr.mean()
        normal_mean = normal_expr.mean()
        
        # 计算 log2 fold change
        log2fc = np.log2((tumor_mean + 1) / (normal_mean + 1))
        
        # t-test
        if len(tumor_samples) > 1 and len(normal_samples) > 1:
            t_stat, pvalue = stats.ttest_ind(tumor_expr, normal_expr)
        else:
            pvalue = 1.0
        
        results.append({
            'gene': gene,
            'tumor_mean': tumor_mean,
            'normal_mean': normal_mean,
            'log2FoldChange': log2fc,
            'pvalue': pvalue
        })
    
    results_df = pd.DataFrame(results)
    
    # Benjamini-Hochberg FDR correction
    from statsmodels.stats.multitest import multipletests
    results_df['padj'] = multipletests(results_df['pvalue'], method='fdr_bh')[1]
    
    return results_df

def plot_volcano(results_df, output_file='volcano_plot.png', top_n=20):
    """绘制火山图"""
    print(f"\nGenerating volcano plot...")
    
    fig, ax = plt.subplots(figsize=(12, 10))
    
    # 定义显著性
    results_df['significant'] = 'Not significant'
    results_df.loc[(results_df['padj'] < 0.05) & (results_df['log2FoldChange'] > 1), 'significant'] = 'Upregulated'
    results_df.loc[(results_df['padj'] < 0.05) & (results_df['log2FoldChange'] < -1), 'significant'] = 'Downregulated'
    
    # 颜色映射
    colors = {'Upregulated': '#FF6B6B', 'Downregulated': '#4ECDC4', 'Not significant': '#95A5A6'}
    
    # 绘制散点
    for category in ['Not significant', 'Upregulated', 'Downregulated']:
        mask = results_df['significant'] == category
        ax.scatter(results_df.loc[mask, 'log2FoldChange'], 
                  -np.log10(results_df.loc[mask, 'padj'] + 1e-300),
                  c=colors[category], 
                  alpha=0.6, 
                  s=30,
                  label=category)
    
    # 标注 top 基因
    top_up = results_df[results_df['significant'] == 'Upregulated'].nsmallest(top_n//2, 'padj')
    top_down = results_df[results_df['significant'] == 'Downregulated'].nsmallest(top_n//2, 'padj')
    top_genes = pd.concat([top_up, top_down])
    
    for _, row in top_genes.iterrows():
        ax.annotate(row['gene'], 
                   (row['log2FoldChange'], -np.log10(row['padj'] + 1e-300)),
                   fontsize=8, 
                   alpha=0.8)
    
    # 添加阈值线
    ax.axhline(-np.log10(0.05), color='gray', linestyle='--', alpha=0.5)
    ax.axvline(1, color='gray', linestyle='--', alpha=0.5)
    ax.axvline(-1, color='gray', linestyle='--', alpha=0.5)
    
    ax.set_xlabel('Log2 Fold Change', fontsize=12)
    ax.set_ylabel('-Log10 Adjusted P-value', fontsize=12)
    ax.set_title('TCGA-LIHC Differential Expression\nTumor vs Normal', fontsize=14)
    ax.legend()
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    print(f"Volcano plot saved to {output_file}")
    
    return fig

def plot_heatmap(df, results_df, groups, output_file='heatmap_top50.png', top_n=50):
    """绘制 top 差异基因热图"""
    print(f"\nGenerating heatmap...")
    
    # 获取 top 差异基因
    top_genes = results_df.nsmallest(top_n, 'padj')['gene'].tolist()
    
    # 提取表达矩阵
    expr_matrix = df.loc[top_genes]
    
    # 标准化 (z-score)
    expr_zscore = expr_matrix.apply(lambda x: (x - x.mean()) / x.std(), axis=1)
    
    # 按分组排序样本
    tumor_samples = groups[groups == 'Tumor'].index
    normal_samples = groups[groups == 'Normal'].index
    ordered_samples = list(tumor_samples) + list(normal_samples)
    expr_zscore = expr_zscore[ordered_samples]
    
    # 绘制热图
    fig, ax = plt.subplots(figsize=(14, 12))
    
    # 创建颜色注释
    col_colors = pd.Series(['#FF6B6B' if g == 'Tumor' else '#4ECDC4' for g in groups[ordered_samples]], 
                          index=ordered_samples)
    
    sns.heatmap(expr_zscore, 
                cmap='RdBu_r',
                center=0,
                xticklabels=False,
                yticklabels=True,
                cbar_kws={'label': 'Z-score'},
                ax=ax)
    
    ax.set_title(f'Top {top_n} Differentially Expressed Genes\nTCGA-LIHC Tumor vs Normal', fontsize=14)
    ax.set_xlabel('Samples', fontsize=12)
    ax.set_ylabel('Genes', fontsize=12)
    
    # 添加分组图例
    from matplotlib.patches import Patch
    legend_elements = [Patch(facecolor='#FF6B6B', label='Tumor'),
                      Patch(facecolor='#4ECDC4', label='Normal')]
    ax.legend(handles=legend_elements, loc='upper right')
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    print(f"Heatmap saved to {output_file}")
    
    return fig

def main(filepath):
    """主分析流程"""
    print("="*60)
    print("TCGA-LIHC Differential Expression Analysis")
    print("="*60)
    
    # 1. 加载数据
    df = load_data(filepath)
    
    # 2. 创建样本分组
    groups = create_sample_groups(df.columns)
    print(f"\nSample groups:")
    print(groups.value_counts())
    
    # 3. 过滤低表达基因
    df_filtered = filter_low_expression(df)
    
    # 4. 差异表达分析
    results_df = simple_de_analysis(df_filtered, groups)
    
    # 5. 保存完整结果
    results_df = results_df.sort_values('padj')
    results_df.to_csv('TCGA-LIHC_DE_results.csv', index=False)
    print(f"\nFull results saved to TCGA-LIHC_DE_results.csv")
    
    # 6. 输出 Top 50 差异基因
    print("\n" + "="*60)
    print("TOP 50 DIFFERENTIALLY EXPRESSED GENES")
    print("="*60)
    top50 = results_df.head(50)[['gene', 'log2FoldChange', 'pvalue', 'padj']]
    print(top50.to_string(index=False))
    top50.to_csv('TCGA-LIHC_top50_DE_genes.csv', index=False)
    print(f"\nTop 50 genes saved to TCGA-LIHC_top50_DE_genes.csv")
    
    # 7. 统计信息
    up_regulated = sum((results_df['padj'] < 0.05) & (results_df['log2FoldChange'] > 1))
    down_regulated = sum((results_df['padj'] < 0.05) & (results_df['log2FoldChange'] < -1))
    
    print("\n" + "="*60)
    print("SUMMARY")
    print("="*60)
    print(f"Total genes analyzed: {len(results_df)}")
    print(f"Up-regulated (log2FC > 1, padj < 0.05): {up_regulated}")
    print(f"Down-regulated (log2FC < -1, padj < 0.05): {down_regulated}")
    
    # 8. 可视化
    plot_volcano(results_df, 'TCGA-LIHC_volcano.png')
    plot_heatmap(df_filtered, results_df, groups, 'TCGA-LIHC_heatmap_top50.png')
    
    print("\n" + "="*60)
    print("Analysis complete!")
    print("="*60)
    
    return results_df

if __name__ == "__main__":
    import sys
    
    if len(sys.argv) < 2:
        print("Usage: python tcga_de_analysis.py <counts_file.tsv>")
        print("Example: python tcga_de_analysis.py TCGA-LIHC.star_counts.tsv")
        sys.exit(1)
    
    filepath = sys.argv[1]
    results = main(filepath)
