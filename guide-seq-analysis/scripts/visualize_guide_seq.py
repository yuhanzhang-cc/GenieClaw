#!/usr/bin/env python3
"""
Guide-seq 结果可视化
"""

import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd
import numpy as np
import argparse
from pathlib import Path

# 设置中文字体
plt.rcParams['font.sans-serif'] = ['DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False

def plot_off_target_summary(df, output_prefix):
    """绘制脱靶位点总结图"""
    
    fig = plt.figure(figsize=(16, 12))
    gs = fig.add_gridspec(3, 2, hspace=0.3, wspace=0.3)
    
    # 1. Read count 分布
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.hist(df['read_count'], bins=50, edgecolor='black', alpha=0.7, color='steelblue')
    ax1.set_xlabel('Read Count')
    ax1.set_ylabel('Number of Sites')
    ax1.set_title('Off-target Site Read Count Distribution')
    ax1.set_yscale('log')
    ax1.axvline(df['read_count'].median(), color='red', linestyle='--', 
                label=f'Median: {df["read_count"].median():.1f}')
    ax1.legend()
    
    # 2. 染色体分布
    ax2 = fig.add_subplot(gs[0, 1])
    chrom_counts = df['chrom'].value_counts().head(15)
    colors = ['crimson' if 'on' in str(chrom).lower() else 'steelblue' 
              for chrom in chrom_counts.index]
    bars = ax2.bar(range(len(chrom_counts)), chrom_counts.values, color=colors)
    ax2.set_xticks(range(len(chrom_counts)))
    ax2.set_xticklabels(chrom_counts.index, rotation=45, ha='right')
    ax2.set_xlabel('Chromosome')
    ax2.set_ylabel('Number of Off-target Sites')
    ax2.set_title('Off-target Sites by Chromosome')
    
    # 3. Top 位点
    ax3 = fig.add_subplot(gs[1, :])
    top_n = min(20, len(df))
    top_sites = df.head(top_n).copy()
    
    # 创建标签
    labels = []
    colors_list = []
    for _, row in top_sites.iterrows():
        label = f"{row['chrom']}:{row['start']}"
        labels.append(label)
        # On-target 标红
        if 'site_type' in row and 'on' in str(row['site_type']).lower():
            colors_list.append('crimson')
        else:
            colors_list.append('steelblue')
    
    bars = ax3.barh(range(len(top_sites)), top_sites['read_count'], color=colors_list)
    ax3.set_yticks(range(len(top_sites)))
    ax3.set_yticklabels(labels)
    ax3.set_xlabel('Read Count')
    ax3.set_title(f'Top {top_n} Sites by Read Count')
    ax3.invert_yaxis()
    
    # 添加数值标签
    for i, (idx, row) in enumerate(top_sites.iterrows()):
        ax3.text(row['read_count'] + max(top_sites['read_count']) * 0.01, i, 
                str(row['read_count']), va='center', fontsize=8)
    
    # 4. 链方向分布
    ax4 = fig.add_subplot(gs[2, 0])
    strand_counts = df['strand'].value_counts()
    ax4.pie(strand_counts.values, labels=strand_counts.index, autopct='%1.1f%%',
            colors=['lightcoral', 'lightblue'])
    ax4.set_title('Strand Distribution')
    
    # 5. 累积分布
    ax5 = fig.add_subplot(gs[2, 1])
    sorted_counts = np.sort(df['read_count'].values)[::-1]
    cumulative = np.cumsum(sorted_counts)
    ax5.plot(range(1, len(cumulative) + 1), cumulative, linewidth=2, color='steelblue')
    ax5.set_xlabel('Site Rank')
    ax5.set_ylabel('Cumulative Read Count')
    ax5.set_title('Cumulative Read Count Distribution')
    ax5.grid(True, alpha=0.3)
    
    plt.savefig(f"{output_prefix}_summary.png", dpi=300, bbox_inches='tight')
    print(f"Summary plot saved to: {output_prefix}_summary.png")
    plt.close()

def plot_genome_distribution(df, output_file, ref_sizes=None):
    """绘制基因组分布图"""
    
    fig, axes = plt.subplots(2, 1, figsize=(18, 10))
    
    # 染色体排序
    chrom_order = [f"chr{i}" for i in list(range(1, 23)) + ['X', 'Y']]
    df['chrom_cat'] = pd.Categorical(df['chrom'], categories=chrom_order, ordered=True)
    df_sorted = df.sort_values('chrom_cat')
    
    # 1. 曼哈顿图风格
    ax1 = axes[0]
    
    # 计算累积位置
    cumulative_pos = 0
    chrom_offsets = {}
    
    for chrom in chrom_order:
        chrom_data = df_sorted[df_sorted['chrom'] == chrom]
        if len(chrom_data) > 0:
            x_positions = chrom_data['start'].values + cumulative_pos
            colors = ['crimson' if 'on' in str(t).lower() else 'steelblue' 
                     for t in chrom_data.get('site_type', ['off-target'] * len(chrom_data))]
            ax1.scatter(x_positions, chrom_data['read_count'], 
                       c=colors, s=30, alpha=0.6)
            chrom_offsets[chrom] = cumulative_pos
            # 假设每个染色体 250Mb
            cumulative_pos += 250_000_000
    
    ax1.set_xlabel('Chromosome')
    ax1.set_ylabel('Read Count')
    ax1.set_title('Off-target Sites Across Genome (Manhattan Plot)')
    ax1.set_yscale('log')
    
    # 添加染色体标签
    mid_points = [chrom_offsets.get(chrom, 0) + 125_000_000 for chrom in chrom_order if chrom in chrom_offsets]
    labels = [chrom for chrom in chrom_order if chrom in chrom_offsets]
    ax1.set_xticks(mid_points)
    ax1.set_xticklabels(labels)
    
    # 2. 染色体密度热图
    ax2 = axes[1]
    
    chrom_counts = df['chrom'].value_counts().reindex(chrom_order, fill_value=0)
    chrom_matrix = chrom_counts.values.reshape(1, -1)
    
    im = ax2.imshow(chrom_matrix, cmap='YlOrRd', aspect='auto')
    ax2.set_xticks(range(len(chrom_order)))
    ax2.set_xticklabels(chrom_order, rotation=45, ha='right')
    ax2.set_yticks([])
    ax2.set_title('Off-target Site Density by Chromosome')
    plt.colorbar(im, ax=ax2, label='Number of Sites')
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    print(f"Genome distribution plot saved to: {output_file}")
    plt.close()

def generate_report(df, output_file):
    """生成分析报告"""
    
    with open(output_file, 'w') as f:
        f.write("# Guide-seq Analysis Report\n\n")
        
        f.write("## Summary Statistics\n\n")
        f.write(f"- **Total sites detected**: {len(df)}\n")
        f.write(f"- **Total reads**: {df['read_count'].sum()}\n")
        f.write(f"- **Mean read count**: {df['read_count'].mean():.2f}\n")
        f.write(f"- **Median read count**: {df['read_count'].median():.2f}\n")
        f.write(f"- **Max read count**: {df['read_count'].max()}\n")
        f.write(f"- **Sites with ≥10 reads**: {len(df[df['read_count'] >= 10])}\n")
        f.write(f"- **Sites with ≥100 reads**: {len(df[df['read_count'] >= 100])}\n\n")
        
        f.write("## Top 10 Sites\n\n")
        f.write("| Rank | Chromosome | Start | Read Count | Strand |\n")
        f.write("|------|-----------|-------|-----------|--------|\n")
        for i, (_, row) in enumerate(df.head(10).iterrows(), 1):
            f.write(f"| {i} | {row['chrom']} | {row['start']} | {row['read_count']} | {row['strand']} |\n")
        
        f.write("\n## Chromosome Distribution\n\n")
        chrom_dist = df['chrom'].value_counts().head(10)
        f.write("| Chromosome | Number of Sites |\n")
        f.write("|-----------|----------------|\n")
        for chrom, count in chrom_dist.items():
            f.write(f"| {chrom} | {count} |\n")
        
        f.write("\n## Interpretation\n\n")
        
        # 自动解读
        top_site = df.iloc[0]
        second_site = df.iloc[1] if len(df) > 1 else None
        
        if 'site_type' in df.columns and any(df['site_type'].str.contains('on', case=False)):
            on_target = df[df['site_type'].str.contains('on', case=False)]
            if len(on_target) > 0:
                ot_reads = df[~df['site_type'].str.contains('on', case=False)]['read_count'].sum()
                ratio = ot_reads / on_target['read_count'].sum()
                f.write(f"- **On-target efficiency**: {on_target['read_count'].sum()} reads\n")
                f.write(f"- **Off-target index (OTI)**: {ratio:.4f}\n")
                if ratio < 0.1:
                    f.write("- **Assessment**: Low off-target activity ✓\n")
                elif ratio < 0.5:
                    f.write("- **Assessment**: Moderate off-target activity ⚠\n")
                else:
                    f.write("- **Assessment**: High off-target activity ✗\n")
        
        f.write("\n---\n")
        f.write(f"*Report generated by Guide-seq Analysis Pipeline*\n")
    
    print(f"Report saved to: {output_file}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Guide-seq Visualization')
    parser.add_argument('input', help='Input CSV file with off-target results')
    parser.add_argument('--output', default='guide_seq_viz', help='Output prefix')
    
    args = parser.parse_args()
    
    # 读取数据
    df = pd.read_csv(args.input)
    print(f"Loaded {len(df)} sites from {args.input}")
    
    # 生成可视化
    plot_off_target_summary(df, args.output)
    plot_genome_distribution(df, f"{args.output}_genome.png")
    generate_report(df, f"{args.output}_report.md")
    
    print("\nVisualization complete!")
