#!/usr/bin/env python3
"""
Performance Analysis - 性能分析工具
可视化训练结果和推荐系统性能
"""

import json
import sqlite3
import numpy as np
import pandas as pd
from pathlib import Path
from typing import Dict, List
import matplotlib.pyplot as plt
import seaborn as sns

from experience_db import ExperienceDB, ExperienceRecord


def load_experiences(db_path: str) -> pd.DataFrame:
    """从数据库加载经验记录为 DataFrame"""
    db = ExperienceDB(db_path)
    records = db.get_all_experiences()
    
    data = []
    for record in records:
        row = {
            'dataset': record.dataset_name,
            'method': record.method,
            'total_score': record.performance.get('total', 0),
            'batch_correction': record.performance.get('batch_correction', 0),
            'bio_conservation': record.performance.get('bio_conservation', 0),
            'runtime': record.runtime_seconds,
            'timestamp': record.timestamp,
        }
        
        # 添加特征
        features = record.features
        row.update({
            'n_cells': features.get('n_cells', 0),
            'n_genes': features.get('n_genes', 0),
            'n_batches': features.get('n_batches', 0),
            'n_cell_types': features.get('n_cell_types', 0),
            'batch_entropy': features.get('batch_entropy', 0),
            'pcr_batch_r2': features.get('pcr_batch_r2', 0),
            'sparsity': features.get('sparsity', 0),
        })
        
        data.append(row)
    
    return pd.DataFrame(data)


def plot_method_performance(df: pd.DataFrame, output_dir: Path):
    """绘制各方法性能对比"""
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    
    # 1. 总分分布箱线图
    ax1 = axes[0, 0]
    methods = df['method'].unique()
    scores_by_method = [df[df['method'] == m]['total_score'].values for m in methods]
    bp = ax1.boxplot(scores_by_method, labels=methods, patch_artist=True)
    for patch in bp['boxes']:
        patch.set_facecolor('lightblue')
    ax1.set_ylabel('Total Score')
    ax1.set_title('Method Performance Distribution')
    ax1.tick_params(axis='x', rotation=45)
    
    # 2. Batch Correction vs Bio Conservation
    ax2 = axes[0, 1]
    for method in methods:
        method_df = df[df['method'] == method]
        ax2.scatter(method_df['batch_correction'], method_df['bio_conservation'],
                   label=method, alpha=0.6, s=60)
    ax2.set_xlabel('Batch Correction')
    ax2.set_ylabel('Bio Conservation')
    ax2.set_title('Batch Correction vs Bio Conservation')
    ax2.legend()
    ax2.grid(True, alpha=0.3)
    
    # 3. 运行时间对比
    ax3 = axes[1, 0]
    runtime_data = []
    runtime_labels = []
    for method in methods:
        method_df = df[df['method'] == method]
        if not method_df.empty:
            runtime_data.append(method_df['runtime'].values)
            runtime_labels.append(method)
    
    if runtime_data:
        bp2 = ax3.boxplot(runtime_data, labels=runtime_labels, patch_artist=True)
        for patch in bp2['boxes']:
            patch.set_facecolor('lightgreen')
        ax3.set_ylabel('Runtime (seconds)')
        ax3.set_title('Method Runtime Comparison')
        ax3.tick_params(axis='x', rotation=45)
    
    # 4. 方法成功率
    ax4 = axes[1, 1]
    method_stats = df.groupby('method').agg({
        'total_score': ['mean', 'std', 'count']
    }).reset_index()
    method_stats.columns = ['method', 'mean_score', 'std_score', 'count']
    
    bars = ax4.bar(method_stats['method'], method_stats['mean_score'],
                   yerr=method_stats['std_score'], capsize=5,
                   color='coral', alpha=0.7)
    ax4.set_ylabel('Mean Total Score')
    ax4.set_title('Average Performance by Method')
    ax4.tick_params(axis='x', rotation=45)
    
    # 在柱状图上添加数值
    for bar, count in zip(bars, method_stats['count']):
        height = bar.get_height()
        ax4.text(bar.get_x() + bar.get_width()/2., height,
                f'n={int(count)}',
                ha='center', va='bottom', fontsize=8)
    
    plt.tight_layout()
    output_path = output_dir / 'method_performance.png'
    plt.savefig(output_path, dpi=150, bbox_inches='tight')
    print(f"✅ 保存: {output_path}")
    plt.close()


def plot_feature_importance(df: pd.DataFrame, output_dir: Path):
    """分析特征与性能的关系"""
    fig, axes = plt.subplots(2, 3, figsize=(15, 10))
    axes = axes.flatten()
    
    features = ['n_cells', 'n_batches', 'n_cell_types', 'batch_entropy', 
                'pcr_batch_r2', 'sparsity']
    
    for idx, feature in enumerate(features):
        ax = axes[idx]
        
        # 计算每个特征分箱的平均性能
        df['feature_bin'] = pd.qcut(df[feature], q=4, duplicates='drop')
        
        for method in df['method'].unique():
            method_df = df[df['method'] == method]
            if not method_df.empty and 'feature_bin' in method_df.columns:
                bin_performance = method_df.groupby('feature_bin')['total_score'].mean()
                bin_centers = [interval.mid for interval in bin_performance.index]
                ax.plot(bin_centers, bin_performance.values, marker='o', label=method)
        
        ax.set_xlabel(feature)
        ax.set_ylabel('Mean Total Score')
        ax.set_title(f'Performance vs {feature}')
        ax.legend(fontsize=8)
        ax.grid(True, alpha=0.3)
    
    plt.tight_layout()
    output_path = output_dir / 'feature_importance.png'
    plt.savefig(output_path, dpi=150, bbox_inches='tight')
    print(f"✅ 保存: {output_path}")
    plt.close()


def plot_dataset_comparison(df: pd.DataFrame, output_dir: Path):
    """对比不同数据集上各方法的表现"""
    datasets = df['dataset'].unique()
    
    if len(datasets) <= 1:
        print("⚠️  只有一个数据集，跳过对比图")
        return
    
    n_datasets = len(datasets)
    fig, axes = plt.subplots(1, n_datasets, figsize=(6*n_datasets, 5))
    
    if n_datasets == 1:
        axes = [axes]
    
    for idx, dataset in enumerate(datasets):
        ax = axes[idx]
        dataset_df = df[df['dataset'] == dataset]
        
        # 热力图：方法 vs 指标
        pivot = dataset_df.pivot_table(
            values=['total_score', 'batch_correction', 'bio_conservation'],
            index='method',
            aggfunc='mean'
        )
        
        sns.heatmap(pivot, annot=True, fmt='.3f', cmap='RdYlGn',
                   center=0.5, vmin=0, vmax=1, ax=ax)
        ax.set_title(f'{dataset}')
    
    plt.tight_layout()
    output_path = output_dir / 'dataset_comparison.png'
    plt.savefig(output_path, dpi=150, bbox_inches='tight')
    print(f"✅ 保存: {output_path}")
    plt.close()


def generate_performance_report(df: pd.DataFrame, output_path: Path):
    """生成性能报告"""
    report = []
    report.append("="*70)
    report.append("Self-Updating Agent 性能分析报告")
    report.append("="*70)
    report.append("")
    
    # 总体统计
    report.append("📊 总体统计")
    report.append("-"*70)
    report.append(f"总记录数: {len(df)}")
    report.append(f"数据集数: {df['dataset'].nunique()}")
    report.append(f"方法数: {df['method'].nunique()}")
    report.append("")
    
    # 方法性能排名
    report.append("🏆 方法性能排名")
    report.append("-"*70)
    method_ranking = df.groupby('method')['total_score'].agg(['mean', 'std', 'count'])
    method_ranking = method_ranking.sort_values('mean', ascending=False)
    
    for idx, (method, row) in enumerate(method_ranking.iterrows(), 1):
        report.append(f"{idx}. {method}")
        report.append(f"   平均分: {row['mean']:.3f} ± {row['std']:.3f}")
        report.append(f"   测试次数: {int(row['count'])}")
    report.append("")
    
    # 各数据集最佳方法
    report.append("📈 各数据集最佳方法")
    report.append("-"*70)
    for dataset in df['dataset'].unique():
        dataset_df = df[df['dataset'] == dataset]
        best = dataset_df.loc[dataset_df['total_score'].idxmax()]
        report.append(f"{dataset}:")
        report.append(f"  最佳方法: {best['method']}")
        report.append(f"  总分: {best['total_score']:.3f}")
        report.append(f"  Batch校正: {best['batch_correction']:.3f}")
        report.append(f"  Bio保留: {best['bio_conservation']:.3f}")
    report.append("")
    
    # 特征与性能相关性
    report.append("🔍 特征与性能相关性")
    report.append("-"*70)
    features = ['n_cells', 'n_batches', 'n_cell_types', 'batch_entropy', 
                'pcr_batch_r2', 'sparsity']
    
    for feature in features:
        if feature in df.columns:
            corr = df[feature].corr(df['total_score'])
            report.append(f"  {feature}: {corr:.3f}")
    report.append("")
    
    report.append("="*70)
    
    # 写入文件
    report_text = "\n".join(report)
    with open(output_path, 'w') as f:
        f.write(report_text)
    
    print(report_text)
    print(f"\n💾 报告已保存到: {output_path}")


def main():
    import argparse
    
    parser = argparse.ArgumentParser(description='分析 Self-Updating Agent 性能')
    parser.add_argument('--db', default='experiences.db',
                       help='经验数据库路径')
    parser.add_argument('--output-dir', default='analysis_output',
                       help='输出目录')
    
    args = parser.parse_args()
    
    # 创建输出目录
    output_dir = Path(args.output_dir)
    output_dir.mkdir(exist_ok=True)
    
    print("="*70)
    print("📊 加载数据...")
    print("="*70)
    
    try:
        df = load_experiences(args.db)
        print(f"✅ 加载 {len(df)} 条记录")
        print(f"   数据集: {df['dataset'].nunique()} 个")
        print(f"   方法: {df['method'].nunique()} 个")
    except Exception as e:
        print(f"❌ 加载失败: {e}")
        return
    
    if len(df) == 0:
        print("⚠️  数据库为空，无法分析")
        return
    
    print("\n" + "="*70)
    print("📈 生成可视化...")
    print("="*70)
    
    # 生成图表
    try:
        plot_method_performance(df, output_dir)
    except Exception as e:
        print(f"⚠️  方法性能图生成失败: {e}")
    
    try:
        plot_feature_importance(df, output_dir)
    except Exception as e:
        print(f"⚠️  特征重要性图生成失败: {e}")
    
    try:
        plot_dataset_comparison(df, output_dir)
    except Exception as e:
        print(f"⚠️  数据集对比图生成失败: {e}")
    
    # 生成报告
    print("\n" + "="*70)
    print("📝 生成报告...")
    print("="*70)
    
    report_path = output_dir / 'performance_report.txt'
    generate_performance_report(df, report_path)
    
    print("\n" + "="*70)
    print("✅ 分析完成!")
    print(f"输出目录: {output_dir.absolute()}")
    print("="*70)


if __name__ == "__main__":
    main()