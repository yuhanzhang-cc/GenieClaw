#!/usr/bin/env python3
"""
Pancreas 数据集 Benchmark - 测试所有5种整合方法
"""

import sys
import numpy as np
import scanpy as sc
import pandas as pd
import time
import warnings
from pathlib import Path
import json

warnings.filterwarnings('ignore')

# 导入我们的模块
from dataset_profiler import DatasetProfiler
from experience_db import ExperienceDB
from self_updating_agent import IntegrationRunner, TrainingResult

# 设置路径
DATA_PATH = '/home/cxsy2/.openclaw/workspace/data/scib_benchmark/human_pancreas_norm_complexBatch.h5ad'
OUTPUT_DIR = Path('/home/cxsy2/.openclaw/workspace/projects/scib_agent/pancreas_benchmark')
OUTPUT_DIR.mkdir(exist_ok=True)


def load_and_prepare_data():
    """加载并准备数据"""
    print("=" * 70)
    print("加载 Pancreas 数据集...")
    print("=" * 70)
    
    adata = sc.read_h5ad(DATA_PATH)
    
    # 重命名批次列为 'batch' 以符合标准
    adata.obs['batch'] = adata.obs['tech']
    adata.obs['cell_type'] = adata.obs['celltype']
    
    print(f"细胞数: {adata.n_obs:,}")
    print(f"基因数: {adata.n_vars:,}")
    print(f"批次数: {adata.obs['batch'].nunique()}")
    print(f"细胞类型数: {adata.obs['cell_type'].nunique()}")
    
    # 预处理
    print("\n预处理数据...")
    sc.pp.filter_genes(adata, min_cells=3)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key='batch')
    sc.pp.scale(adata)
    sc.tl.pca(adata, svd_solver='arpack')
    
    print(f"预处理后基因数: {adata.n_vars:,}")
    print(f"高变基因数: {adata.var['highly_variable'].sum():,}")
    
    return adata


def extract_features(adata):
    """提取数据集特征"""
    print("\n" + "=" * 70)
    print("提取数据集特征...")
    print("=" * 70)
    
    profiler = DatasetProfiler(adata=adata, batch_key='batch', label_key='cell_type')
    features = profiler.profile()
    
    print(f"特征向量维度: {len(features.to_vector())}")
    print(f"\n关键特征:")
    print(f"  - 细胞数: {features.n_cells:,}")
    print(f"  - 基因数: {features.n_genes:,}")
    print(f"  - 批次数: {features.n_batches}")
    print(f"  - 细胞类型数: {features.n_cell_types}")
    print(f"  - 批次平衡度: {features.batch_balance_score:.3f}")
    print(f"  - 批次熵: {features.batch_entropy:.3f}")
    print(f"  - 稀疏度: {features.sparsity:.3f}")
    
    return features


def run_all_methods(adata):
    """运行所有整合方法"""
    print("\n" + "=" * 70)
    print("运行所有整合方法...")
    print("=" * 70)
    
    runner = IntegrationRunner()
    methods = ['No Integration', 'Harmony', 'scVI', 'Scanorama', 'BBKNN']
    
    results = []
    method_details = []
    
    for method in methods:
        print(f"\n{'='*70}")
        print(f"方法: {method}")
        print('='*70)
        
        try:
            start_time = time.time()
            
            # 复制数据避免污染
            adata_copy = adata.copy()
            
            # 运行方法
            performance = runner.run_method(
                adata=adata_copy,
                method=method,
                batch_key='batch',
                label_key='cell_type'
            )
            
            runtime = time.time() - start_time
            
            result = {
                'method': method,
                'performance': performance,
                'runtime': runtime,
                'success': True,
                'error': None
            }
            
            print(f"✅ 成功!")
            print(f"   Total Score: {performance.get('total', 0):.3f}")
            print(f"   Batch Correction: {performance.get('batch_correction', 0):.3f}")
            print(f"   Bio Conservation: {performance.get('bio_conservation', 0):.3f}")
            print(f"   Runtime: {runtime:.1f}s")
            
        except Exception as e:
            result = {
                'method': method,
                'performance': {},
                'runtime': 0,
                'success': False,
                'error': str(e)
            }
            print(f"❌ 失败: {e}")
        
        results.append(result)
        method_details.append(result)
    
    return results, method_details


def create_comparison_table(results):
    """创建对比表格"""
    print("\n" + "=" * 70)
    print("Benchmark 结果对比")
    print("=" * 70)
    
    # 提取数据
    data = []
    for r in results:
        if r['success']:
            data.append({
                'Method': r['method'],
                'Total': r['performance'].get('total', 0),
                'Batch_Corr': r['performance'].get('batch_correction', 0),
                'Bio_Cons': r['performance'].get('bio_conservation', 0),
                'Runtime(s)': r['runtime']
            })
    
    df = pd.DataFrame(data)
    df = df.sort_values('Total', ascending=False)
    
    print("\n" + df.to_string(index=False))
    
    # 保存结果
    df.to_csv(OUTPUT_DIR / 'benchmark_results.csv', index=False)
    print(f"\n结果已保存: {OUTPUT_DIR / 'benchmark_results.csv'}")
    
    return df


def save_full_results(results, features):
    """保存完整结果"""
    output = {
        'dataset': 'human_pancreas_norm_complexBatch',
        'n_cells': 16382,
        'n_genes': 19093,
        'n_batches': 9,
        'n_cell_types': 14,
        'features': features.to_dict(),
        'results': [
            {
                'method': r['method'],
                'success': r['success'],
                'performance': r['performance'],
                'runtime': r['runtime'],
                'error': r['error']
            }
            for r in results
        ]
    }
    
    with open(OUTPUT_DIR / 'full_results.json', 'w') as f:
        json.dump(output, f, indent=2)
    
    print(f"完整结果已保存: {OUTPUT_DIR / 'full_results.json'}")


def main():
    """主函数"""
    print("\n" + "="*70)
    print("🧬 Pancreas 数据集 Benchmark")
    print("="*70)
    
    # 1. 加载数据
    adata = load_and_prepare_data()
    
    # 2. 提取特征
    features = extract_features(adata)
    
    # 3. 运行所有方法
    results, method_details = run_all_methods(adata)
    
    # 4. 创建对比表
    df = create_comparison_table(results)
    
    # 5. 保存完整结果
    save_full_results(results, features)
    
    # 6. 总结
    print("\n" + "=" * 70)
    print("Benchmark 完成!")
    print("=" * 70)
    print(f"\n输出目录: {OUTPUT_DIR}")
    print(f"成功方法: {sum(1 for r in results if r['success'])}/{len(results)}")
    
    if len(df) > 0:
        best = df.iloc[0]
        print(f"\n最佳方法: {best['Method']}")
        print(f"  Total Score: {best['Total']:.3f}")
        print(f"  Batch Correction: {best['Batch_Corr']:.3f}")
        print(f"  Bio Conservation: {best['Bio_Cons']:.3f}")
    
    return results, features, df


if __name__ == '__main__':
    results, features, df = main()
