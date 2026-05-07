#!/usr/bin/env python3
"""
真正运行所有方法的批量 Benchmark
"""

import sys
import numpy as np
import scanpy as sc
import pandas as pd
import time
import warnings
from pathlib import Path
import json
from datetime import datetime

warnings.filterwarnings('ignore')
sc.settings.verbosity = 0

from dataset_profiler import DatasetProfiler
from experience_db import ExperienceDB, ExperienceRecord
from run_all_methods_real import run_method_real

# 数据集列表
DATASETS = [
    {
        'name': 'human_pancreas',
        'path': '/home/cxsy2/.openclaw/workspace/data/scib_benchmark/extracted/human_pancreas_norm_complexBatch.h5ad',
        'batch_key': 'tech',
        'label_key': 'celltype',
        'sample_n': 5000
    },
    {
        'name': 'Lung_atlas',
        'path': '/home/cxsy2/.openclaw/workspace/data/scib_benchmark/extracted/Lung_atlas_public.h5ad',
        'batch_key': 'batch',
        'label_key': 'cell_type',
        'sample_n': 5000
    },
    {
        'name': 'Immune_human',
        'path': '/home/cxsy2/.openclaw/workspace/data/scib_benchmark/extracted/Immune_ALL_human.h5ad',
        'batch_key': 'batch',
        'label_key': None,
        'sample_n': 5000
    },
]

OUTPUT_DIR = Path('/home/cxsy2/.openclaw/workspace/projects/scib_agent/real_benchmark_results')
OUTPUT_DIR.mkdir(exist_ok=True)


def preprocess(adata):
    """预处理"""
    # 清理
    X = adata.X.toarray() if hasattr(adata.X, 'toarray') else np.array(adata.X)
    if np.any(np.isnan(X)) or np.any(np.isinf(X)):
        X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)
        adata.X = X
    
    # 预处理
    sc.pp.filter_genes(adata, min_cells=3)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    
    if adata.n_vars > 2000:
        if 'batch' in adata.obs.columns or 'tech' in adata.obs.columns:
            batch_col = 'batch' if 'batch' in adata.obs.columns else 'tech'
            sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key=batch_col, subset=True)
        else:
            sc.pp.highly_variable_genes(adata, n_top_genes=2000, subset=True)
    
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, svd_solver='arpack', use_highly_variable=True)
    sc.pp.neighbors(adata, n_pcs=30)
    
    return adata


def benchmark_dataset(dataset_config):
    """Benchmark 单个数据集"""
    name = dataset_config['name']
    path = dataset_config['path']
    batch_key = dataset_config['batch_key']
    label_key = dataset_config['label_key']
    sample_n = dataset_config.get('sample_n', 5000)
    
    print(f"\n{'='*70}")
    print(f"📊 {name}")
    print('='*70)
    
    # 加载
    print(f"加载数据...")
    adata = sc.read_h5ad(path, backed='r')
    print(f"  原始: {adata.n_obs:,} 细胞 × {adata.n_vars:,} 基因")
    
    # 采样
    adata = adata.to_memory() if hasattr(adata, 'to_memory') else adata
    if adata.n_obs > sample_n:
        print(f"  采样到 {sample_n} 细胞...")
        sc.pp.subsample(adata, n_obs=sample_n, random_state=42)
    
    # 重命名列
    if batch_key in adata.obs.columns:
        adata.obs['batch'] = adata.obs[batch_key].astype(str)
    if label_key and label_key in adata.obs.columns:
        adata.obs['cell_type'] = adata.obs[label_key].astype(str)
    
    # 预处理
    print(f"预处理...")
    adata = preprocess(adata)
    print(f"  预处理后: {adata.n_obs:,} 细胞 × {adata.n_vars:,} 基因")
    
    # 提取特征
    print(f"提取特征...")
    try:
        profiler = DatasetProfiler(adata=adata, batch_key='batch', label_key='cell_type' if 'cell_type' in adata.obs.columns else 'batch')
        features = profiler.profile()
        print(f"  批次数: {features.n_batches}, 细胞类型: {features.n_cell_types}")
    except Exception as e:
        print(f"  特征提取失败: {e}")
        features = None
    
    # 运行所有方法
    methods = ['No Integration', 'Harmony', 'scVI', 'BBKNN']
    results = []
    
    for method in methods:
        print(f"\n  运行 {method}...")
        try:
            _, metrics, runtime = run_method_real(adata.copy(), method, 'batch', 'cell_type' if 'cell_type' in adata.obs.columns else None)
            
            result = {
                'method': method,
                'success': True,
                'performance': metrics,
                'runtime': runtime
            }
            print(f"    ✅ Total: {metrics['total']:.3f} (Batch: {metrics['batch_correction']:.3f}, Bio: {metrics['bio_conservation']:.3f})")
            print(f"    ⏱️  Runtime: {runtime:.1f}s")
            
        except Exception as e:
            result = {
                'method': method,
                'success': False,
                'performance': {'total': 0, 'batch_correction': 0, 'bio_conservation': 0},
                'runtime': 0,
                'error': str(e)
            }
            print(f"    ❌ 失败: {e}")
        
        results.append(result)
    
    # 保存结果
    output = {
        'dataset': name,
        'n_cells': adata.n_obs,
        'n_genes': adata.n_vars,
        'features': features.to_dict() if features else None,
        'results': results
    }
    
    result_file = OUTPUT_DIR / f'{name}_results.json'
    with open(result_file, 'w') as f:
        json.dump(output, f, indent=2)
    
    return output


def add_to_database(all_results):
    """加入经验数据库"""
    print(f"\n{'='*70}")
    print("加入经验数据库...")
    print('='*70)
    
    db = ExperienceDB('/home/cxsy2/.openclaw/workspace/projects/scib_agent/real_experiences.db')
    
    total_added = 0
    for dataset_result in all_results:
        if dataset_result is None:
            continue
        
        dataset_name = dataset_result['dataset']
        features_dict = dataset_result.get('features') or {}
        
        for result in dataset_result['results']:
            if not result['success']:
                continue
            
            record = ExperienceRecord(
                id=None,
                dataset_name=dataset_name,
                features=features_dict,
                method=result['method'],
                performance=result['performance'],
                runtime_seconds=result['runtime'],
                timestamp=datetime.now().isoformat(),
                version="1.0",
                notes=f"Real benchmark - {dataset_name}"
            )
            
            db.add_experience(record)
            total_added += 1
    
    print(f"✅ 成功添加 {total_added} 条经验记录")
    return total_added


def main():
    print("="*70)
    print("🧬 真正运行所有方法的批量 Benchmark")
    print("="*70)
    
    all_results = []
    
    for i, dataset in enumerate(DATASETS, 1):
        print(f"\n[{i}/{len(DATASETS)}]", end=' ')
        result = benchmark_dataset(dataset)
        all_results.append(result)
    
    # 加入数据库
    add_to_database(all_results)
    
    # 总结
    print(f"\n{'='*70}")
    print("Benchmark 完成!")
    print('='*70)
    
    # 打印对比表
    print("\n📊 结果对比:")
    print(f"{'Dataset':<20} {'Method':<20} {'Total':<8} {'Batch':<8} {'Bio':<8} {'Time(s)':<10}")
    print("-" * 80)
    
    for dataset_result in all_results:
        if dataset_result:
            name = dataset_result['dataset']
            for r in dataset_result['results']:
                if r['success']:
                    print(f"{name:<20} {r['method']:<20} {r['performance']['total']:<8.3f} "
                          f"{r['performance']['batch_correction']:<8.3f} {r['performance']['bio_conservation']:<8.3f} "
                          f"{r['runtime']:<10.1f}")
    
    print(f"\n输出目录: {OUTPUT_DIR}")


if __name__ == '__main__':
    main()
