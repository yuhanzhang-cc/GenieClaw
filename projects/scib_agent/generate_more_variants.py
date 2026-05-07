#!/usr/bin/env python3
"""
生成更多数据集变体
通过对现有数据进行子采样、添加噪声等方式扩充数据集
"""

import numpy as np
import scanpy as sc
import pandas as pd
from pathlib import Path
import json
from datetime import datetime

from dataset_profiler import DatasetProfiler
from experience_db import ExperienceDB, ExperienceRecord
from run_all_methods_extended import run_method_extended_v2

# 原始数据集
BASE_DATASETS = [
    {
        'name': 'human_pancreas',
        'path': '/home/cxsy2/.openclaw/workspace/data/scib_benchmark/extracted/human_pancreas_norm_complexBatch.h5ad',
        'batch_key': 'tech',
        'label_key': 'celltype',
    },
    {
        'name': 'Lung_atlas',
        'path': '/home/cxsy2/.openclaw/workspace/data/scib_benchmark/extracted/Lung_atlas_public.h5ad',
        'batch_key': 'batch',
        'label_key': 'cell_type',
    },
    {
        'name': 'Immune_human',
        'path': '/home/cxsy2/.openclaw/workspace/data/scib_benchmark/extracted/Immune_ALL_human.h5ad',
        'batch_key': 'batch',
        'label_key': None,
    },
]

OUTPUT_DIR = Path('/home/cxsy2/.openclaw/workspace/projects/scib_agent/variants_benchmark_results')
OUTPUT_DIR.mkdir(exist_ok=True)


def preprocess(adata):
    """预处理"""
    X = adata.X.toarray() if hasattr(adata.X, 'toarray') else np.array(adata.X)
    if np.any(np.isnan(X)) or np.any(np.isinf(X)):
        X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)
        adata.X = X
    
    sc.pp.filter_genes(adata, min_cells=3)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    
    if adata.n_vars > 2000:
        batch_cols = [c for c in adata.obs.columns if 'batch' in c.lower() or 'tech' in c.lower()]
        if batch_cols:
            sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key=batch_cols[0], subset=True)
        else:
            sc.pp.highly_variable_genes(adata, n_top_genes=2000, subset=True)
    
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, svd_solver='arpack', use_highly_variable=True)
    sc.pp.neighbors(adata, n_pcs=30)
    
    return adata


def create_variant(adata, variant_type, params):
    """创建数据集变体"""
    adata_var = adata.copy()
    
    if variant_type == 'subsample':
        # 子采样
        n_obs = params.get('n_obs', 2000)
        if adata_var.n_obs > n_obs:
            sc.pp.subsample(adata_var, n_obs=n_obs, random_state=42)
    
    elif variant_type == 'noise':
        # 添加噪声
        noise_level = params.get('noise_level', 0.1)
        X = adata_var.X.toarray() if hasattr(adata_var.X, 'toarray') else np.array(adata_var.X)
        noise = np.random.normal(0, noise_level, X.shape)
        adata_var.X = X + noise
    
    elif variant_type == 'high_var_genes':
        # 使用不同数量的高变基因
        n_genes = params.get('n_genes', 1000)
        sc.pp.highly_variable_genes(adata_var, n_top_genes=n_genes)
    
    return adata_var


def benchmark_variant(base_name, variant_name, adata, batch_key, label_key):
    """Benchmark 单个变体"""
    print(f"\n{'='*70}")
    print(f"📊 {base_name} - {variant_name}")
    print('='*70)
    
    # 重命名列
    adata.obs['batch'] = adata.obs[batch_key].astype(str)
    if label_key and label_key in adata.obs.columns:
        adata.obs['cell_type'] = adata.obs[label_key].astype(str)
    
    # 预处理
    print(f"预处理...")
    adata = preprocess(adata)
    print(f"  细胞数: {adata.n_obs:,}, 基因数: {adata.n_vars:,}")
    
    # 提取特征
    print(f"提取特征...")
    try:
        label_col = 'cell_type' if 'cell_type' in adata.obs.columns else 'batch'
        profiler = DatasetProfiler(adata=adata, batch_key='batch', label_key=label_col)
        features = profiler.profile()
        print(f"  批次数: {features.n_batches}, 细胞类型: {features.n_cell_types}")
    except Exception as e:
        print(f"  特征提取失败: {e}")
        features = None
    
    # 运行所有 10 种方法 (只运行前5种快的)
    methods = ['No Integration', 'Harmony', 'Scanorama', 'ComBat', 'BBKNN']
    results = []
    
    for method in methods:
        print(f"\n  运行 {method}...")
        try:
            _, metrics, runtime = run_method_extended_v2(
                adata.copy(), 
                method, 
                'batch', 
                'cell_type' if 'cell_type' in adata.obs.columns else None
            )
            
            result = {
                'method': method,
                'success': True,
                'performance': metrics,
                'runtime': runtime
            }
            print(f"    ✅ Total: {metrics['total']:.3f}")
            
        except Exception as e:
            result = {
                'method': method,
                'success': False,
                'performance': {'total': 0, 'batch_correction': 0, 'bio_conservation': 0},
                'runtime': 0,
                'error': str(e)
            }
            print(f"    ❌ 失败: {str(e)[:50]}...")
        
        results.append(result)
    
    # 保存结果
    output = {
        'dataset': f"{base_name}_{variant_name}",
        'base_dataset': base_name,
        'variant_type': variant_name,
        'n_cells': adata.n_obs,
        'n_genes': adata.n_vars,
        'features': features.to_dict() if features else None,
        'results': results
    }
    
    result_file = OUTPUT_DIR / f'{base_name}_{variant_name}_results.json'
    with open(result_file, 'w') as f:
        json.dump(output, f, indent=2)
    
    return output


def main():
    print("="*70)
    print("🧬 生成数据集变体并 Benchmark")
    print("="*70)
    
    all_results = []
    
    for dataset_config in BASE_DATASETS:
        base_name = dataset_config['name']
        path = dataset_config['path']
        batch_key = dataset_config['batch_key']
        label_key = dataset_config['label_key']
        
        print(f"\n{'='*70}")
        print(f"处理基础数据集: {base_name}")
        print('='*70)
        
        # 加载数据
        adata = sc.read_h5ad(path, backed='r')
        adata = adata.to_memory() if hasattr(adata, 'to_memory') else adata
        
        # 生成变体 1: 小样本
        print(f"\n生成变体: small (2000 cells)")
        adata_small = create_variant(adata, 'subsample', {'n_obs': 2000})
        result = benchmark_variant(base_name, 'small', adata_small, batch_key, label_key)
        all_results.append(result)
        
        # 生成变体 2: 中等样本
        print(f"\n生成变体: medium (4000 cells)")
        adata_medium = create_variant(adata, 'subsample', {'n_obs': 4000})
        result = benchmark_variant(base_name, 'medium', adata_medium, batch_key, label_key)
        all_results.append(result)
        
        # 生成变体 3: 大样本
        if adata.n_obs > 6000:
            print(f"\n生成变体: large (6000 cells)")
            adata_large = create_variant(adata, 'subsample', {'n_obs': 6000})
            result = benchmark_variant(base_name, 'large', adata_large, batch_key, label_key)
            all_results.append(result)
    
    # 加入数据库
    print(f"\n{'='*70}")
    print("加入经验数据库...")
    print('='*70)
    
    db = ExperienceDB('/home/cxsy2/.openclaw/workspace/projects/scib_agent/variants_experiences.db')
    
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
                notes=f"Variant benchmark - {dataset_name}"
            )
            
            db.add_experience(record)
            total_added += 1
    
    print(f"✅ 成功添加 {total_added} 条经验记录")
    
    print(f"\n{'='*70}")
    print("完成!")
    print(f"输出目录: {OUTPUT_DIR}")
    print(f"总变体数: {len(all_results)}")


if __name__ == '__main__':
    main()
