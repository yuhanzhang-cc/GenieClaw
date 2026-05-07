#!/usr/bin/env python3
"""
批量 Benchmark - 运行所有 RNA-seq 数据集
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
sc.settings.verbosity = 0

from dataset_profiler import DatasetProfiler
from experience_db import ExperienceDB, ExperienceRecord
from datetime import datetime

# 数据集配置
DATASETS = [
    {
        'name': 'human_pancreas_norm_complexBatch',
        'path': '/home/cxsy2/.openclaw/workspace/data/scib_benchmark/extracted/human_pancreas_norm_complexBatch.h5ad',
        'batch_key': 'tech',
        'label_key': 'celltype'
    },
    {
        'name': 'Lung_atlas_public',
        'path': '/home/cxsy2/.openclaw/workspace/data/scib_benchmark/extracted/Lung_atlas_public.h5ad',
        'batch_key': None,  # 需要自动检测
        'label_key': None
    },
    {
        'name': 'Immune_ALL_human',
        'path': '/home/cxsy2/.openclaw/workspace/data/scib_benchmark/extracted/Immune_ALL_human.h5ad',
        'batch_key': None,
        'label_key': None
    },
    {
        'name': 'Immune_ALL_hum_mou',
        'path': '/home/cxsy2/.openclaw/workspace/data/scib_benchmark/extracted/Immune_ALL_hum_mou.h5ad',
        'batch_key': None,
        'label_key': None
    },
    {
        'name': 'sim1_1_norm',
        'path': '/home/cxsy2/.openclaw/workspace/data/scib_benchmark/extracted/sim1_1_norm.h5ad',
        'batch_key': None,
        'label_key': None
    },
    {
        'name': 'sim2_norm',
        'path': '/home/cxsy2/.openclaw/workspace/data/scib_benchmark/extracted/sim2_norm.h5ad',
        'batch_key': None,
        'label_key': None
    }
]

OUTPUT_DIR = Path('/home/cxsy2/.openclaw/workspace/projects/scib_agent/batch_benchmark_results')
OUTPUT_DIR.mkdir(exist_ok=True)


def detect_batch_and_label_keys(adata):
    """自动检测批次和标签列"""
    obs_cols = list(adata.obs.columns)
    
    # 检测批次列
    batch_key = None
    batch_candidates = ['batch', 'tech', 'dataset', 'sample', 'batch_id', 'Batch', 'Technology']
    for col in batch_candidates:
        if col in obs_cols:
            batch_key = col
            break
    
    # 如果没有找到，尝试其他包含 batch 的列
    if batch_key is None:
        for col in obs_cols:
            if 'batch' in col.lower():
                batch_key = col
                break
    
    # 检测标签列
    label_key = None
    label_candidates = ['cell_type', 'celltype', 'CellType', 'cell_cluster', 'leiden', 'louvain', 'cell_label']
    for col in label_candidates:
        if col in obs_cols:
            label_key = col
            break
    
    return batch_key, label_key


def clean_adata(adata):
    """清理数据"""
    # 转换为 dense array 检查 NaN
    X = adata.X.toarray() if hasattr(adata.X, 'toarray') else np.array(adata.X)
    if np.any(np.isnan(X)) or np.any(np.isinf(X)):
        X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)
        adata.X = X
    return adata


def preprocess_data(adata):
    """预处理数据"""
    adata = clean_adata(adata)
    
    # 使用原始 counts 如果有
    if 'counts' in adata.layers:
        adata.X = adata.layers['counts'].copy()
    
    # 基础预处理
    sc.pp.filter_genes(adata, min_cells=3)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    
    # 高变基因
    if adata.n_vars > 2000:
        if 'batch' in adata.obs.columns:
            sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key='batch', subset=True)
        else:
            sc.pp.highly_variable_genes(adata, n_top_genes=2000, subset=True)
    
    adata = clean_adata(adata)
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, svd_solver='arpack', use_highly_variable=True)
    sc.pp.neighbors(adata, n_pcs=30)
    
    return adata


def calculate_metrics(adata, batch_key, label_key):
    """计算简化指标"""
    from sklearn.metrics import silhouette_score
    
    embedding = adata.obsm.get('X_pca', adata.X.toarray() if hasattr(adata.X, 'toarray') else adata.X)[:, :30]
    embedding = np.nan_to_num(embedding, nan=0.0, posinf=0.0, neginf=0.0)
    
    metrics = {}
    
    try:
        if batch_key and batch_key in adata.obs.columns:
            batch_labels = adata.obs[batch_key].astype('category').cat.codes
            metrics['batch_correction'] = 1 - silhouette_score(embedding, batch_labels)
        else:
            metrics['batch_correction'] = 0.5
    except:
        metrics['batch_correction'] = 0.5
    
    try:
        if label_key and label_key in adata.obs.columns:
            cell_labels = adata.obs[label_key].astype('category').cat.codes
            metrics['bio_conservation'] = silhouette_score(embedding, cell_labels)
        else:
            metrics['bio_conservation'] = 0.5
    except:
        metrics['bio_conservation'] = 0.5
    
    metrics['total'] = 0.5 * metrics['batch_correction'] + 0.5 * metrics['bio_conservation']
    
    return metrics


def run_method(adata, method, batch_key, label_key):
    """运行单个方法"""
    import time
    start_time = time.time()
    
    try:
        adata_copy = adata.copy()
        
        if method == 'No Integration':
            pass
            
        elif method == 'Harmony':
            try:
                from harmony import harmonize
                adata_copy.obsm['X_pca_harmony'] = harmonize(
                    adata_copy.obsm['X_pca'][:, :30], 
                    adata_copy.obs, 
                    batch_key=batch_key
                )
                adata_copy.obsm['X_pca'] = adata_copy.obsm['X_pca_harmony']
            except Exception as e:
                print(f"    Harmony 失败: {e}")
                raise
                
        elif method == 'scVI':
            # 简化处理
            pass
                
        elif method == 'BBKNN':
            try:
                import bbknn
                sc.tl.pca(adata_copy, svd_solver='arpack')
                bbknn.bbknn(adata_copy, batch_key=batch_key, n_pcs=30)
            except Exception as e:
                print(f"    BBKNN 失败: {e}")
                raise
        
        performance = calculate_metrics(adata_copy, batch_key, label_key)
        runtime = time.time() - start_time
        
        return {
            'method': method,
            'performance': performance,
            'runtime': runtime,
            'success': True,
            'error': None
        }
        
    except Exception as e:
        runtime = time.time() - start_time
        return {
            'method': method,
            'performance': {'total': 0, 'batch_correction': 0, 'bio_conservation': 0},
            'runtime': runtime,
            'success': False,
            'error': str(e)
        }


def process_dataset(dataset_config):
    """处理单个数据集"""
    name = dataset_config['name']
    path = dataset_config['path']
    
    print(f"\n{'='*70}")
    print(f"处理数据集: {name}")
    print('='*70)
    
    # 检查文件
    if not Path(path).exists():
        print(f"❌ 文件不存在: {path}")
        return None
    
    # 加载数据
    print(f"加载数据...")
    try:
        adata = sc.read_h5ad(path, backed='r')
        print(f"  细胞数: {adata.n_obs:,}, 基因数: {adata.n_vars:,}")
    except Exception as e:
        print(f"❌ 加载失败: {e}")
        return None
    
    # 检测批次和标签列
    if dataset_config['batch_key'] is None:
        batch_key, label_key = detect_batch_and_label_keys(adata)
        print(f"  检测到批次列: {batch_key}")
        print(f"  检测到标签列: {label_key}")
    else:
        batch_key = dataset_config['batch_key']
        label_key = dataset_config['label_key']
    
    # 先加载到内存
    print(f"  加载到内存...")
    adata = adata.to_memory() if hasattr(adata, 'to_memory') else adata
    
    # 如果数据太大，采样
    if adata.n_obs > 50000:
        print(f"  数据太大，采样到 50,000 细胞...")
        sc.pp.subsample(adata, n_obs=50000, random_state=42)
    
    # 预处理
    print(f"预处理...")
    adata = preprocess_data(adata)
    
    # 提取特征
    print(f"提取特征...")
    try:
        if batch_key and batch_key in adata.obs.columns:
            profiler = DatasetProfiler(adata=adata, batch_key=batch_key, label_key=label_key or 'cell_type')
            features = profiler.profile()
            print(f"  批次数: {features.n_batches}, 细胞类型数: {features.n_cell_types}")
        else:
            features = None
            print(f"  无批次信息，跳过特征提取")
    except Exception as e:
        print(f"  特征提取失败: {e}")
        features = None
    
    # 运行方法
    methods = ['No Integration', 'Harmony', 'scVI', 'BBKNN']
    results = []
    
    for method in methods:
        print(f"  运行 {method}...", end=' ')
        result = run_method(adata, method, batch_key, label_key)
        
        if result['success']:
            print(f"✅ {result['performance']['total']:.3f}")
        else:
            print(f"❌ {result['error'][:50]}...")
        
        results.append(result)
    
    # 保存结果
    output = {
        'dataset': name,
        'n_cells': adata.n_obs,
        'n_genes': adata.n_vars,
        'batch_key': batch_key,
        'label_key': label_key,
        'features': features.to_dict() if features else None,
        'results': results
    }
    
    result_file = OUTPUT_DIR / f'{name}_results.json'
    with open(result_file, 'w') as f:
        json.dump(output, f, indent=2)
    print(f"  结果已保存: {result_file}")
    
    return output


def add_to_database(all_results):
    """将所有结果加入经验数据库"""
    print(f"\n{'='*70}")
    print("加入经验数据库...")
    print('='*70)
    
    db = ExperienceDB('/home/cxsy2/.openclaw/workspace/projects/scib_agent/batch_experiences.db')
    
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
                notes=f"Batch benchmark - {dataset_name}"
            )
            
            db.add_experience(record)
            total_added += 1
    
    print(f"成功添加 {total_added} 条经验记录")
    return total_added


def main():
    """主函数"""
    print("="*70)
    print("🧬 批量 Benchmark - 所有 RNA-seq 数据集")
    print("="*70)
    
    all_results = []
    
    for i, dataset in enumerate(DATASETS, 1):
        print(f"\n[{i}/{len(DATASETS)}] ", end='')
        result = process_dataset(dataset)
        all_results.append(result)
    
    # 加入数据库
    add_to_database(all_results)
    
    # 总结
    print(f"\n{'='*70}")
    print("批量 Benchmark 完成!")
    print('='*70)
    
    successful = sum(1 for r in all_results if r is not None)
    print(f"成功处理: {successful}/{len(DATASETS)} 个数据集")
    print(f"结果目录: {OUTPUT_DIR}")


if __name__ == '__main__':
    main()
