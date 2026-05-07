#!/usr/bin/env python3
"""
Batch Training Script - 批量训练脚本
用于在多个数据集上训练 Self-Updating Agent
"""

import scanpy as sc
import numpy as np
from pathlib import Path
from typing import List, Dict, Tuple
import argparse
import json
from datetime import datetime

from self_updating_agent import SelfUpdatingAgent, print_agent_status


# 预定义数据集配置
DATASET_CONFIGS = {
    'paul15': {
        'path': 'data/scib_benchmark/paul15_with_batch.h5ad',
        'batch_key': 'batch',
        'label_key': 'paul15_clusters',
        'description': '小鼠骨髓造血数据集，带合成批次效应'
    },
    'pbmc3k': {
        'path': 'projects/lung_cancer_analysis/data/raw/pbmc3k_processed_v2.h5ad',
        'batch_key': None,  # 需要创建模拟批次
        'label_key': 'louvain',
        'description': 'PBMC 3k 数据集'
    },
}


def load_dataset(config: Dict, workspace_root: Path) -> Tuple[sc.AnnData, str, str]:
    """
    加载数据集
    
    Returns:
        (adata, batch_key, label_key)
    """
    path = workspace_root / config['path']
    
    if not path.exists():
        raise FileNotFoundError(f"数据集不存在: {path}")
    
    print(f"  加载数据: {path}")
    adata = sc.read_h5ad(path)
    
    batch_key = config['batch_key']
    label_key = config['label_key']
    
    # 如果没有批次信息，创建模拟批次
    if batch_key is None or batch_key not in adata.obs.columns:
        print(f"  创建模拟批次...")
        np.random.seed(42)
        adata.obs['batch'] = np.random.choice(
            ['Batch1', 'Batch2', 'Batch3'],
            size=adata.n_obs,
            p=[0.4, 0.35, 0.25]
        )
        batch_key = 'batch'
    
    # 如果没有标签，尝试使用聚类
    if label_key not in adata.obs.columns:
        if 'louvain' in adata.obs.columns:
            label_key = 'louvain'
        elif 'leiden' in adata.obs.columns:
            label_key = 'leiden'
        else:
            # 创建简单聚类
            print(f"  运行聚类生成标签...")
            sc.pp.neighbors(adata)
            sc.tl.louvain(adata)
            label_key = 'louvain'
    
    print(f"  数据形状: {adata.shape}")
    print(f"  批次键: {batch_key}, 标签键: {label_key}")
    
    return adata, batch_key, label_key


def run_batch_training(
    datasets: List[str],
    methods: List[str],
    db_path: str,
    workspace_root: Path
) -> Dict:
    """
    运行批量训练
    
    Args:
        datasets: 数据集名称列表
        methods: 方法名称列表
        db_path: 数据库路径
        workspace_root: workspace 根目录
    """
    agent = SelfUpdatingAgent(db_path)
    
    results = {
        'start_time': datetime.now().isoformat(),
        'datasets': [],
        'failures': [],
        'summary': {}
    }
    
    print("\n" + "="*70)
    print("🚀 开始批量训练")
    print(f"{'='*70}")
    print(f"数据库: {db_path}")
    print(f"方法: {', '.join(methods)}")
    print(f"数据集: {', '.join(datasets)}")
    
    # 训练每个数据集
    for dataset_name in datasets:
        print(f"\n{'='*70}")
        print(f"📊 处理数据集: {dataset_name}")
        print(f"{'='*70}")
        
        if dataset_name not in DATASET_CONFIGS:
            print(f"❌ 未知数据集: {dataset_name}")
            results['failures'].append({
                'dataset': dataset_name,
                'error': 'Unknown dataset'
            })
            continue
        
        config = DATASET_CONFIGS[dataset_name]
        print(f"描述: {config['description']}")
        
        try:
            # 加载数据
            adata, batch_key, label_key = load_dataset(config, workspace_root)
            
            # 训练
            summary = agent.train_on_dataset(
                adata,
                dataset_name=dataset_name,
                batch_key=batch_key,
                label_key=label_key,
                methods=methods
            )
            
            results['datasets'].append({
                'name': dataset_name,
                'best_method': summary['best_method'],
                'best_score': summary['best_score'],
                'status': 'success'
            })
            
        except Exception as e:
            print(f"❌ 训练失败: {e}")
            import traceback
            traceback.print_exc()
            results['failures'].append({
                'dataset': dataset_name,
                'error': str(e)
            })
    
    # 打印最终状态
    print("\n" + "="*70)
    print("✅ 批量训练完成")
    print("="*70)
    print_agent_status(agent)
    
    # 生成摘要
    results['end_time'] = datetime.now().isoformat()
    results['summary'] = agent.get_database_stats()
    
    return results


def run_evaluation(
    test_datasets: List[str],
    db_path: str,
    workspace_root: Path
) -> Dict:
    """
    运行推荐系统评估
    """
    agent = SelfUpdatingAgent(db_path)
    
    print("\n" + "="*70)
    print("🎯 评估推荐系统")
    print(f"{'='*70}")
    
    # 准备测试数据集
    test_data = []
    for dataset_name in test_datasets:
        if dataset_name not in DATASET_CONFIGS:
            print(f"⚠️  跳过未知数据集: {dataset_name}")
            continue
        
        config = DATASET_CONFIGS[dataset_name]
        try:
            adata, batch_key, label_key = load_dataset(config, workspace_root)
            test_data.append((adata, dataset_name, batch_key, label_key))
        except Exception as e:
            print(f"❌ 加载失败 {dataset_name}: {e}")
    
    if not test_data:
        print("❌ 没有可用的测试数据集")
        return {}
    
    # 运行评估
    metrics = agent.evaluate_recommendation_accuracy(test_data)
    
    return {
        'top1_accuracy': metrics.top1_accuracy,
        'top3_accuracy': metrics.top3_accuracy,
        'mean_score_error': metrics.mean_score_error,
        'mean_confidence': metrics.mean_confidence,
        'calibration_error': metrics.calibration_error,
        'total_cases': metrics.total_cases
    }


def main():
    parser = argparse.ArgumentParser(description='批量训练 Self-Updating Agent')
    parser.add_argument('--datasets', nargs='+', default=['paul15'],
                       help='要训练的数据集名称')
    parser.add_argument('--methods', nargs='+', 
                       default=['No Integration', 'Harmony'],
                       help='要测试的方法')
    parser.add_argument('--db', default='experiences.db',
                       help='经验数据库路径')
    parser.add_argument('--evaluate', action='store_true',
                       help='训练后评估推荐系统')
    parser.add_argument('--workspace', default='/home/cxsy2/.openclaw/workspace',
                       help='workspace 根目录')
    parser.add_argument('--output', default=None,
                       help='结果输出 JSON 文件路径')
    
    args = parser.parse_args()
    
    workspace_root = Path(args.workspace)
    
    # 运行训练
    results = run_batch_training(
        datasets=args.datasets,
        methods=args.methods,
        db_path=args.db,
        workspace_root=workspace_root
    )
    
    # 评估（如果要求）
    if args.evaluate and results['datasets']:
        eval_results = run_evaluation(
            test_datasets=[d['name'] for d in results['datasets']],
            db_path=args.db,
            workspace_root=workspace_root
        )
        results['evaluation'] = eval_results
    
    # 保存结果
    if args.output:
        with open(args.output, 'w') as f:
            json.dump(results, f, indent=2)
        print(f"\n💾 结果已保存到: {args.output}")
    
    # 打印最终摘要
    print("\n" + "="*70)
    print("📋 最终摘要")
    print("="*70)
    print(f"成功训练: {len(results['datasets'])} 个数据集")
    print(f"失败: {len(results['failures'])} 个")
    
    if results['datasets']:
        print("\n各数据集最佳方法:")
        for ds in results['datasets']:
            print(f"  {ds['name']}: {ds['best_method']} (Score: {ds['best_score']:.3f})")
    
    if 'evaluation' in results:
        eval_res = results['evaluation']
        print(f"\n推荐系统评估:")
        print(f"  Top-1 准确率: {eval_res['top1_accuracy']:.1%}")
        print(f"  Top-3 准确率: {eval_res['top3_accuracy']:.1%}")
    
    print("="*70)


if __name__ == "__main__":
    main()