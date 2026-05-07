#!/usr/bin/env python3
"""
测试伪批次数据 - 验证指标区分能力
"""

import sys
import scanpy as sc
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

from self_updating_agent import SelfUpdatingAgent


def test_pseudo_batches():
    """在伪批次数据上测试"""
    
    agent = SelfUpdatingAgent(db_path="data/scib_benchmark/pseudo_batch_test.db")
    
    pseudo_datasets = [
        "paul15_batchBatch1_pseudo2batch",
        "paul15_batchBatch2_pseudo2batch", 
        "paul15_batchBatch3_pseudo2batch",
        "pbmc3k_batchBatch1_pseudo2batch",
        "pbmc3k_batchBatch2_pseudo2batch",
        "pbmc3k_batchBatch3_pseudo2batch"
    ]
    
    print("=== 伪批次数据测试 ===\n")
    print("预期：伪批次数据的 '批次校正' 应该接近完美（因为本来就是随机分割的）")
    print("      如果指标有效，No Integration 应该表现很好\n")
    
    results = []
    
    for dataset_name in pseudo_datasets:
        dataset_path = f"data/scib_benchmark/variants/{dataset_name}.h5ad"
        
        print(f"Testing: {dataset_name}")
        
        try:
            adata = sc.read_h5ad(dataset_path)
            
            # 确定标签列
            label_key = None
            for col in ['paul15_clusters', 'louvain', 'cell_type']:
                if col in adata.obs.columns:
                    label_key = col
                    break
            
            # 测试 No Integration
            result = agent.train_on_dataset(
                adata=adata,
                dataset_name=dataset_name,
                batch_key='batch',
                label_key=label_key,
                methods=['No Integration']
            )
            
            # 提取结果
            if result and 'No Integration' in result:
                metrics = result['No Integration']
                total = metrics.get('total', 0)
                batch = metrics.get('batch_correction', 0)
                bio = metrics.get('bio_conservation', 0)
                
                print(f"  No Integration: Total={total:.3f}, Batch={batch:.3f}, Bio={bio:.3f}")
                
                results.append({
                    'dataset': dataset_name,
                    'total': total,
                    'batch': batch,
                    'bio': bio
                })
            else:
                print(f"  ⚠️  No result returned")
                
        except Exception as e:
            print(f"  ✗ Error: {e}")
    
    # 汇总
    print("\n=== 汇总 ===")
    if results:
        import numpy as np
        totals = [r['total'] for r in results]
        batches = [r['batch'] for r in results]
        bios = [r['bio'] for r in results]
        
        print(f"平均 Total Score: {np.mean(totals):.3f} ± {np.std(totals):.3f}")
        print(f"平均 Batch Correction: {np.mean(batches):.3f} ± {np.std(batches):.3f}")
        print(f"平均 Bio Conservation: {np.mean(bios):.3f} ± {np.std(bios):.3f}")
        
        print("\n对比真实两批次数据 (paul15_Batch2Batch3):")
        print("  No Integration: Total=0.626, Batch=0.717, Bio=0.566")
        
        print("\n解读:")
        if np.mean(batches) > 0.6:
            print("  ✓ 伪批次的 Batch Correction 很高（符合预期，随机分割本就没有批次效应）")
        else:
            print("  ⚠️ 伪批次的 Batch Correction 偏低（可能指标有问题）")
    
    return results


if __name__ == "__main__":
    test_pseudo_batches()
