#!/usr/bin/env python3
"""
批量训练脚本 - 在真实数据变体上运行整合方法
"""

import sys
import time
import json
from pathlib import Path
from datetime import datetime
import pandas as pd

# 添加项目路径
sys.path.insert(0, str(Path(__file__).parent))

from self_updating_agent import SelfUpdatingAgent
from dataset_profiler import DatasetProfiler


def run_batch_training(variants_dir: Path = Path("data/scib_benchmark/variants"),
                       methods: list = None,
                       output_db: str = "real_data_experiences.db"):
    """
    在数据集变体上批量运行整合方法
    
    Args:
        variants_dir: 数据集变体目录
        methods: 要测试的方法列表
        output_db: 输出数据库路径
    """
    if methods is None:
        methods = ["No Integration", "Harmony", "scVI"]
    
    # 加载 manifest
    manifest_path = variants_dir / "manifest.csv"
    if not manifest_path.exists():
        print(f"Error: Manifest not found at {manifest_path}")
        return
    
    manifest = pd.read_csv(manifest_path)
    print(f"Loaded {len(manifest)} dataset variants from manifest")
    
    # 初始化 Agent
    agent = SelfUpdatingAgent(db_path=output_db)
    
    # 统计
    total_runs = len(manifest) * len(methods)
    completed = 0
    failed = 0
    
    print(f"\nStarting batch training: {len(manifest)} datasets × {len(methods)} methods = {total_runs} runs")
    print(f"Methods: {methods}")
    print(f"Output DB: {output_db}")
    print("-" * 60)
    
    start_time = time.time()
    
    # 遍历每个数据集
    for idx, row in manifest.iterrows():
        dataset_name = row['name']
        dataset_path = row['filepath']
        
        print(f"\n[{idx+1}/{len(manifest)}] Processing: {dataset_name}")
        print(f"  Type: {row['type']}, Batches: {row.get('n_batches', 'N/A')}")
        
        # 遍历每个方法
        for method in methods:
            run_start = time.time()
            
            try:
                print(f"  - Running {method}...", end=" ", flush=True)
                
                # 加载数据
                import scanpy as sc
                adata = sc.read_h5ad(dataset_path)
                
                # 确定批次键和标签键
                batch_key = 'batch'
                label_key = 'cell_type' if 'cell_type' in adata.obs.columns else None
                if label_key is None:
                    # 尝试其他可能的列名
                    for col in ['paul15_clusters', 'louvain', 'leiden', 'cluster']:
                        if col in adata.obs.columns:
                            label_key = col
                            break
                
                # 运行整合并评估
                result = agent.train_on_dataset(
                    adata=adata,
                    dataset_name=dataset_name,
                    batch_key=batch_key,
                    label_key=label_key,
                    methods=[method]
                )
                
                run_time = time.time() - run_start
                completed += 1
                
                # 获取结果
                if result and isinstance(result, dict):
                    # 从结果字典中提取第一个方法的结果
                    method_results = list(result.values())
                    if method_results and isinstance(method_results[0], dict):
                        metrics = method_results[0]
                        total_score = metrics.get('total_score', 0)
                        batch_score = metrics.get('batch_correction', 0)
                        bio_score = metrics.get('bio_conservation', 0)
                        
                        print(f"✓ ({run_time:.1f}s) Total={total_score:.3f}, Batch={batch_score:.3f}, Bio={bio_score:.3f}")
                    else:
                        print(f"✓ ({run_time:.1f}s) No metrics returned")
                else:
                    print(f"✓ ({run_time:.1f}s) No metrics returned")
                
            except Exception as e:
                run_time = time.time() - run_start
                failed += 1
                print(f"✗ ({run_time:.1f}s) Error: {str(e)[:50]}")
        
        # 每5个数据集保存一次进度
        if (idx + 1) % 5 == 0:
            elapsed = time.time() - start_time
            progress = (idx + 1) / len(manifest) * 100
            print(f"\n  Progress: {progress:.1f}% | Elapsed: {elapsed/60:.1f}min | Completed: {completed}, Failed: {failed}")
    
    # 最终统计
    total_time = time.time() - start_time
    print("\n" + "=" * 60)
    print("Batch Training Complete!")
    print(f"Total runs: {total_runs}")
    print(f"Completed: {completed}")
    print(f"Failed: {failed}")
    print(f"Total time: {total_time/60:.1f} minutes")
    print(f"Average time per run: {total_time/total_runs:.1f} seconds")
    print(f"Database: {output_db}")
    print("=" * 60)
    
    # 导出结果摘要
    summary = {
        "timestamp": datetime.now().isoformat(),
        "total_runs": total_runs,
        "completed": completed,
        "failed": failed,
        "total_time_minutes": total_time / 60,
        "methods": methods,
        "datasets": len(manifest)
    }
    
    summary_path = Path(output_db).parent / f"training_summary_{datetime.now():%Y%m%d_%H%M%S}.json"
    with open(summary_path, 'w') as f:
        json.dump(summary, f, indent=2)
    
    print(f"Summary saved to: {summary_path}")


if __name__ == "__main__":
    import argparse
    
    parser = argparse.ArgumentParser(description="Run batch training on dataset variants")
    parser.add_argument("--variants-dir", type=Path, default=Path("data/scib_benchmark/variants"),
                        help="Directory containing dataset variants")
    parser.add_argument("--methods", nargs="+", default=["No Integration", "Harmony", "scVI"],
                        help="Methods to test")
    parser.add_argument("--output-db", type=str, default="data/scib_benchmark/real_data_experiences.db",
                        help="Output database path")
    
    args = parser.parse_args()
    
    run_batch_training(
        variants_dir=args.variants_dir,
        methods=args.methods,
        output_db=args.output_db
    )
