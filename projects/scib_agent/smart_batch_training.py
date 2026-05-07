#!/usr/bin/env python3
"""
智能批量训练 - 自动处理单/多批次数据，选择合适的方法
"""

import sys
import time
import json
from pathlib import Path
from datetime import datetime
from typing import List, Tuple, Dict
import pandas as pd
import numpy as np
import scanpy as sc

sys.path.insert(0, str(Path(__file__).parent))

from self_updating_agent import SelfUpdatingAgent
from dataset_profiler import DatasetProfiler
from create_pseudo_batches import create_pseudo_batches


class SmartBatchTrainer:
    """
    智能批量训练器
    
    特点：
    1. 自动检测批次数，单批次数据创建伪批次
    2. 根据批次数选择合适的方法
    3. 自动跳过不兼容的方法
    4. 详细的错误处理和日志
    """
    
    def __init__(self, 
                 variants_dir: Path = Path("data/scib_benchmark/variants"),
                 output_db: str = "data/scib_benchmark/smart_training.db",
                 use_pseudo_batches: bool = True):
        self.variants_dir = variants_dir
        self.output_db = output_db
        self.use_pseudo_batches = use_pseudo_batches
        self.agent = SelfUpdatingAgent(db_path=output_db)
        
        # 统计
        self.stats = {
            "total_runs": 0,
            "completed": 0,
            "failed": 0,
            "skipped": 0,
            "pseudo_batch_created": 0
        }
    
    def get_methods_for_dataset(self, adata: sc.AnnData, 
                                requested_methods: List[str]) -> List[str]:
        """
        根据数据集特征选择合适的方法
        
        Returns:
            适合该数据集的方法列表
        """
        if 'batch' not in adata.obs.columns:
            # 没有批次信息，只能运行No Integration
            return ["No Integration"]
        
        n_batches = adata.obs['batch'].nunique()
        
        if n_batches == 1:
            # 单批次数据
            if self.use_pseudo_batches:
                # 创建伪批次后可以运行所有方法
                return requested_methods
            else:
                # 不创建伪批次，只能运行No Integration
                return ["No Integration"]
        
        # 多批次数据，可以运行所有方法
        return requested_methods
    
    def prepare_dataset(self, adata: sc.AnnData, 
                        dataset_name: str) -> Tuple[sc.AnnData, Dict]:
        """
        准备数据集，必要时创建伪批次
        
        Returns:
            (处理后的数据, 元数据)
        """
        metadata = {
            "original_name": dataset_name,
            "pseudo_batch_created": False,
            "n_original_batches": 1
        }
        
        if 'batch' not in adata.obs.columns:
            # 完全没有批次信息，创建伪批次
            if self.use_pseudo_batches:
                adata = create_pseudo_batches(adata, split_ratio=0.5, seed=42)
                metadata["pseudo_batch_created"] = True
                metadata["n_batches_after"] = 2
                self.stats["pseudo_batch_created"] += 1
        
        elif adata.obs['batch'].nunique() == 1:
            # 只有单批次，创建伪批次
            metadata["n_original_batches"] = 1
            
            if self.use_pseudo_batches:
                adata = create_pseudo_batches(adata, split_ratio=0.5, seed=42)
                metadata["pseudo_batch_created"] = True
                metadata["n_batches_after"] = 2
                self.stats["pseudo_batch_created"] += 1
        
        else:
            metadata["n_original_batches"] = adata.obs['batch'].nunique()
        
        return adata, metadata
    
    def run_training(self, 
                     methods: List[str] = None,
                     max_datasets: int = None):
        """
        运行智能批量训练
        
        Args:
            methods: 要测试的方法列表
            max_datasets: 最大处理数据集数（None=全部）
        """
        if methods is None:
            methods = ["No Integration", "Harmony", "scVI"]
        
        # 加载manifest
        manifest_path = self.variants_dir / "manifest.csv"
        if not manifest_path.exists():
            print(f"Error: Manifest not found at {manifest_path}")
            return
        
        manifest = pd.read_csv(manifest_path)
        
        if max_datasets:
            manifest = manifest.head(max_datasets)
        
        total_runs_estimate = 0
        for _, row in manifest.iterrows():
            try:
                adata = sc.read_h5ad(row['filepath'])
                n_batches = adata.obs['batch'].nunique() if 'batch' in adata.obs.columns else 0
                
                if n_batches <= 1 and not self.use_pseudo_batches:
                    total_runs_estimate += 1  # 只有No Integration
                else:
                    total_runs_estimate += len(methods)
            except:
                pass
        
        print(f"Smart Batch Training")
        print(f"=" * 60)
        print(f"Datasets: {len(manifest)}")
        print(f"Methods: {methods}")
        print(f"Use pseudo-batches: {self.use_pseudo_batches}")
        print(f"Estimated runs: {total_runs_estimate}")
        print(f"=" * 60)
        
        start_time = time.time()
        
        for idx, row in manifest.iterrows():
            dataset_name = row['name']
            dataset_path = row['filepath']
            
            print(f"\n[{idx+1}/{len(manifest)}] {dataset_name}")
            print(f"  Type: {row['type']}")
            
            try:
                # 加载数据
                adata = sc.read_h5ad(dataset_path)
                
                # 准备数据（创建伪批次等）
                adata, prep_metadata = self.prepare_dataset(adata, dataset_name)
                
                if prep_metadata.get("pseudo_batch_created"):
                    print(f"  Created pseudo-batches (3 batches)")
                
                # 确定可用方法
                available_methods = self.get_methods_for_dataset(adata, methods)
                
                # 确定批次键和标签键
                batch_key = 'batch'
                label_key = None
                for col in ['cell_type', 'paul15_clusters', 'louvain', 'leiden']:
                    if col in adata.obs.columns:
                        label_key = col
                        break
                
                # 运行每个方法
                for method in methods:
                    self.stats["total_runs"] += 1
                    
                    if method not in available_methods:
                        print(f"  - {method}: SKIPPED (not compatible)")
                        self.stats["skipped"] += 1
                        continue
                    
                    run_start = time.time()
                    
                    try:
                        print(f"  - {method}...", end=" ", flush=True)
                        
                        result = self.agent.train_on_dataset(
                            adata=adata,
                            dataset_name=dataset_name,
                            batch_key=batch_key,
                            label_key=label_key,
                            methods=[method]
                        )
                        
                        run_time = time.time() - run_start
                        self.stats["completed"] += 1
                        
                        # 解析结果
                        if result and isinstance(result, dict):
                            method_results = list(result.values())
                            if method_results and isinstance(method_results[0], dict):
                                metrics = method_results[0]
                                total = metrics.get('total_score', 0)
                                batch = metrics.get('batch_correction', 0)
                                bio = metrics.get('bio_conservation', 0)
                                
                                if total > 0:
                                    print(f"✓ ({run_time:.1f}s) T={total:.3f} B={batch:.3f} Bio={bio:.3f}")
                                else:
                                    print(f"⚠ ({run_time:.1f}s) No valid score")
                            else:
                                print(f"✓ ({run_time:.1f}s) No metrics")
                        else:
                            print(f"✓ ({run_time:.1f}s) Done")
                    
                    except Exception as e:
                        run_time = time.time() - run_start
                        self.stats["failed"] += 1
                        print(f"✗ ({run_time:.1f}s) {str(e)[:40]}")
                
                # 每5个数据集显示进度
                if (idx + 1) % 5 == 0:
                    elapsed = time.time() - start_time
                    progress = (idx + 1) / len(manifest) * 100
                    print(f"\n  >>> Progress: {progress:.1f}% | "
                          f"Elapsed: {elapsed/60:.1f}min | "
                          f"Completed: {self.stats['completed']}, "
                          f"Failed: {self.stats['failed']}")
            
            except Exception as e:
                print(f"  ERROR loading dataset: {e}")
                self.stats["failed"] += 1
        
        # 最终统计
        total_time = time.time() - start_time
        print("\n" + "=" * 60)
        print("Smart Training Complete!")
        print(f"Total runs: {self.stats['total_runs']}")
        print(f"Completed: {self.stats['completed']}")
        print(f"Failed: {self.stats['failed']}")
        print(f"Skipped: {self.stats['skipped']}")
        print(f"Pseudo-batches created: {self.stats['pseudo_batch_created']}")
        print(f"Total time: {total_time/60:.1f} minutes")
        print(f"Database: {self.output_db}")
        print("=" * 60)
        
        # 保存摘要
        summary = {
            "timestamp": datetime.now().isoformat(),
            **self.stats,
            "total_time_minutes": total_time / 60,
            "methods": methods,
            "use_pseudo_batches": self.use_pseudo_batches
        }
        
        summary_path = Path(self.output_db).parent / f"smart_training_summary_{datetime.now():%Y%m%d_%H%M%S}.json"
        with open(summary_path, 'w') as f:
            json.dump(summary, f, indent=2)
        
        print(f"Summary saved to: {summary_path}")


if __name__ == "__main__":
    import argparse
    
    parser = argparse.ArgumentParser(description="Smart batch training")
    parser.add_argument("--variants-dir", type=Path, 
                       default=Path("data/scib_benchmark/variants"))
    parser.add_argument("--methods", nargs="+", 
                       default=["No Integration", "Harmony"])
    parser.add_argument("--output-db", type=str,
                       default="data/scib_benchmark/smart_training.db")
    parser.add_argument("--no-pseudo-batches", action="store_true",
                       help="Don't create pseudo-batches for single-batch data")
    parser.add_argument("--max-datasets", type=int, default=None)
    
    args = parser.parse_args()
    
    trainer = SmartBatchTrainer(
        variants_dir=args.variants_dir,
        output_db=args.output_db,
        use_pseudo_batches=not args.no_pseudo_batches
    )
    
    trainer.run_training(
        methods=args.methods,
        max_datasets=args.max_datasets
    )
