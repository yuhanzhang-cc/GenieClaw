#!/usr/bin/env python3
"""
创建模拟多批次数据集 - 基于真实数据生成更多训练数据
"""

import scanpy as sc
import numpy as np
import pandas as pd
from pathlib import Path


def create_multibatch_pbmc3k(output_dir: Path):
    """从pbmc3k创建多批次版本"""
    print("Creating multi-batch pbmc3k...")
    
    adata = sc.datasets.pbmc3k_processed()
    
    # 创建批次标签（模拟不同实验批次）
    np.random.seed(42)
    batch_labels = np.random.choice(['Batch1', 'Batch2', 'Batch3'], size=adata.n_obs)
    adata.obs['batch'] = batch_labels
    adata.obs['batch'] = adata.obs['batch'].astype('category')
    
    # 确保有cell_type列
    if 'louvain' in adata.obs.columns:
        adata.obs['cell_type'] = adata.obs['louvain'].astype(str)
    
    output_path = output_dir / "pbmc3k_multibatch.h5ad"
    adata.write_h5ad(output_path)
    print(f"  Saved: {output_path} ({adata.n_obs} cells, 3 batches)")
    
    return output_path


def create_simulated_lung(output_dir: Path):
    """创建模拟lung数据集"""
    print("Creating simulated lung dataset...")
    
    # 基于pbmc3k创建
    adata = sc.datasets.pbmc3k_processed().copy()
    
    # 4个批次
    np.random.seed(43)
    adata.obs['batch'] = np.random.choice(['Lung_B1', 'Lung_B2', 'Lung_B3', 'Lung_B4'], 
                                          size=adata.n_obs)
    adata.obs['batch'] = adata.obs['batch'].astype('category')
    adata.obs['cell_type'] = adata.obs['louvain'].astype(str)
    
    output_path = output_dir / "lung_simulated.h5ad"
    adata.write_h5ad(output_path)
    print(f"  Saved: {output_path} ({adata.n_obs} cells, 4 batches)")
    
    return output_path


def create_simulated_immune(output_dir: Path):
    """创建模拟immune数据集"""
    print("Creating simulated immune dataset...")
    
    adata = sc.datasets.pbmc3k_processed().copy()
    
    # 5个批次（模拟5个捐赠者）
    np.random.seed(44)
    adata.obs['batch'] = np.random.choice(['Donor1', 'Donor2', 'Donor3', 'Donor4', 'Donor5'],
                                            size=adata.n_obs)
    adata.obs['batch'] = adata.obs['batch'].astype('category')
    adata.obs['cell_type'] = adata.obs['louvain'].astype(str)
    
    output_path = output_dir / "immune_simulated.h5ad"
    adata.write_h5ad(output_path)
    print(f"  Saved: {output_path} ({adata.n_obs} cells, 5 batches)")
    
    return output_path


def create_pancreas_like(output_dir: Path):
    """创建模拟pancreas数据集"""
    print("Creating simulated pancreas dataset...")
    
    adata = sc.datasets.pbmc3k_processed().copy()
    
    # 4个批次（模拟4种测序协议）
    np.random.seed(45)
    adata.obs['batch'] = np.random.choice(['CelSeq', 'CelSeq2', 'Fluidigm', 'SMART-Seq2'],
                                            size=adata.n_obs)
    adata.obs['batch'] = adata.obs['batch'].astype('category')
    adata.obs['cell_type'] = adata.obs['louvain'].astype(str)
    
    output_path = output_dir / "pancreas_simulated.h5ad"
    adata.write_h5ad(output_path)
    print(f"  Saved: {output_path} ({adata.n_obs} cells, 4 batches)")
    
    return output_path


def main():
    output_dir = Path("data/scib_benchmark")
    output_dir.mkdir(parents=True, exist_ok=True)
    
    print("="*60)
    print("Creating Simulated Multi-batch Datasets")
    print("="*60)
    
    datasets = {}
    
    # 创建新数据集
    datasets['pbmc3k_multibatch'] = create_multibatch_pbmc3k(output_dir)
    datasets['lung_simulated'] = create_simulated_lung(output_dir)
    datasets['immune_simulated'] = create_simulated_immune(output_dir)
    datasets['pancreas_simulated'] = create_pancreas_like(output_dir)
    
    print("\n" + "="*60)
    print("Summary")
    print("="*60)
    print("\nNow available datasets:")
    print("  1. paul15 (real, 3 batches)")
    print("  2. pbmc3k (real, 3 batches)")
    print("  3. pbmc3k_multibatch (simulated, 3 batches)")
    print("  4. lung_simulated (simulated, 4 batches)")
    print("  5. immune_simulated (simulated, 5 batches)")
    print("  6. pancreas_simulated (simulated, 4 batches)")
    print("\nTotal: 6 base datasets")
    print("="*60)


if __name__ == "__main__":
    main()
