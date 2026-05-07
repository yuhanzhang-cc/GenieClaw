#!/usr/bin/env python3
"""
将单批次数据随机拆分为两个伪批次
用于测试：当没有真实批次效应时，我们的指标如何表现
"""

import scanpy as sc
import numpy as np
import pandas as pd
from pathlib import Path


def create_pseudo_batches(adata: sc.AnnData, split_ratio: float = 0.5, 
                          seed: int = 42) -> sc.AnnData:
    """
    将单批次数据随机拆分为两个伪批次
    
    Args:
        adata: 单批次数据
        split_ratio: 第一个批次的比例
        seed: 随机种子
    
    Returns:
        带有伪批次标签的数据
    """
    adata = adata.copy()
    n_cells = adata.n_obs
    
    # 随机打乱细胞顺序
    np.random.seed(seed)
    shuffled_indices = np.random.permutation(n_cells)
    
    # 分割点
    split_point = int(n_cells * split_ratio)
    
    # 创建伪批次标签
    batch_labels = np.array(['PseudoBatch1'] * split_point + 
                           ['PseudoBatch2'] * (n_cells - split_point))
    
    # 按照原始顺序分配批次
    batch_labels_original = np.empty(n_cells, dtype=object)
    batch_labels_original[shuffled_indices] = batch_labels
    
    adata.obs['batch'] = batch_labels_original
    adata.obs['batch'] = adata.obs['batch'].astype('category')
    
    return adata


def generate_pseudo_batch_variants(data_dir: Path = Path("data/scib_benchmark/variants"),
                                   output_dir: Path = Path("data/scib_benchmark/variants")):
    """生成伪批次变体"""
    
    # 找到单批次数据集
    single_batch_datasets = [
        "paul15_batchBatch1",
        "paul15_batchBatch2", 
        "paul15_batchBatch3",
        "pbmc3k_batchBatch1",
        "pbmc3k_batchBatch2",
        "pbmc3k_batchBatch3"
    ]
    
    new_variants = []
    
    for dataset_name in single_batch_datasets:
        input_path = data_dir / f"{dataset_name}.h5ad"
        
        if not input_path.exists():
            print(f"⚠️  {dataset_name} not found, skipping")
            continue
        
        print(f"Processing {dataset_name}...")
        
        # 加载数据
        adata = sc.read_h5ad(input_path)
        
        # 创建伪批次变体 (50/50 分割)
        adata_pseudo = create_pseudo_batches(adata, split_ratio=0.5, seed=42)
        
        # 保存
        output_name = f"{dataset_name}_pseudo2batch"
        output_path = output_dir / f"{output_name}.h5ad"
        
        # 添加元数据
        adata_pseudo.uns['variant_info'] = {
            'name': output_name,
            'source': dataset_name,
            'type': 'pseudo_batches',
            'n_batches': 2,
            'split_ratio': 0.5,
            'n_cells': adata_pseudo.n_obs,
            'n_genes': adata_pseudo.n_vars
        }
        
        adata_pseudo.write_h5ad(output_path)
        print(f"  ✓ Created: {output_name} ({adata_pseudo.n_obs} cells)")
        
        new_variants.append({
            'name': output_name,
            'filepath': str(output_path),
            'n_cells': adata_pseudo.n_obs,
            'n_genes': adata_pseudo.n_vars,
            'batches': ['PseudoBatch1', 'PseudoBatch2'],
            'n_batches': 2,
            'type': 'pseudo_batches',
            'source': dataset_name
        })
    
    # 更新 manifest
    manifest_path = output_dir / "manifest.csv"
    if manifest_path.exists():
        manifest = pd.read_csv(manifest_path)
        # 添加新变体
        new_df = pd.DataFrame(new_variants)
        manifest = pd.concat([manifest, new_df], ignore_index=True)
        manifest.to_csv(manifest_path, index=False)
        print(f"\n✓ Updated manifest with {len(new_variants)} new variants")
    
    return new_variants


if __name__ == "__main__":
    import argparse
    
    parser = argparse.ArgumentParser(description="Create pseudo-batch variants")
    parser.add_argument("--data-dir", type=Path, default=Path("data/scib_benchmark/variants"))
    parser.add_argument("--output-dir", type=Path, default=Path("data/scib_benchmark/variants"))
    
    args = parser.parse_args()
    
    variants = generate_pseudo_batch_variants(args.data_dir, args.output_dir)
    
    print(f"\n=== Summary ===")
    print(f"Created {len(variants)} pseudo-batch variants")
    for v in variants:
        print(f"  - {v['name']}: {v['n_cells']} cells, 2 pseudo-batches")
