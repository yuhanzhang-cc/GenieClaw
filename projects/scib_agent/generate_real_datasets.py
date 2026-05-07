#!/usr/bin/env python3
"""
生成真实数据的变体数据集
基于真实多批次数据，系统性地探索不同特征组合
"""

import scanpy as sc
import numpy as np
import pandas as pd
from pathlib import Path
from typing import List, Tuple, Dict
import argparse


def create_batch_subsets(adata: sc.AnnData, base_name: str) -> List[Tuple[sc.AnnData, str, Dict]]:
    """生成不同批次组合的数据集"""
    batches = adata.obs.batch.unique()
    datasets = []
    
    # 单批次
    for b in batches:
        subset = adata[adata.obs.batch == b].copy()
        datasets.append((subset, f"{base_name}_batch{b}", {
            "batches": [b],
            "n_batches": 1,
            "type": "single_batch"
        }))
    
    # 两批次组合
    for i, b1 in enumerate(batches):
        for b2 in batches[i+1:]:
            subset = adata[adata.obs.batch.isin([b1, b2])].copy()
            datasets.append((subset, f"{base_name}_{b1}{b2}", {
                "batches": [b1, b2],
                "n_batches": 2,
                "type": "two_batch"
            }))
    
    # 全批次
    datasets.append((adata.copy(), f"{base_name}_all", {
        "batches": list(batches),
        "n_batches": len(batches),
        "type": "all_batches"
    }))
    
    return datasets


def create_imbalanced_batches(adata: sc.AnnData, base_name: str, 
                               ratios: List[List[float]] = None) -> List[Tuple[sc.AnnData, str, Dict]]:
    """生成不同批次不平衡度的数据集"""
    if ratios is None:
        ratios = [[0.5, 0.3, 0.2], [0.7, 0.2, 0.1], [0.8, 0.15, 0.05]]
    
    batches = adata.obs.batch.unique()
    if len(batches) != 3:
        print(f"Warning: Expected 3 batches, got {len(batches)}")
        return []
    
    datasets = []
    
    for ratio in ratios:
        # 计算每个批次的细胞数
        total_cells = adata.n_obs
        batch_counts = [int(total_cells * r) for r in ratio]
        
        # 调整最后一个批次以确保总数正确
        batch_counts[-1] = total_cells - sum(batch_counts[:-1])
        
        # 从每个批次采样
        cells_to_keep = []
        for batch, count in zip(batches, batch_counts):
            batch_cells = adata.obs[adata.obs.batch == batch].index
            if len(batch_cells) >= count:
                selected = np.random.choice(batch_cells, count, replace=False)
                cells_to_keep.extend(selected)
        
        subset = adata[cells_to_keep].copy()
        imbalance_score = max(ratio) / min(ratio)
        
        datasets.append((subset, f"{base_name}_imbal{imbalance_score:.1f}", {
            "ratios": ratio,
            "imbalance_score": imbalance_score,
            "type": "imbalanced"
        }))
    
    return datasets


def create_celltype_overlap_variants(adata: sc.AnnData, base_name: str,
                                      cell_type_col: str = None,
                                      overlap_ratios: List[float] = None) -> List[Tuple[sc.AnnData, str, Dict]]:
    """生成不同细胞类型重叠度的数据集"""
    if overlap_ratios is None:
        overlap_ratios = [0.3, 0.5, 0.7, 0.9, 1.0]
    
    # 自动检测细胞类型列
    if cell_type_col is None:
        candidates = ['cell_type', 'louvain', 'paul15_clusters', 'leiden', 'cluster']
        for col in candidates:
            if col in adata.obs.columns:
                cell_type_col = col
                break
    
    if cell_type_col is None:
        print(f"Warning: No cell type column found in {list(adata.obs.columns)}")
        return []
    
    datasets = []
    cell_types = adata.obs[cell_type_col].unique()
    
    for ratio in overlap_ratios:
        n_types = max(1, int(len(cell_types) * ratio))
        selected_types = np.random.choice(cell_types, n_types, replace=False)
        
        subset = adata[adata.obs[cell_type_col].isin(selected_types)].copy()
        
        datasets.append((subset, f"{base_name}_overlap{ratio:.1f}", {
            "overlap_ratio": ratio,
            "n_types": n_types,
            "total_types": len(cell_types),
            "type": "celltype_subset"
        }))
    
    return datasets


def generate_all_variants(data_dir: Path = Path("data/scib_benchmark"),
                          output_dir: Path = Path("data/scib_benchmark/variants")):
    """生成所有数据集变体"""
    
    output_dir.mkdir(parents=True, exist_ok=True)
    
    # 加载原始数据
    print("Loading original datasets...")
    
    # paul15
    paul15 = sc.read_h5ad(data_dir / "paul15_with_batch.h5ad")
    print(f"paul15: {paul15.n_obs} cells, {paul15.n_vars} genes")
    
    # pbmc3k
    pbmc3k = sc.read_h5ad(data_dir / "pbmc3k_scib_ready.h5ad")
    print(f"pbmc3k: {pbmc3k.n_obs} cells, {pbmc3k.n_vars} genes")
    
    all_datasets = []
    
    # ===== paul15 变体 =====
    print("\n=== Generating paul15 variants ===")
    
    # 1. 批次子集
    print("  - Batch subsets...")
    paul15_batch = create_batch_subsets(paul15, "paul15")
    all_datasets.extend(paul15_batch)
    
    # 2. 批次不平衡
    print("  - Imbalanced batches...")
    paul15_imbalanced = create_imbalanced_batches(paul15, "paul15")
    all_datasets.extend(paul15_imbalanced)
    
    # 3. 细胞类型重叠
    print("  - Cell type overlap variants...")
    paul15_overlap = create_celltype_overlap_variants(paul15, "paul15", 
                                                       cell_type_col="paul15_clusters")
    all_datasets.extend(paul15_overlap)
    
    # ===== pbmc3k 变体 =====
    print("\n=== Generating pbmc3k variants ===")
    
    # 1. 批次子集
    print("  - Batch subsets...")
    pbmc3k_batch = create_batch_subsets(pbmc3k, "pbmc3k")
    all_datasets.extend(pbmc3k_batch)
    
    # 2. 批次不平衡
    print("  - Imbalanced batches...")
    pbmc3k_imbalanced = create_imbalanced_batches(pbmc3k, "pbmc3k")
    all_datasets.extend(pbmc3k_imbalanced)
    
    # 3. 细胞类型重叠
    print("  - Cell type overlap variants...")
    pbmc3k_overlap = create_celltype_overlap_variants(pbmc3k, "pbmc3k",
                                                       cell_type_col="louvain")
    all_datasets.extend(pbmc3k_overlap)
    
    # 保存所有变体
    print(f"\n=== Saving {len(all_datasets)} variants ===")
    
    manifest = []
    for adata, name, metadata in all_datasets:
        filepath = output_dir / f"{name}.h5ad"
        
        # 添加元数据到 adata
        adata.uns['variant_info'] = metadata
        adata.uns['variant_info']['name'] = name
        adata.uns['variant_info']['n_cells'] = adata.n_obs
        adata.uns['variant_info']['n_genes'] = adata.n_vars
        
        # 保存
        adata.write_h5ad(filepath)
        print(f"  Saved: {name} ({adata.n_obs} cells, {metadata.get('n_batches', 1)} batches)")
        
        # 记录到 manifest
        manifest.append({
            'name': name,
            'filepath': str(filepath),
            'n_cells': adata.n_obs,
            'n_genes': adata.n_vars,
            **metadata
        })
    
    # 保存 manifest
    manifest_df = pd.DataFrame(manifest)
    manifest_path = output_dir / "manifest.csv"
    manifest_df.to_csv(manifest_path, index=False)
    print(f"\nManifest saved to: {manifest_path}")
    
    # 打印统计
    print("\n=== Summary ===")
    print(f"Total variants: {len(all_datasets)}")
    print(f"  paul15: {len([d for d in all_datasets if 'paul15' in d[1]])}")
    print(f"  pbmc3k: {len([d for d in all_datasets if 'pbmc3k' in d[1]])}")
    print(f"\nBy type:")
    print(manifest_df['type'].value_counts())
    
    return manifest_df


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Generate real dataset variants")
    parser.add_argument("--data-dir", type=Path, default=Path("data/scib_benchmark"),
                        help="Directory containing original datasets")
    parser.add_argument("--output-dir", type=Path, default=Path("data/scib_benchmark/variants"),
                        help="Output directory for variants")
    
    args = parser.parse_args()
    
    generate_all_variants(args.data_dir, args.output_dir)
