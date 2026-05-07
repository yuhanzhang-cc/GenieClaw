#!/usr/bin/env python3
"""
从所有基础数据集生成变体
"""

import scanpy as sc
from pathlib import Path
from generate_real_datasets import (
    create_batch_subsets, 
    create_imbalanced_batches,
    create_celltype_overlap_variants
)
import pandas as pd


def generate_variants_from_all_datasets():
    """从所有可用数据集生成变体"""
    
    data_dir = Path("data/scib_benchmark")
    output_dir = Path("data/scib_benchmark/all_variants")
    output_dir.mkdir(parents=True, exist_ok=True)
    
    # 基础数据集列表
    base_datasets = {
        "paul15": {
            "path": data_dir / "paul15_with_batch.h5ad",
            "cell_type_col": "paul15_clusters"
        },
        "pbmc3k": {
            "path": data_dir / "pbmc3k_scib_ready.h5ad",
            "cell_type_col": "louvain"
        },
        "pbmc3k_multibatch": {
            "path": data_dir / "pbmc3k_multibatch.h5ad",
            "cell_type_col": "cell_type"
        },
        "lung_simulated": {
            "path": data_dir / "lung_simulated.h5ad",
            "cell_type_col": "cell_type"
        },
        "immune_simulated": {
            "path": data_dir / "immune_simulated.h5ad",
            "cell_type_col": "cell_type"
        },
        "pancreas_simulated": {
            "path": data_dir / "pancreas_simulated.h5ad",
            "cell_type_col": "cell_type"
        }
    }
    
    all_variants = []
    
    for name, info in base_datasets.items():
        if not info["path"].exists():
            print(f"⚠️  {name} not found, skipping")
            continue
        
        print(f"\n{'='*60}")
        print(f"Processing {name}")
        print(f"{'='*60}")
        
        # 加载数据
        adata = sc.read_h5ad(info["path"])
        print(f"Base: {adata.n_obs} cells, {adata.n_vars} genes")
        
        # 1. 批次子集
        print("  - Creating batch subsets...")
        batch_variants = create_batch_subsets(adata, name)
        all_variants.extend(batch_variants)
        print(f"    Created {len(batch_variants)} variants")
        
        # 2. 批次不平衡
        print("  - Creating imbalanced batches...")
        imbalanced_variants = create_imbalanced_batches(adata, name)
        all_variants.extend(imbalanced_variants)
        print(f"    Created {len(imbalanced_variants)} variants")
        
        # 3. 细胞类型重叠
        print("  - Creating cell type overlap variants...")
        overlap_variants = create_celltype_overlap_variants(
            adata, name, cell_type_col=info["cell_type_col"]
        )
        all_variants.extend(overlap_variants)
        print(f"    Created {len(overlap_variants)} variants")
    
    # 保存所有变体
    print(f"\n{'='*60}")
    print(f"Saving {len(all_variants)} variants")
    print(f"{'='*60}")
    
    manifest = []
    for adata, name, metadata in all_variants:
        filepath = output_dir / f"{name}.h5ad"
        
        # 添加元数据
        adata.uns['variant_info'] = metadata
        adata.uns['variant_info']['name'] = name
        adata.uns['variant_info']['n_cells'] = adata.n_obs
        adata.uns['variant_info']['n_genes'] = adata.n_vars
        
        # 保存
        adata.write_h5ad(filepath)
        
        manifest.append({
            'name': name,
            'filepath': str(filepath),
            'n_cells': adata.n_obs,
            'n_genes': adata.n_vars,
            **metadata
        })
    
    # 保存manifest
    manifest_df = pd.DataFrame(manifest)
    manifest_path = output_dir / "manifest.csv"
    manifest_df.to_csv(manifest_path, index=False)
    
    print(f"\nManifest saved: {manifest_path}")
    
    # 统计
    print(f"\n{'='*60}")
    print("Summary")
    print(f"{'='*60}")
    print(f"Total variants: {len(all_variants)}")
    print(f"\nBy base dataset:")
    for name in base_datasets.keys():
        count = len([v for v in all_variants if name in v[1]])
        print(f"  {name}: {count}")
    
    print(f"\nBy type:")
    print(manifest_df['type'].value_counts())
    
    return manifest_df


if __name__ == "__main__":
    generate_variants_from_all_datasets()
