#!/usr/bin/env python3
"""
数据增强模块 - 从现有数据集生成更多训练变体
"""

import numpy as np
import scanpy as sc
import pandas as pd
from pathlib import Path
from typing import List, Tuple, Dict
import anndata


class DataAugmenter:
    """单细胞数据增强器"""
    
    def __init__(self, random_state: int = 42):
        self.random_state = random_state
        np.random.seed(random_state)
    
    def augment_dataset(self, adata: sc.AnnData, 
                        n_variants: int = 5) -> List[Tuple[sc.AnnData, str, Dict]]:
        """
        对单个数据集进行多种增强
        
        Returns:
            List of (adata, name, metadata) tuples
        """
        variants = []
        
        # 1. 细胞子采样
        variants.extend(self._create_subsample_variants(adata, n_variants))
        
        # 2. 基因子采样
        variants.extend(self._create_gene_subset_variants(adata, n_variants))
        
        # 3. 批次重排
        variants.extend(self._create_batch_shuffle_variants(adata, n_variants))
        
        # 4. 噪声注入
        variants.extend(self._create_noise_variants(adata, n_variants))
        
        # 5. 稀疏度变化
        variants.extend(self._create_sparsity_variants(adata, n_variants))
        
        return variants
    
    def _create_subsample_variants(self, adata: sc.AnnData, n: int) -> List[Tuple]:
        """创建细胞子采样变体"""
        variants = []
        ratios = [0.3, 0.5, 0.7, 0.9, 1.0][:n]
        
        for ratio in ratios:
            n_cells = int(adata.n_obs * ratio)
            indices = np.random.choice(adata.n_obs, n_cells, replace=False)
            subset = adata[indices].copy()
            
            name = f"{adata.uns.get('variant_info', {}).get('name', 'data')}_subsample{ratio:.1f}"
            metadata = {
                "type": "subsample",
                "subsample_ratio": ratio,
                "original_n_cells": adata.n_obs
            }
            variants.append((subset, name, metadata))
        
        return variants
    
    def _create_gene_subset_variants(self, adata: sc.AnnData, n: int) -> List[Tuple]:
        """创建基因子集变体"""
        variants = []
        ratios = [0.5, 0.7, 0.9, 1.0][:n]
        
        for ratio in ratios:
            n_genes = int(adata.n_vars * ratio)
            
            # 选择高变基因
            if 'highly_variable' in adata.var.columns:
                hv_genes = adata.var[adata.var['highly_variable']].index
                if len(hv_genes) >= n_genes:
                    selected_genes = np.random.choice(hv_genes, n_genes, replace=False)
                else:
                    selected_genes = np.random.choice(adata.var_names, n_genes, replace=False)
            else:
                selected_genes = np.random.choice(adata.var_names, n_genes, replace=False)
            
            subset = adata[:, selected_genes].copy()
            
            name = f"{adata.uns.get('variant_info', {}).get('name', 'data')}_genes{ratio:.1f}"
            metadata = {
                "type": "gene_subset",
                "gene_ratio": ratio,
                "n_genes": n_genes
            }
            variants.append((subset, name, metadata))
        
        return variants
    
    def _create_batch_shuffle_variants(self, adata: sc.AnnData, n: int) -> List[Tuple]:
        """创建批次重排变体（模拟不同批次结构）"""
        variants = []
        
        if 'batch' not in adata.obs.columns:
            return variants
        
        original_batches = adata.obs['batch'].values
        
        # 随机重排批次标签
        for i in range(min(n, 3)):
            shuffled = adata.copy()
            shuffled.obs['batch'] = np.random.permutation(original_batches)
            
            name = f"{adata.uns.get('variant_info', {}).get('name', 'data')}_shuffle{i+1}"
            metadata = {
                "type": "batch_shuffle",
                "shuffle_id": i+1
            }
            variants.append((shuffled, name, metadata))
        
        return variants
    
    def _create_noise_variants(self, adata: sc.AnnData, n: int) -> List[Tuple]:
        """创建噪声注入变体"""
        variants = []
        noise_levels = [0.01, 0.05, 0.1][:n]
        
        for noise in noise_levels:
            noisy = adata.copy()
            
            # 添加高斯噪声到计数矩阵
            if hasattr(noisy.X, 'toarray'):
                X_dense = noisy.X.toarray()
            else:
                X_dense = noisy.X.copy()
            
            noise_matrix = np.random.normal(0, noise, X_dense.shape)
            X_noisy = np.maximum(X_dense + noise_matrix, 0)  # 保持非负
            
            noisy.X = X_noisy
            
            name = f"{adata.uns.get('variant_info', {}).get('name', 'data')}_noise{noise:.2f}"
            metadata = {
                "type": "noise_injection",
                "noise_level": noise
            }
            variants.append((noisy, name, metadata))
        
        return variants
    
    def _create_sparsity_variants(self, adata: sc.AnnData, n: int) -> List[Tuple]:
        """创建稀疏度变化变体"""
        variants = []
        sparsity_levels = [0.1, 0.3, 0.5][:n]  # 要置零的比例
        
        for sparsity in sparsity_levels:
            sparse = adata.copy()
            
            if hasattr(sparse.X, 'toarray'):
                X_dense = sparse.X.toarray()
            else:
                X_dense = sparse.X.copy()
            
            # 随机置零
            mask = np.random.random(X_dense.shape) > sparsity
            X_sparse = X_dense * mask
            
            sparse.X = X_sparse
            
            name = f"{adata.uns.get('variant_info', {}).get('name', 'data')}_sparse{sparsity:.1f}"
            metadata = {
                "type": "sparsity",
                "sparsity_level": sparsity,
                "zero_ratio": sparsity
            }
            variants.append((sparse, name, metadata))
        
        return variants
    
    def create_pseudo_batches(self, adata: sc.AnnData, 
                             n_batches: int = 3,
                             method: str = "random") -> sc.AnnData:
        """
        为单批次数据创建伪批次
        
        Args:
            adata: 单批次数据
            n_batches: 要创建的批次数
            method: "random", "celltype", "expression"
        """
        data = adata.copy()
        
        if method == "random":
            # 随机分配批次
            batch_labels = np.random.choice([f"Batch{i+1}" for i in range(n_batches)], 
                                           size=data.n_obs)
        
        elif method == "celltype" and 'cell_type' in data.obs.columns:
            # 按细胞类型分层分配批次
            batch_labels = np.zeros(data.n_obs, dtype=object)
            for cell_type in data.obs['cell_type'].unique():
                mask = data.obs['cell_type'] == cell_type
                n_cells = mask.sum()
                type_batches = np.random.choice([f"Batch{i+1}" for i in range(n_batches)],
                                               size=n_cells)
                batch_labels[mask] = type_batches
        
        elif method == "expression":
            # 基于表达谱相似性聚类分配批次
            from sklearn.cluster import KMeans
            
            # 使用PCA降维
            if 'X_pca' not in data.obsm:
                sc.pp.pca(data, n_comps=20)
            
            kmeans = KMeans(n_clusters=n_batches, random_state=self.random_state)
            clusters = kmeans.fit_predict(data.obsm['X_pca'])
            batch_labels = [f"Batch{c+1}" for c in clusters]
        
        else:
            # 默认随机
            batch_labels = np.random.choice([f"Batch{i+1}" for i in range(n_batches)], 
                                           size=data.n_obs)
        
        data.obs['batch'] = batch_labels
        data.obs['batch'] = data.obs['batch'].astype('category')
        
        return data
    
    def generate_cross_dataset_variants(self, 
                                       adata_list: List[sc.AnnData],
                                       merge_strategy: str = "concat") -> sc.AnnData:
        """
        合并多个数据集创建跨数据集变体
        
        Args:
            adata_list: 要合并的数据集列表
            merge_strategy: "concat" 或 "intersect"
        """
        if merge_strategy == "concat":
            # 简单拼接
            merged = sc.concat(adata_list, join='outer', label='dataset',
                              keys=[f"dataset_{i}" for i in range(len(adata_list))])
        
        elif merge_strategy == "intersect":
            # 只保留共同基因
            common_genes = set(adata_list[0].var_names)
            for adata in adata_list[1:]:
                common_genes &= set(adata.var_names)
            
            common_genes = list(common_genes)
            merged_list = [adata[:, common_genes] for adata in adata_list]
            merged = sc.concat(merged_list, join='inner', label='dataset')
        
        return merged


def batch_augment_datasets(input_dir: Path, 
                           output_dir: Path,
                           n_augmentations: int = 3):
    """
    批量增强目录中的所有数据集
    
    Args:
        input_dir: 输入数据集目录
        output_dir: 输出目录
        n_augmentations: 每个数据集生成多少变体
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    
    augmenter = DataAugmenter()
    
    # 找到所有h5ad文件
    h5ad_files = list(input_dir.glob("*.h5ad"))
    
    print(f"Found {len(h5ad_files)} datasets to augment")
    
    all_variants = []
    
    for h5ad_file in h5ad_files:
        print(f"\nProcessing {h5ad_file.name}...")
        
        try:
            adata = sc.read_h5ad(h5ad_file)
            
            # 生成增强变体
            variants = augmenter.augment_dataset(adata, n_variants=n_augmentations)
            
            for variant_adata, name, metadata in variants:
                # 保存变体
                output_path = output_dir / f"{name}.h5ad"
                variant_adata.write_h5ad(output_path)
                
                all_variants.append({
                    'name': name,
                    'filepath': str(output_path),
                    'source': h5ad_file.name,
                    **metadata
                })
                
                print(f"  Created: {name}")
        
        except Exception as e:
            print(f"  Error: {e}")
    
    # 保存manifest
    manifest_df = pd.DataFrame(all_variants)
    manifest_path = output_dir / "augmented_manifest.csv"
    manifest_df.to_csv(manifest_path, index=False)
    
    print(f"\nGenerated {len(all_variants)} augmented variants")
    print(f"Manifest saved to: {manifest_path}")
    
    return manifest_df


if __name__ == "__main__":
    import argparse
    
    parser = argparse.ArgumentParser(description="Data augmentation for sc training")
    parser.add_argument("--input-dir", type=Path, required=True,
                       help="Input directory containing h5ad files")
    parser.add_argument("--output-dir", type=Path, required=True,
                       help="Output directory for augmented datasets")
    parser.add_argument("--n-variants", type=int, default=3,
                       help="Number of variants per dataset")
    
    args = parser.parse_args()
    
    batch_augment_datasets(args.input_dir, args.output_dir, args.n_variants)
