#!/usr/bin/env python3
"""
Dataset Profiler - 数据集特征提取器
提取多维度数据特征，为 Meta-Learner 提供输入
"""

import numpy as np
import pandas as pd
import scanpy as sc
from typing import Dict, Any, Optional
from dataclasses import dataclass, asdict
import warnings
warnings.filterwarnings('ignore')


@dataclass
class DatasetFeatures:
    """数据集特征向量"""
    # 基础统计
    n_cells: int
    n_genes: int
    n_batches: int
    n_cell_types: int
    
    # 批次分布
    batch_entropy: float  # 批次分布熵
    batch_balance_score: float  # 批次平衡度
    cells_per_batch_mean: float
    cells_per_batch_std: float
    
    # 细胞类型分布
    cell_type_entropy: float  # 细胞类型均匀度
    cell_type_per_batch_mean: float  # 每批次平均细胞类型数
    
    # 批次效应指标
    pcr_batch_r2: float  # PCA 回归批次 R²
    batch_cell_type_overlap: float  # 细胞类型跨批次重叠度
    
    # 数据质量
    sparsity: float  # 零值比例
    mean_counts_per_cell: float
    median_genes_per_cell: float
    
    # 复杂度指标
    feature_complexity: float  # 特征空间复杂度
    
    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)
    
    def to_vector(self) -> np.ndarray:
        """转换为数值向量用于相似度计算"""
        return np.array([
            self.n_cells, self.n_genes, self.n_batches, self.n_cell_types,
            self.batch_entropy, self.batch_balance_score,
            self.cells_per_batch_mean, self.cells_per_batch_std,
            self.cell_type_entropy, self.cell_type_per_batch_mean,
            self.pcr_batch_r2, self.batch_cell_type_overlap,
            self.sparsity, self.mean_counts_per_cell, self.median_genes_per_cell,
            self.feature_complexity
        ])


class DatasetProfiler:
    """数据集特征提取器"""
    
    def __init__(self, adata: sc.AnnData, batch_key: str = 'batch', 
                 label_key: str = 'paul15_clusters'):
        self.adata = adata
        self.batch_key = batch_key
        self.label_key = label_key
        
    def profile(self) -> DatasetFeatures:
        """提取完整特征向量"""
        return DatasetFeatures(
            n_cells=self._get_n_cells(),
            n_genes=self._get_n_genes(),
            n_batches=self._get_n_batches(),
            n_cell_types=self._get_n_cell_types(),
            batch_entropy=self._calc_batch_entropy(),
            batch_balance_score=self._calc_batch_balance(),
            cells_per_batch_mean=self._calc_cells_per_batch_mean(),
            cells_per_batch_std=self._calc_cells_per_batch_std(),
            cell_type_entropy=self._calc_cell_type_entropy(),
            cell_type_per_batch_mean=self._calc_cell_type_per_batch_mean(),
            pcr_batch_r2=self._calc_pcr_batch(),
            batch_cell_type_overlap=self._calc_batch_cell_type_overlap(),
            sparsity=self._calc_sparsity(),
            mean_counts_per_cell=self._calc_mean_counts(),
            median_genes_per_cell=self._calc_median_genes(),
            feature_complexity=self._calc_feature_complexity()
        )
    
    # ========== 基础统计 ==========
    def _get_n_cells(self) -> int:
        return self.adata.n_obs
    
    def _get_n_genes(self) -> int:
        return self.adata.n_vars
    
    def _get_n_batches(self) -> int:
        return self.adata.obs[self.batch_key].nunique()
    
    def _get_n_cell_types(self) -> int:
        return self.adata.obs[self.label_key].nunique()
    
    # ========== 批次分布 ==========
    def _calc_batch_entropy(self) -> float:
        """计算批次分布的熵（越高越不平衡）"""
        batch_counts = self.adata.obs[self.batch_key].value_counts()
        probs = batch_counts / batch_counts.sum()
        entropy = -np.sum(probs * np.log(probs + 1e-10))
        return float(entropy)
    
    def _calc_batch_balance(self) -> float:
        """批次平衡度（1=完全平衡，0=极度不平衡）"""
        batch_counts = self.adata.obs[self.batch_key].value_counts()
        # 使用变异系数的倒数
        cv = batch_counts.std() / (batch_counts.mean() + 1e-10)
        balance = 1 / (1 + cv)
        return float(balance)
    
    def _calc_cells_per_batch_mean(self) -> float:
        batch_counts = self.adata.obs[self.batch_key].value_counts()
        return float(batch_counts.mean())
    
    def _calc_cells_per_batch_std(self) -> float:
        batch_counts = self.adata.obs[self.batch_key].value_counts()
        return float(batch_counts.std())
    
    # ========== 细胞类型分布 ==========
    def _calc_cell_type_entropy(self) -> float:
        """细胞类型分布熵"""
        type_counts = self.adata.obs[self.label_key].value_counts()
        probs = type_counts / type_counts.sum()
        entropy = -np.sum(probs * np.log(probs + 1e-10))
        return float(entropy)
    
    def _calc_cell_type_per_batch_mean(self) -> float:
        """每批次平均细胞类型数"""
        types_per_batch = self.adata.obs.groupby(self.batch_key)[self.label_key].nunique()
        return float(types_per_batch.mean())
    
    # ========== 批次效应指标 ==========
    def _calc_pcr_batch(self) -> float:
        """PCA 回归批次 R²（越高批次效应越强）"""
        try:
            # 简单 PCA
            adata_tmp = self.adata.copy()
            sc.pp.normalize_total(adata_tmp, target_sum=1e4)
            sc.pp.log1p(adata_tmp)
            sc.pp.scale(adata_tmp)
            sc.tl.pca(adata_tmp, n_comps=10)
            
            # 用批次解释 PCA 方差
            from sklearn.linear_model import LinearRegression
            from sklearn.preprocessing import LabelEncoder
            
            X = adata_tmp.obsm['X_pca'][:, :5]  # 前5个PC
            y = LabelEncoder().fit_transform(self.adata.obs[self.batch_key])
            
            model = LinearRegression()
            model.fit(X, y)
            r2 = model.score(X, y)
            return float(max(0, min(1, r2)))  # 限制在0-1
        except:
            return 0.5  # 默认值
    
    def _calc_batch_cell_type_overlap(self) -> float:
        """细胞类型跨批次重叠度（越低批次效应越强）"""
        try:
            batch_types = {}
            for batch in self.adata.obs[self.batch_key].unique():
                mask = self.adata.obs[self.batch_key] == batch
                types = set(self.adata.obs[mask][self.label_key].unique())
                batch_types[batch] = types
            
            # 计算 Jaccard 相似度平均值
            batches = list(batch_types.keys())
            if len(batches) < 2:
                return 1.0
            
            similarities = []
            for i in range(len(batches)):
                for j in range(i+1, len(batches)):
                    set1 = batch_types[batches[i]]
                    set2 = batch_types[batches[j]]
                    intersection = len(set1 & set2)
                    union = len(set1 | set2)
                    jaccard = intersection / union if union > 0 else 0
                    similarities.append(jaccard)
            
            return float(np.mean(similarities))
        except:
            return 0.5
    
    # ========== 数据质量 ==========
    def _calc_sparsity(self) -> float:
        """计算零值比例"""
        if hasattr(self.adata.X, 'toarray'):
            data = self.adata.X.toarray()
        else:
            data = self.adata.X
        sparsity = 1 - np.count_nonzero(data) / data.size
        return float(sparsity)
    
    def _calc_mean_counts(self) -> float:
        """每细胞平均 counts"""
        if hasattr(self.adata.X, 'sum'):
            total_counts = np.array(self.adata.X.sum(axis=1)).flatten()
        else:
            total_counts = self.adata.X.sum(axis=1)
        return float(np.mean(total_counts))
    
    def _calc_median_genes(self) -> float:
        """每细胞中位数基因数"""
        if hasattr(self.adata.X, 'toarray'):
            data = self.adata.X.toarray()
        else:
            data = self.adata.X
        genes_per_cell = np.count_nonzero(data, axis=1)
        return float(np.median(genes_per_cell))
    
    # ========== 复杂度指标 ==========
    def _calc_feature_complexity(self) -> float:
        """特征空间复杂度（PCA 解释方差下降速度）"""
        try:
            adata_tmp = self.adata.copy()
            sc.pp.normalize_total(adata_tmp, target_sum=1e4)
            sc.pp.log1p(adata_tmp)
            sc.pp.scale(adata_tmp)
            sc.tl.pca(adata_tmp, n_comps=50)
            
            # 计算前10个PC解释的方差比例
            explained_var = adata_tmp.uns['pca']['variance_ratio'][:10]
            # 复杂度 = 方差下降速度（越慢越复杂）
            complexity = 1 - explained_var[0] / (explained_var[:5].sum() + 1e-10)
            return float(max(0, min(1, complexity)))
        except:
            return 0.5


def print_features(features: DatasetFeatures):
    """打印特征向量"""
    print("\n" + "="*60)
    print("📊 数据集特征分析")
    print("="*60)
    
    print("\n📈 基础统计:")
    print(f"   细胞数: {features.n_cells:,}")
    print(f"   基因数: {features.n_genes:,}")
    print(f"   批次: {features.n_batches}")
    print(f"   细胞类型: {features.n_cell_types}")
    
    print("\n🔄 批次分布:")
    print(f"   批次熵: {features.batch_entropy:.3f} (高=不平衡)")
    print(f"   批次平衡度: {features.batch_balance_score:.3f} (1=平衡)")
    print(f"   每批次细胞: {features.cells_per_batch_mean:.0f} ± {features.cells_per_batch_std:.0f}")
    
    print("\n🧬 细胞类型:")
    print(f"   类型熵: {features.cell_type_entropy:.3f} (高=均匀)")
    print(f"   每批次类型数: {features.cell_type_per_batch_mean:.1f}")
    
    print("\n⚡ 批次效应:")
    print(f"   PCR R²: {features.pcr_batch_r2:.3f} (高=批次效应强)")
    print(f"   类型重叠: {features.batch_cell_type_overlap:.3f} (高=重叠好)")
    
    print("\n📉 数据质量:")
    print(f"   稀疏度: {features.sparsity:.3f}")
    print(f"   平均 counts: {features.mean_counts_per_cell:.1f}")
    print(f"   中位数基因: {features.median_genes_per_cell:.1f}")
    
    print("\n🧮 复杂度:")
    print(f"   特征复杂度: {features.feature_complexity:.3f}")
    
    print("="*60)


# 测试
if __name__ == "__main__":
    # 加载测试数据
    adata = sc.read_h5ad('/home/cxsy2/.openclaw/workspace/data/scib_benchmark/paul15_with_batch.h5ad')
    
    # 提取特征
    profiler = DatasetProfiler(adata, batch_key='batch', label_key='paul15_clusters')
    features = profiler.profile()
    
    # 打印
    print_features(features)
    
    # 输出向量
    print("\n📐 特征向量:")
    print(features.to_vector())
