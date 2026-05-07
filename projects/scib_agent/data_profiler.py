#!/usr/bin/env python3
"""
Agent 决策系统 - 数据特征提取模块
自动分析单细胞数据特征，为方法选择提供依据
"""

import numpy as np
import pandas as pd
import scanpy as sc
from typing import Dict, Any, Tuple
import warnings
warnings.filterwarnings('ignore')


class DataProfiler:
    """单细胞数据特征分析器"""
    
    def __init__(self, adata: sc.AnnData):
        self.adata = adata
        self.features = {}
        
    def extract_all_features(self) -> Dict[str, Any]:
        """提取所有数据特征"""
        self.features = {
            'basic_stats': self._extract_basic_stats(),
            'batch_characteristics': self._extract_batch_characteristics(),
            'cell_type_characteristics': self._extract_cell_type_characteristics(),
            'technical_noise': self._estimate_technical_noise(),
            'complexity_metrics': self._compute_complexity_metrics(),
        }
        return self.features
    
    def _extract_basic_stats(self) -> Dict[str, Any]:
        """基础统计特征"""
        n_cells, n_genes = self.adata.shape
        
        # 计算稀疏度
        if hasattr(self.adata.X, 'nnz'):
            sparsity = 1 - (self.adata.X.nnz / (n_cells * n_genes))
        else:
            sparsity = np.mean(self.adata.X == 0)
        
        # 表达量统计
        mean_expression = np.mean(self.adata.X)
        
        return {
            'n_cells': int(n_cells),
            'n_genes': int(n_genes),
            'sparsity': float(sparsity),
            'mean_expression': float(mean_expression),
            'size_category': self._categorize_size(n_cells),
        }
    
    def _categorize_size(self, n_cells: int) -> str:
        """根据细胞数分类数据规模"""
        if n_cells < 1000:
            return 'small'
        elif n_cells < 10000:
            return 'medium'
        elif n_cells < 100000:
            return 'large'
        else:
            return 'huge'
    
    def _extract_batch_characteristics(self) -> Dict[str, Any]:
        """批次特征分析"""
        if 'batch' not in self.adata.obs.columns:
            return {'has_batch': False}
        
        batch_counts = self.adata.obs['batch'].value_counts()
        n_batches = len(batch_counts)
        
        # 批次平衡度 (CV 越小越平衡)
        batch_balance = float(batch_counts.std() / batch_counts.mean())
        
        # 批次大小差异
        min_batch_size = int(batch_counts.min())
        max_batch_size = int(batch_counts.max())
        
        return {
            'has_batch': True,
            'n_batches': int(n_batches),
            'batch_balance': float(batch_balance),
            'batch_balance_category': 'balanced' if batch_balance < 0.3 else 'imbalanced',
            'min_batch_size': min_batch_size,
            'max_batch_size': max_batch_size,
            'batch_size_ratio': float(min_batch_size / max_batch_size),
        }
    
    def _extract_cell_type_characteristics(self) -> Dict[str, Any]:
        """细胞类型特征分析"""
        if 'cell_type' not in self.adata.obs.columns:
            # 尝试使用 louvain 聚类
            if 'louvain' in self.adata.obs.columns:
                self.adata.obs['cell_type'] = self.adata.obs['louvain'].astype(str)
            else:
                return {'has_labels': False}
        
        cell_type_counts = self.adata.obs['cell_type'].value_counts()
        n_cell_types = len(cell_type_counts)
        
        # 细胞类型平衡度
        ct_balance = float(cell_type_counts.std() / cell_type_counts.mean())
        
        # 稀有细胞类型比例 (<5% 的细胞类型)
        rare_threshold = self.adata.n_obs * 0.05
        n_rare_types = int((cell_type_counts < rare_threshold).sum())
        rare_proportion = float(n_rare_types / n_cell_types)
        
        return {
            'has_labels': True,
            'n_cell_types': int(n_cell_types),
            'cell_type_balance': float(ct_balance),
            'n_rare_cell_types': int(n_rare_types),
            'rare_cell_type_proportion': float(rare_proportion),
            'complexity': 'high' if n_cell_types > 10 else 'medium' if n_cell_types > 5 else 'low',
        }
    
    def _estimate_technical_noise(self) -> Dict[str, Any]:
        """估计技术噪声水平"""
        # 使用线粒体基因比例作为噪声指标（如果有）
        if 'percent_mito' in self.adata.obs.columns:
            mito_mean = float(self.adata.obs['percent_mito'].mean())
            mito_std = float(self.adata.obs['percent_mito'].std())
            noise_level = 'high' if mito_mean > 10 else 'medium' if mito_mean > 5 else 'low'
        else:
            # 估计线粒体基因比例
            mito_genes = self.adata.var_names.str.startswith('MT-')
            if mito_genes.sum() > 0:
                mito_expr = np.array(self.adata[:, mito_genes].X.sum(axis=1)).flatten()
                total_expr = np.array(self.adata.X.sum(axis=1)).flatten()
                mito_pct = mito_expr / (total_expr + 1e-10) * 100
                mito_mean = float(np.mean(mito_pct))
                noise_level = 'high' if mito_mean > 10 else 'medium' if mito_mean > 5 else 'low'
            else:
                mito_mean = None
                noise_level = 'unknown'
        
        return {
            'mito_percent_mean': mito_mean,
            'noise_level': noise_level,
        }
    
    def _compute_complexity_metrics(self) -> Dict[str, Any]:
        """计算数据复杂度指标"""
        # 基因表达变异度
        gene_vars = np.var(self.adata.X, axis=0)
        high_var_genes = int(np.sum(gene_vars > np.percentile(gene_vars, 90)))
        
        # 细胞间距离分布（采样计算）
        n_sample = min(500, self.adata.n_obs)
        sample_idx = np.random.choice(self.adata.n_obs, n_sample, replace=False)
        
        # 计算样本间的平均距离
        sample_data = self.adata.X[sample_idx]
        if hasattr(sample_data, 'toarray'):
            sample_data = sample_data.toarray()
        
        # 简化：使用标准差作为复杂度代理
        cell_std_mean = float(np.mean(np.std(sample_data, axis=1)))
        
        return {
            'high_variance_genes': int(high_var_genes),
            'cell_variability': float(cell_std_mean),
            'complexity_score': 'high' if high_var_genes > 100 else 'medium' if high_var_genes > 50 else 'low',
        }
    
    def get_summary_report(self) -> str:
        """生成特征摘要报告"""
        if not self.features:
            self.extract_all_features()
        
        report = []
        report.append("="*60)
        report.append("数据特征分析报告")
        report.append("="*60)
        
        # 基础统计
        basic = self.features['basic_stats']
        report.append(f"\n【基础统计】")
        report.append(f"  细胞数: {basic['n_cells']:,} ({basic['size_category']})")
        report.append(f"  基因数: {basic['n_genes']:,}")
        report.append(f"  稀疏度: {basic['sparsity']:.2%}")
        
        # 批次特征
        batch = self.features['batch_characteristics']
        if batch['has_batch']:
            report.append(f"\n【批次特征】")
            report.append(f"  批次数量: {batch['n_batches']}")
            report.append(f"  批次平衡度: {batch['batch_balance']:.3f} ({batch['batch_balance_category']})")
            report.append(f"  批次大小比: {batch['batch_size_ratio']:.2f}")
        
        # 细胞类型特征
        ct = self.features['cell_type_characteristics']
        if ct['has_labels']:
            report.append(f"\n【细胞类型特征】")
            report.append(f"  细胞类型数: {ct['n_cell_types']}")
            report.append(f"  复杂度: {ct['complexity']}")
            report.append(f"  稀有细胞类型: {ct['n_rare_cell_types']} ({ct['rare_cell_type_proportion']:.1%})")
        
        # 技术噪声
        noise = self.features['technical_noise']
        report.append(f"\n【技术噪声】")
        if noise['mito_percent_mean'] is not None:
            report.append(f"  线粒体基因比例: {noise['mito_percent_mean']:.2f}%")
        report.append(f"  噪声水平: {noise['noise_level']}")
        
        # 复杂度
        comp = self.features['complexity_metrics']
        report.append(f"\n【复杂度指标】")
        report.append(f"  高变异基因数: {comp['high_variance_genes']}")
        report.append(f"  复杂度评分: {comp['complexity_score']}")
        
        report.append("\n" + "="*60)
        
        return "\n".join(report)


# 便捷函数
def profile_data(adata: sc.AnnData) -> Tuple[Dict[str, Any], str]:
    """快速分析数据特征"""
    profiler = DataProfiler(adata)
    features = profiler.extract_all_features()
    report = profiler.get_summary_report()
    return features, report


if __name__ == "__main__":
    # 测试
    import sys
    sys.path.insert(0, '/home/cxsy2/.openclaw/workspace')
    
    adata = sc.read_h5ad('/home/cxsy2/.openclaw/workspace/projects/lung_cancer_analysis/data/raw/pbmc3k_processed_v2.h5ad')
    
    # 添加模拟批次
    np.random.seed(42)
    adata.obs['batch'] = np.random.choice(['Batch1', 'Batch2', 'Batch3'], size=adata.n_obs)
    
    features, report = profile_data(adata)
    print(report)
