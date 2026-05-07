#!/usr/bin/env python3
"""
Integrability Theory - 可整合性预测理论

核心目标：建立数据特征 → 整合理论上限的映射
不需要实际运行整合方法，就能预测可达到的最佳性能
"""

import numpy as np
import pandas as pd
import scanpy as sc
from typing import List, Dict, Tuple, Optional
from dataclasses import dataclass
from sklearn.ensemble import GradientBoostingRegressor
from sklearn.multioutput import MultiOutputRegressor
import json
from pathlib import Path

from dataset_profiler import DatasetProfiler, DatasetFeatures
from self_updating_agent import IntegrationRunner


@dataclass
class ParetoPoint:
    """Pareto前沿上的一个点"""
    batch_correction: float
    bio_conservation: float
    method: str
    
    def dominates(self, other: 'ParetoPoint') -> bool:
        """判断是否支配另一个点（两个指标都更好或相等，且至少一个更好）"""
        return (self.batch_correction >= other.batch_correction and 
                self.bio_conservation >= other.bio_conservation and
                (self.batch_correction > other.batch_correction or 
                 self.bio_conservation > other.bio_conservation))


@dataclass
class IntegrabilityLimit:
    """可整合性极限预测"""
    max_batch_correction: float  # 可达到的最佳批次校正
    max_bio_conservation: float  # 可达到的最佳生物学保留
    optimal_tradeoff_curve: List[ParetoPoint]  # Pareto前沿
    theoretical_limit_reason: str  # 为什么是这个极限
    confidence: float  # 预测置信度


class DataGenerator:
    """生成多样化的合成数据集，覆盖不同特征空间"""
    
    @staticmethod
    def generate_dataset_variations(base_adata: sc.AnnData, 
                                    n_variations: int = 20) -> List[Tuple[sc.AnnData, str, Dict]]:
        """
        基于基础数据集生成变体，系统性地探索特征空间
        
        变体维度：
        1. 批次效应强度（通过添加不同强度的批次噪音）
        2. 批次不平衡度（改变批次间的细胞数比例）
        3. 细胞类型重叠度（改变批次间细胞类型的分布）
        4. 数据稀疏度（模拟不同测序深度）
        """
        datasets = []
        
        # 保存原始数据作为 baseline
        datasets.append((base_adata.copy(), "original", {"type": "baseline"}))
        
        # 1. 不同批次效应强度
        for i, strength in enumerate(np.linspace(0, 0.5, 5)):
            adata_var = DataGenerator._add_batch_effect(base_adata, strength)
            datasets.append((adata_var, f"batch_effect_{strength:.2f}", 
                           {"type": "batch_effect", "strength": strength}))
        
        # 2. 不同批次不平衡度
        for i, imbalance in enumerate([0.5, 0.7, 0.9]):
            adata_var = DataGenerator._create_imbalanced_batches(base_adata, imbalance)
            datasets.append((adata_var, f"imbalanced_{imbalance}",
                           {"type": "imbalance", "balance_score": imbalance}))
        
        # 3. 不同细胞类型重叠度
        for i, overlap in enumerate([0.3, 0.6, 1.0]):
            adata_var = DataGenerator._vary_celltype_overlap(base_adata, overlap)
            datasets.append((adata_var, f"overlap_{overlap}",
                           {"type": "overlap", "overlap_score": overlap}))
        
        # 4. 不同稀疏度（模拟测序深度）
        for i, sparsity in enumerate([0.5, 0.7, 0.9]):
            adata_var = DataGenerator._vary_sparsity(base_adata, sparsity)
            datasets.append((adata_var, f"sparse_{sparsity}",
                           {"type": "sparsity", "target_sparsity": sparsity}))
        
        return datasets
    
    @staticmethod
    def _add_batch_effect(adata: sc.AnnData, strength: float) -> sc.AnnData:
        """添加可控强度的批次效应"""
        adata = adata.copy()
        batch_labels = adata.obs['batch'].values
        
        # 为每个批次添加不同的系统偏移
        for batch in np.unique(batch_labels):
            mask = batch_labels == batch
            # 添加批次特异的基因表达偏移
            n_genes = min(100, adata.n_vars)
            gene_indices = np.random.choice(adata.n_vars, n_genes, replace=False)
            
            # 偏移强度与 strength 成正比
            offset = np.random.randn(n_genes) * strength * 2
            # Handle both sparse and dense matrices
            subset = adata.X[mask][:, gene_indices]
            if hasattr(subset, 'toarray'):
                subset = subset.toarray()
            adata.X[mask][:, gene_indices] = subset + offset
        
        return adata
    
    @staticmethod
    def _create_imbalanced_batches(adata: sc.AnnData, balance_score: float) -> sc.AnnData:
        """创建不同平衡度的批次"""
        adata = adata.copy()
        
        # balance_score 接近 1 = 平衡，接近 0 = 极度不平衡
        n_cells = adata.n_obs
        
        if balance_score > 0.8:
            # 相对平衡
            split = int(n_cells * 0.5)
        elif balance_score > 0.6:
            split = int(n_cells * 0.7)
        else:
            split = int(n_cells * 0.9)
        
        batch_labels = np.array(['batch1'] * split + ['batch2'] * (n_cells - split))
        np.random.shuffle(batch_labels)
        adata.obs['batch'] = batch_labels
        
        return adata
    
    @staticmethod
    def _vary_celltype_overlap(adata: sc.AnnData, overlap: float) -> sc.AnnData:
        """改变细胞类型在批次间的重叠度"""
        adata = adata.copy()
        
        if overlap >= 1.0:
            # 完全重叠 - 每个批次有所有细胞类型
            return adata
        
        # 部分重叠 - 某些细胞类型只出现在特定批次
        cell_types = adata.obs['cell_type'].unique()
        n_types = len(cell_types)
        
        # 决定哪些类型是批次特有的
        n_batch_specific = int(n_types * (1 - overlap))
        
        for i in range(n_batch_specific):
            ct = cell_types[i]
            mask = adata.obs['cell_type'] == ct
            # 让这些细胞只出现在 batch1
            adata.obs.loc[mask, 'batch'] = 'batch1'
        
        return adata
    
    @staticmethod
    def _vary_sparsity(adata: sc.AnnData, target_sparsity: float) -> sc.AnnData:
        """改变数据稀疏度（模拟不同测序深度）"""
        adata = adata.copy()
        
        current_sparsity = 1 - (adata.X > 0).sum() / (adata.n_obs * adata.n_vars)
        
        # 随机置零一些表达值来增加稀疏度
        if target_sparsity > current_sparsity:
            n_to_zero = int((target_sparsity - current_sparsity) * adata.n_obs * adata.n_vars)
            
            # 找到非零元素的位置
            X_array = adata.X.toarray() if hasattr(adata.X, 'toarray') else adata.X
            nonzero_mask = X_array > 0
            nonzero_indices = np.argwhere(nonzero_mask)
            
            if len(nonzero_indices) > n_to_zero:
                to_zero = np.random.choice(len(nonzero_indices), n_to_zero, replace=False)
                for idx in to_zero:
                    i, j = nonzero_indices[idx]
                    adata.X[i, j] = 0
        
        return adata


class ParetoAnalyzer:
    """分析多方法结果的 Pareto 前沿"""
    
    @staticmethod
    def compute_pareto_frontier(results: List[Dict]) -> List[ParetoPoint]:
        """
        从多个方法的结果中计算 Pareto 前沿
        
        Args:
            results: [{method, batch_correction, bio_conservation}, ...]
        
        Returns:
            Pareto前沿上的点列表
        """
        # 转换为 ParetoPoint
        points = []
        for r in results:
            if 'batch_correction' in r and 'bio_conservation' in r:
                points.append(ParetoPoint(
                    batch_correction=r['batch_correction'],
                    bio_conservation=r['bio_conservation'],
                    method=r['method']
                ))
        
        # 找出非支配点
        pareto_front = []
        for p in points:
            is_dominated = False
            for q in points:
                if q.dominates(p) and q != p:
                    is_dominated = True
                    break
            if not is_dominated:
                pareto_front.append(p)
        
        # 按 batch_correction 排序
        pareto_front.sort(key=lambda x: x.batch_correction)
        
        return pareto_front
    
    @staticmethod
    def compute_integrability_metrics(pareto_front: List[ParetoPoint]) -> Dict:
        """
        从 Pareto 前沿计算可整合性指标
        """
        if not pareto_front:
            return {
                'max_batch': 0,
                'max_bio': 0,
                'pareto_area': 0,
                'tradeoff_steepness': 0
            }
        
        max_batch = max(p.batch_correction for p in pareto_front)
        max_bio = max(p.bio_conservation for p in pareto_front)
        
        # Pareto 前沿下的面积（越大表示整体性能越好）
        pareto_area = 0
        for i in range(len(pareto_front) - 1):
            dx = pareto_front[i+1].batch_correction - pareto_front[i].batch_correction
            avg_y = (pareto_front[i+1].bio_conservation + pareto_front[i].bio_conservation) / 2
            pareto_area += dx * avg_y
        
        # 权衡陡峭度（越大表示 Batch 和 Bio 的权衡越严重）
        if len(pareto_front) >= 2:
            tradeoff_steepness = abs(
                (pareto_front[-1].bio_conservation - pareto_front[0].bio_conservation) /
                (pareto_front[-1].batch_correction - pareto_front[0].batch_correction + 1e-6)
            )
        else:
            tradeoff_steepness = 0
        
        return {
            'max_batch': max_batch,
            'max_bio': max_bio,
            'pareto_area': pareto_area,
            'tradeoff_steepness': tradeoff_steepness
        }


class IntegrabilityPredictor:
    """
    可整合性预测器
    
    学习数据特征 → 可达到的整合极限的映射
    """
    
    def __init__(self):
        self.model = None
        self.training_data = []
        self.is_trained = False
    
    def collect_training_data(self, datasets: List[Tuple[sc.AnnData, str, str]], 
                             methods: List[str] = None) -> pd.DataFrame:
        """
        收集训练数据：在多个数据集上运行所有方法，记录特征和最佳性能
        """
        if methods is None:
            methods = ['No Integration', 'Harmony', 'scVI']
        
        runner = IntegrationRunner()
        records = []
        
        print(f"\n{'='*70}")
        print("📊 收集训练数据")
        print(f"{'='*70}")
        
        for adata, name, batch_key in datasets:
            print(f"\n处理数据集: {name}")
            
            # 提取特征
            try:
                profiler = DatasetProfiler(adata, batch_key=batch_key, 
                                          label_key='cell_type')
                features = profiler.profile()
            except Exception as e:
                print(f"  特征提取失败: {e}")
                continue
            
            # 运行所有方法
            method_results = []
            for method in methods:
                try:
                    perf, runtime = runner.run_method(adata, method, batch_key, 'cell_type')
                    if not perf.get('failed') and not perf.get('skipped'):
                        method_results.append({
                            'method': method,
                            'batch_correction': perf.get('batch_correction', 0),
                            'bio_conservation': perf.get('bio_conservation', 0),
                            'total': perf.get('total', 0)
                        })
                        print(f"  {method}: Batch={perf.get('batch_correction', 0):.3f}, "
                              f"Bio={perf.get('bio_conservation', 0):.3f}")
                except Exception as e:
                    print(f"  {method} 失败: {e}")
            
            # 计算 Pareto 前沿
            pareto = ParetoAnalyzer.compute_pareto_frontier(method_results)
            metrics = ParetoAnalyzer.compute_integrability_metrics(pareto)
            
            # 记录
            record = {
                'dataset_name': name,
                'n_cells': features.n_cells,
                'n_batches': features.n_batches,
                'batch_balance_score': features.batch_balance_score,
                'pcr_batch_r2': features.pcr_batch_r2,
                'batch_cell_type_overlap': features.batch_cell_type_overlap,
                'sparsity': features.sparsity,
                'max_batch_correction': metrics['max_batch'],
                'max_bio_conservation': metrics['max_bio'],
                'pareto_area': metrics['pareto_area'],
                'tradeoff_steepness': metrics['tradeoff_steepness'],
                'pareto_frontier': [(p.batch_correction, p.bio_conservation, p.method) for p in pareto]
            }
            records.append(record)
        
        df = pd.DataFrame(records)
        self.training_data = df
        return df
    
    def train(self, df: pd.DataFrame = None):
        """
        训练预测模型
        """
        if df is None:
            df = self.training_data
        
        if len(df) < 5:
            print("⚠️  训练数据不足（<5个数据集），预测可能不准确")
        
        print(f"\n{'='*70}")
        print("🎯 训练可整合性预测模型")
        print(f"{'='*70}")
        
        # 特征列
        feature_cols = ['n_cells', 'n_batches', 'batch_balance_score', 
                       'pcr_batch_r2', 'batch_cell_type_overlap', 'sparsity']
        
        # 目标列
        target_cols = ['max_batch_correction', 'max_bio_conservation', 
                      'pareto_area', 'tradeoff_steepness']
        
        X = df[feature_cols].values
        y = df[target_cols].values
        
        # 训练多输出回归模型
        self.model = MultiOutputRegressor(
            GradientBoostingRegressor(n_estimators=100, max_depth=4, random_state=42)
        )
        self.model.fit(X, y)
        
        self.is_trained = True
        
        # 计算训练集上的性能
        y_pred = self.model.predict(X)
        mse = np.mean((y - y_pred) ** 2, axis=0)
        
        print(f"\n训练完成！")
        print(f"训练样本数: {len(df)}")
        print(f"特征重要性:")
        for i, col in enumerate(feature_cols):
            importance = np.mean([
                est.feature_importances_[i] 
                for est in self.model.estimators_
            ])
            print(f"  {col}: {importance:.3f}")
        
        print(f"\n训练集 MSE:")
        for i, col in enumerate(target_cols):
            print(f"  {col}: {mse[i]:.4f}")
    
    def predict(self, features: DatasetFeatures) -> IntegrabilityLimit:
        """
        预测新数据的可整合性极限
        """
        if not self.is_trained:
            raise ValueError("模型尚未训练，请先调用 train()")
        
        # 准备特征向量
        X = np.array([[
            features.n_cells,
            features.n_batches,
            features.batch_balance_score,
            features.pcr_batch_r2,
            features.batch_cell_type_overlap,
            features.sparsity
        ]])
        
        # 预测
        pred = self.model.predict(X)[0]
        
        max_batch, max_bio, pareto_area, steepness = pred
        
        # 生成理由
        reasons = []
        if features.pcr_batch_r2 > 0.3:
            reasons.append(f"强批次效应 (R²={features.pcr_batch_r2:.3f}) 限制了可达到的 Bio Conservation")
        if features.batch_cell_type_overlap < 0.5:
            reasons.append(f"低细胞类型重叠 ({features.batch_cell_type_overlap:.2f}) 使得整合困难")
        if features.batch_balance_score < 0.5:
            reasons.append(f"批次不平衡 (平衡度={features.batch_balance_score:.2f}) 影响校正效果")
        
        reason = "; ".join(reasons) if reasons else "数据特征支持较好的整合效果"
        
        # 构建 Pareto 前沿预测（简化版本）
        # 假设前沿是一条从 (0, max_bio) 到 (max_batch, 0) 的曲线
        optimal_curve = [
            ParetoPoint(batch_correction=0, bio_conservation=max_bio, method="theoretical_max_bio"),
            ParetoPoint(batch_correction=max_batch*0.5, bio_conservation=max_bio*0.7, method="balanced"),
            ParetoPoint(batch_correction=max_batch, bio_conservation=0, method="theoretical_max_batch")
        ]
        
        return IntegrabilityLimit(
            max_batch_correction=max(0, min(1, max_batch)),
            max_bio_conservation=max(0, min(1, max_bio)),
            optimal_tradeoff_curve=optimal_curve,
            theoretical_limit_reason=reason,
            confidence=0.7  # 可以基于训练数据分布计算更精确的置信度
        )
    
    def save(self, filepath: str):
        """保存模型"""
        import joblib
        joblib.dump({
            'model': self.model,
            'training_data': self.training_data,
            'is_trained': self.is_trained
        }, filepath)
        print(f"模型已保存到: {filepath}")
    
    def load(self, filepath: str):
        """加载模型"""
        import joblib
        data = joblib.load(filepath)
        self.model = data['model']
        self.training_data = data['training_data']
        self.is_trained = data['is_trained']
        print(f"模型已从 {filepath} 加载")


def demonstrate_theory():
    """
    演示可整合性预测理论
    """
    print("🚀 可整合性预测理论演示")
    print("="*70)
    
    # 1. 加载基础数据
    print("\n📦 加载基础数据集 (paul15)...")
    adata = sc.datasets.paul15()
    adata.obs['batch'] = np.random.choice(['batch1', 'batch2'], size=adata.n_obs)
    adata.obs['cell_type'] = adata.obs['paul15_clusters'].astype(str)
    
    # 2. 生成多样化数据集
    print("\n🎲 生成多样化数据集变体...")
    generator = DataGenerator()
    variations = generator.generate_dataset_variations(adata, n_variations=15)
    
    datasets = [(v[0], v[1], 'batch') for v in variations]
    
    # 3. 收集训练数据
    predictor = IntegrabilityPredictor()
    training_df = predictor.collect_training_data(datasets)
    
    print(f"\n📊 训练数据摘要:")
    print(training_df[['dataset_name', 'max_batch_correction', 'max_bio_conservation']].to_string())
    
    # 4. 训练模型
    predictor.train(training_df)
    
    # 5. 预测新数据的可整合性
    print(f"\n{'='*70}")
    print("🔮 预测可整合性极限")
    print(f"{'='*70}")
    
    # 创建几个测试数据
    test_configs = [
        ("低批次效应", lambda a: DataGenerator._add_batch_effect(a, 0.05)),
        ("中等批次效应", lambda a: DataGenerator._add_batch_effect(a, 0.25)),
        ("高批次效应", lambda a: DataGenerator._add_batch_effect(a, 0.45)),
    ]
    
    for name, modifier in test_configs:
        test_adata = modifier(adata.copy())
        profiler = DatasetProfiler(test_adata, batch_key='batch', label_key='cell_type')
        features = profiler.profile()
        
        prediction = predictor.predict(features)
        
        print(f"\n{name}:")
        print(f"  批次效应 R²: {features.pcr_batch_r2:.3f}")
        print(f"  预测可达到:")
        print(f"    - 最佳 Batch Correction: {prediction.max_batch_correction:.3f}")
        print(f"    - 最佳 Bio Conservation: {prediction.max_bio_conservation:.3f}")
        print(f"  限制因素: {prediction.theoretical_limit_reason}")
    
    # 6. 保存模型
    predictor.save("integrability_model.pkl")
    
    print(f"\n{'='*70}")
    print("✅ 演示完成！")
    print(f"{'='*70}")
    
    return predictor, training_df


if __name__ == "__main__":
    demonstrate_theory()
