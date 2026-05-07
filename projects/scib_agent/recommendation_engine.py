#!/usr/bin/env python3
"""
Recommendation Engine - 推荐引擎
基于经验数据库和相似度，推荐最佳整合方法
"""

import numpy as np
from typing import List, Dict, Tuple, Optional
from dataclasses import dataclass
from dataset_profiler import DatasetFeatures, DatasetProfiler
from experience_db import ExperienceDB, SimilarityEngine, ExperienceRecord


@dataclass
class MethodRecommendation:
    """方法推荐结果"""
    method: str
    confidence: float  # 置信度 0-1
    expected_score: float  # 预期总分
    supporting_evidence: List[Tuple[str, float]]  # 支持证据 (数据集, 相似度)
    reasoning: str  # 推荐理由


class RecommendationEngine:
    """整合方法推荐引擎"""
    
    METHODS = ['No Integration', 'Harmony', 'scVI', 'Scanorama', 'BBKNN']
    
    def __init__(self, db: ExperienceDB):
        self.db = db
        self.similarity_engine = SimilarityEngine(db)
    
    def recommend(self, features: DatasetFeatures, 
                  min_confidence: float = 0.3) -> List[MethodRecommendation]:
        """
        推荐整合方法
        
        Returns:
            按置信度排序的推荐列表
        """
        # 1. 找到相似的历史案例
        similar_cases = self.similarity_engine.find_similar_datasets(features, top_k=10)
        
        if not similar_cases:
            # 没有历史经验，使用启发式规则
            return self._heuristic_recommendation(features)
        
        # 2. 按方法分组，计算加权平均性能
        method_scores = self._aggregate_by_method(similar_cases)
        
        # 3. 生成推荐
        recommendations = []
        for method, (avg_score, confidence, evidence) in method_scores.items():
            if confidence >= min_confidence:
                rec = MethodRecommendation(
                    method=method,
                    confidence=confidence,
                    expected_score=avg_score,
                    supporting_evidence=evidence,
                    reasoning=self._generate_reasoning(method, evidence, features)
                )
                recommendations.append(rec)
        
        # 4. 按预期分数排序
        recommendations.sort(key=lambda x: x.expected_score, reverse=True)
        
        return recommendations
    
    def _aggregate_by_method(self, similar_cases: List[Tuple[ExperienceRecord, float]]
                            ) -> Dict[str, Tuple[float, float, List[Tuple[str, float]]]]:
        """
        按方法聚合相似案例的性能
        
        Returns:
            {method: (avg_score, confidence, evidence_list)}
        """
        method_data = {}
        
        for record, similarity in similar_cases:
            method = record.method
            score = record.performance.get('total', 0.5)
            
            if method not in method_data:
                method_data[method] = []
            
            method_data[method].append({
                'score': score,
                'similarity': similarity,
                'dataset': record.dataset_name
            })
        
        # 计算加权平均
        results = {}
        for method, cases in method_data.items():
            # 加权平均分数（相似度作为权重）
            total_weight = sum(c['similarity'] for c in cases)
            weighted_score = sum(c['score'] * c['similarity'] for c in cases) / total_weight
            
            # 置信度 = 平均相似度 * log(案例数)
            avg_similarity = np.mean([c['similarity'] for c in cases])
            confidence = avg_similarity * np.log1p(len(cases))
            confidence = min(1.0, confidence)  # 限制在1以内
            
            # 证据列表
            evidence = [(c['dataset'], c['similarity']) for c in cases[:3]]
            
            results[method] = (weighted_score, confidence, evidence)
        
        return results
    
    def _heuristic_recommendation(self, features: DatasetFeatures) -> List[MethodRecommendation]:
        """基于启发式规则的推荐（无历史经验时）"""
        recommendations = []
        
        # 规则1: 批次效应强度
        if features.pcr_batch_r2 > 0.5:
            # 强批次效应，推荐整合
            recommendations.append(MethodRecommendation(
                method='Harmony',
                confidence=0.5,
                expected_score=0.65,
                supporting_evidence=[],
                reasoning=f"PCR R²={features.pcr_batch_r2:.3f} 显示强批次效应，建议整合"
            ))
        elif features.pcr_batch_r2 < 0.3:
            # 弱批次效应，可能不需要整合
            recommendations.append(MethodRecommendation(
                method='No Integration',
                confidence=0.5,
                expected_score=0.60,
                supporting_evidence=[],
                reasoning=f"PCR R²={features.pcr_batch_r2:.3f} 显示弱批次效应，可能不需要整合"
            ))
        
        # 规则2: 批次数量
        if features.n_batches > 5:
            recommendations.append(MethodRecommendation(
                method='scVI',
                confidence=0.4,
                expected_score=0.62,
                supporting_evidence=[],
                reasoning=f"批次数={features.n_batches} 较多，scVI 适合复杂批次"
            ))
        
        # 规则3: 数据规模
        if features.n_cells > 10000:
            recommendations.append(MethodRecommendation(
                method='BBKNN',
                confidence=0.4,
                expected_score=0.60,
                supporting_evidence=[],
                reasoning=f"细胞数={features.n_cells} 较大，BBKNN 速度快"
            ))
        
        # 按预期分数排序
        recommendations.sort(key=lambda x: x.expected_score, reverse=True)
        
        return recommendations if recommendations else [
            MethodRecommendation(
                method='Harmony',
                confidence=0.3,
                expected_score=0.55,
                supporting_evidence=[],
                reasoning="无历史经验，默认推荐 Harmony（平衡性好）"
            )
        ]
    
    def _generate_reasoning(self, method: str, evidence: List[Tuple[str, float]], 
                           features: DatasetFeatures) -> str:
        """生成推荐理由"""
        if not evidence:
            return "基于模型预测"
        
        top_dataset, top_sim = evidence[0]
        
        reasonings = {
            'Harmony': f"与 {top_dataset} 相似度 {top_sim:.2f}，Harmony 在该场景表现良好",
            'scVI': f"与 {top_dataset} 相似度 {top_sim:.2f}，scVI 适合此数据特性",
            'Scanorama': f"与 {top_dataset} 相似度 {top_sim:.2f}，Scanorama 效果稳定",
            'BBKNN': f"与 {top_dataset} 相似度 {top_sim:.2f}，BBKNN 适合大规模数据",
            'No Integration': f"与 {top_dataset} 相似度 {top_sim:.2f}，可能不需要整合"
        }
        
        return reasonings.get(method, f"基于 {len(evidence)} 个相似案例推荐")
    
    def evaluate_recommendation(self, features: DatasetFeatures, 
                               actual_method: str, 
                               actual_score: float) -> Dict[str, any]:
        """
        评估推荐效果，用于反馈学习
        
        Returns:
            评估结果，包括推荐准确率等
        """
        recommendations = self.recommend(features)
        
        if not recommendations:
            return {'success': False, 'reason': '无推荐结果'}
        
        top_rec = recommendations[0]
        
        # 检查推荐是否正确
        is_correct = (top_rec.method == actual_method)
        
        # 检查预期分数是否接近实际
        score_diff = abs(top_rec.expected_score - actual_score)
        
        return {
            'success': True,
            'recommended_method': top_rec.method,
            'actual_method': actual_method,
            'is_correct': is_correct,
            'expected_score': top_rec.expected_score,
            'actual_score': actual_score,
            'score_error': score_diff,
            'confidence': top_rec.confidence,
            'all_recommendations': [(r.method, r.expected_score, r.confidence) 
                                   for r in recommendations]
        }


def print_recommendations(recommendations: List[MethodRecommendation]):
    """打印推荐结果"""
    print("\n" + "="*70)
    print("🎯 整合方法推荐")
    print("="*70)
    
    if not recommendations:
        print("❌ 无推荐结果")
        return
    
    for i, rec in enumerate(recommendations[:3], 1):
        confidence_bar = "█" * int(rec.confidence * 10) + "░" * (10 - int(rec.confidence * 10))
        print(f"\n{i}. {rec.method}")
        print(f"   预期分数: {rec.expected_score:.3f}")
        print(f"   置信度:   [{confidence_bar}] {rec.confidence:.1%}")
        print(f"   理由:     {rec.reasoning}")
        
        if rec.supporting_evidence:
            print(f"   支持证据: {len(rec.supporting_evidence)} 个相似案例")
            for dataset, sim in rec.supporting_evidence[:2]:
                print(f"             - {dataset} (相似度: {sim:.2f})")
    
    print("="*70)


# 测试
if __name__ == "__main__":
    from dataset_profiler import DatasetProfiler
    import scanpy as sc
    from experience_db import ExperienceRecord
    from datetime import datetime
    
    # 创建测试数据库并添加一些经验
    db = ExperienceDB("test_recommend.db")
    
    # 添加 Harmony 经验
    db.add_experience(ExperienceRecord(
        id=None,
        dataset_name="paul15_test",
        features={
            'n_cells': 2730, 'n_genes': 3451, 'n_batches': 3, 'n_cell_types': 19,
            'batch_entropy': 1.098, 'batch_balance_score': 0.99,
            'cells_per_batch_mean': 910, 'cells_per_batch_std': 10,
            'cell_type_entropy': 2.89, 'cell_type_per_batch_mean': 15.3,
            'pcr_batch_r2': 0.45, 'batch_cell_type_overlap': 0.78,
            'sparsity': 0.92, 'mean_counts_per_cell': 2500,
            'median_genes_per_cell': 1200, 'feature_complexity': 0.35
        },
        method="Harmony",
        performance={'batch_correction': 0.903, 'bio_conservation': 0.578, 'total': 0.708},
        runtime_seconds=45.2,
        timestamp=datetime.now().isoformat(),
        notes=""
    ))
    
    # 添加 scVI 经验
    db.add_experience(ExperienceRecord(
        id=None,
        dataset_name="paul15_test",
        features={
            'n_cells': 2730, 'n_genes': 3451, 'n_batches': 3, 'n_cell_types': 19,
            'batch_entropy': 1.098, 'batch_balance_score': 0.99,
            'cells_per_batch_mean': 910, 'cells_per_batch_std': 10,
            'cell_type_entropy': 2.89, 'cell_type_per_batch_mean': 15.3,
            'pcr_batch_r2': 0.45, 'batch_cell_type_overlap': 0.78,
            'sparsity': 0.92, 'mean_counts_per_cell': 2500,
            'median_genes_per_cell': 1200, 'feature_complexity': 0.35
        },
        method="scVI",
        performance={'batch_correction': 0.869, 'bio_conservation': 0.544, 'total': 0.674},
        runtime_seconds=120.5,
        timestamp=datetime.now().isoformat(),
        notes=""
    ))
    
    # 分析新数据
    adata = sc.read_h5ad('/home/cxsy2/.openclaw/workspace/data/scib_benchmark/paul15_with_batch.h5ad')
    profiler = DatasetProfiler(adata, batch_key='batch', label_key='paul15_clusters')
    features = profiler.profile()
    
    # 获取推荐
    engine = RecommendationEngine(db)
    recommendations = engine.recommend(features)
    
    # 打印
    print_recommendations(recommendations)
