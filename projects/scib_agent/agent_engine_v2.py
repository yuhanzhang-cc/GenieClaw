#!/usr/bin/env python3
"""
Agent 决策系统 v2 - 优化版决策引擎
修复过于保守的推荐逻辑
"""

from typing import Dict, Any, List, Tuple
import json


class IntegrationMethod:
    """整合方法定义"""
    
    def __init__(self, name: str, description: str, pros: List[str], cons: List[str],
                 best_for: List[str], worst_for: List[str], complexity: str):
        self.name = name
        self.description = description
        self.pros = pros
        self.cons = cons
        self.best_for = best_for
        self.worst_for = worst_for
        self.complexity = complexity  # 'low', 'medium', 'high'


class AgentDecisionEngineV2:
    """Agent 决策引擎 v2 - 优化版"""
    
    def __init__(self):
        self.methods = self._initialize_methods()
        
    def _initialize_methods(self) -> Dict[str, IntegrationMethod]:
        """初始化整合方法库"""
        return {
            'none': IntegrationMethod(
                name='No Integration (Baseline)',
                description='不进行批次整合，保持原始数据',
                pros=['简单快速', '无信息损失', '适用于无批次效应数据'],
                cons=['无法校正批次效应', '批次间差异大时效果差'],
                best_for=['无批次效应', '快速探索'],
                worst_for=['有批次效应', '多批次数据'],
                complexity='low'
            ),
            'harmony': IntegrationMethod(
                name='Harmony',
                description='基于软聚类的批次整合方法',
                pros=['速度快', '内存效率高', '保留生物变异', '适用于大规模数据'],
                cons=['对强批次效应效果有限', '可能过度校正'],
                best_for=['中等批次效应', '大规模数据', '需要快速结果'],
                worst_for=['弱批次效应', '细胞类型不平衡'],
                complexity='low'
            ),
            'scanorama': IntegrationMethod(
                name='Scanorama',
                description='基于 MNN 的批次整合方法',
                pros=['校正效果好', '适用于强批次效应', '可解释性强'],
                cons=['计算成本高', '内存需求大', '对细胞类型不平衡敏感'],
                best_for=['强批次效应', '细胞类型平衡', '小规模数据'],
                worst_for=['大规模数据', '细胞类型不平衡', '内存受限'],
                complexity='medium'
            ),
            'scvi': IntegrationMethod(
                name='scVI',
                description='基于变分自编码器的深度学习方法',
                pros=['处理复杂批次效应', '不确定性估计', '适用于大规模数据', '可处理多模态'],
                cons=['需要GPU加速', '训练时间长', '超参数调优复杂'],
                best_for=['复杂批次效应', '大规模数据', '有GPU资源', '需要不确定性估计'],
                worst_for=['小规模数据', '无GPU', '需要快速结果'],
                complexity='high'
            ),
            'bbknn': IntegrationMethod(
                name='BBKNN',
                description='基于批次平衡 KNN 的整合方法',
                pros=['速度快', '不改变表达矩阵', '适用于大规模数据'],
                cons=['仅修改邻居图', '对强批次效应效果有限'],
                best_for=['弱到中等批次效应', '大规模数据', '需要保留原始表达'],
                worst_for=['强批次效应', '需要降维可视化'],
                complexity='low'
            ),
        }
    
    def recommend(self, features: Dict[str, Any]) -> Dict[str, Any]:
        """基于数据特征推荐方法"""
        scores = {}
        
        for method_name, method in self.methods.items():
            score = self._score_method(method, features)
            scores[method_name] = score
        
        # 排序并选择最佳方法
        sorted_methods = sorted(scores.items(), key=lambda x: x[1], reverse=True)
        best_method = sorted_methods[0][0]
        
        return {
            'recommended': best_method,
            'method_info': self.methods[best_method],
            'all_scores': dict(sorted_methods),
            'reasoning': self._generate_reasoning(best_method, features),
            'alternatives': [m for m, s in sorted_methods[1:3]]
        }
    
    def _score_method(self, method: IntegrationMethod, features: Dict[str, Any]) -> float:
        """为方法打分 - 优化版逻辑"""
        score = 0.0
        
        # ===== 基础分 =====
        # 不再给 No Integration 默认高分
        score += 0.5
        
        # ===== 批次特征分析 =====
        batch = features.get('batch_characteristics', {})
        
        if not batch.get('has_batch', False):
            # 无批次信息时，No Integration 是合理选择
            if method.name == 'No Integration (Baseline)':
                score += 2.0
            return score
        
        # 有批次信息时，优先考虑整合方法
        n_batches = batch.get('n_batches', 1)
        balance = batch.get('batch_balance_category', 'balanced')
        batch_cv = batch.get('batch_balance', 0)
        
        # 批次数量评分
        if n_batches >= 3:
            # 多批次需要整合
            if method.name == 'No Integration (Baseline)':
                score -= 1.0  # 惩罚不整合
            elif method.name in ['Harmony', 'scVI']:
                score += 1.5  # 奖励适合多批次的方法
            elif method.name == 'Scanorama':
                score += 1.0
        
        # 批次平衡度评分
        if balance == 'imbalanced' or batch_cv > 0.3:
            # 批次不平衡时
            if method.name == 'Scanorama':
                score -= 1.0  # Scanorama 对不平衡敏感
            elif method.name == 'scVI':
                score += 1.5  # scVI 处理不平衡更好
            elif method.name == 'Harmony':
                score += 0.5
        
        # ===== 数据规模分析 =====
        basic = features.get('basic_stats', {})
        size = basic.get('size_category', 'medium')
        n_cells = basic.get('n_cells', 5000)
        
        if size == 'huge' or n_cells > 50000:
            # 大规模数据
            if method.name in ['scVI', 'Harmony', 'BBKNN']:
                score += 1.5
            elif method.name == 'Scanorama':
                score -= 2.0  # Scanorama 不适合大规模
            elif method.name == 'No Integration (Baseline)':
                score -= 0.5
        elif size == 'small' or n_cells < 2000:
            # 小规模数据
            if method.name == 'scVI':
                score -= 1.0  # scVI 可能过拟合
            elif method.name in ['Harmony', 'No Integration (Baseline)']:
                score += 0.5
        
        # ===== 细胞类型复杂度分析 =====
        ct = features.get('cell_type_characteristics', {})
        if ct.get('has_labels', False):
            n_ct = ct.get('n_cell_types', 5)
            complexity = ct.get('complexity', 'medium')
            rare_prop = ct.get('rare_cell_type_proportion', 0)
            
            if complexity == 'high' or n_ct > 15:
                # 高复杂度
                if method.name == 'scVI':
                    score += 1.0
                elif method.name == 'Harmony':
                    score -= 0.5  # 可能过度校正
            
            if rare_prop > 0.2:
                # 稀有细胞类型多
                if method.name == 'scVI':
                    score += 0.5
                elif method.name == 'Scanorama':
                    score -= 0.5
        
        # ===== 技术噪声分析 =====
        noise = features.get('technical_noise', {})
        noise_level = noise.get('noise_level', 'medium')
        
        if noise_level == 'high':
            if method.name == 'scVI':
                score += 1.0
            elif method.name == 'No Integration (Baseline)':
                score -= 0.5
        
        # ===== 综合复杂度评分 =====
        comp = features.get('complexity_metrics', {})
        comp_score = comp.get('complexity_score', 'medium')
        
        if comp_score == 'high':
            if method.complexity == 'high':
                score += 0.5
            elif method.complexity == 'low':
                score -= 0.5
        
        return score
    
    def _generate_reasoning(self, method_name: str, features: Dict[str, Any]) -> str:
        """生成推荐理由 - 优化版"""
        method = self.methods[method_name]
        
        reasons = []
        reasons.append(f"推荐方法: {method.name}")
        reasons.append(f"\n方法描述: {method.description}")
        
        # 根据特征解释
        basic = features.get('basic_stats', {})
        batch = features.get('batch_characteristics', {})
        ct = features.get('cell_type_characteristics', {})
        
        reasons.append(f"\n推荐理由:")
        
        if not batch.get('has_batch', False):
            reasons.append("- 数据无批次信息，不需要整合")
        else:
            n_batches = batch.get('n_batches', 1)
            balance = batch.get('batch_balance_category', 'balanced')
            
            reasons.append(f"- 数据包含 {n_batches} 个批次，{'强烈建议' if n_batches >= 3 else '建议'}进行批次整合")
            
            if balance == 'imbalanced':
                reasons.append("- 批次间细胞数不平衡，需要鲁棒性强的整合方法")
            
            # 根据推荐方法解释
            if method_name == 'harmony':
                reasons.append("- Harmony 适合中等批次效应，速度快且内存效率高")
            elif method_name == 'scvi':
                reasons.append("- scVI 能处理复杂批次效应，适合大规模数据")
            elif method_name == 'scanorama':
                reasons.append("- Scanorama 校正效果好，适合强批次效应")
            elif method_name == 'bbknn':
                reasons.append("- BBKNN 速度快，不改变原始表达矩阵")
            elif method_name == 'none':
                reasons.append("- 当前数据特征表明批次效应较弱，可以先尝试不整合")
        
        # 数据规模
        size = basic.get('size_category', 'medium')
        n_cells = basic.get('n_cells', 5000)
        reasons.append(f"- 数据规模为 {size} ({n_cells:,} 细胞)，{method.name} 适合此规模")
        
        # 细胞类型
        if ct.get('has_labels', False):
            n_ct = ct.get('n_cell_types', 5)
            reasons.append(f"- 包含 {n_ct} 种细胞类型，{method.name} 能较好保留生物信号")
        
        reasons.append(f"\n优势:")
        for pro in method.pros:
            reasons.append(f"  ✓ {pro}")
        
        reasons.append(f"\n注意事项:")
        for con in method.cons:
            reasons.append(f"  ⚠ {con}")
        
        return "\n".join(reasons)
    
    def get_method_comparison(self, features: Dict[str, Any]) -> str:
        """生成方法对比报告"""
        recommendation = self.recommend(features)
        
        report = []
        report.append("="*60)
        report.append("整合方法对比与推荐 (v2)")
        report.append("="*60)
        
        report.append(f"\n【推荐方法】{recommendation['method_info'].name}")
        report.append(f"置信度得分: {recommendation['all_scores'][recommendation['recommended']]:.2f}")
        
        # 显示所有方法得分
        report.append(f"\n【所有方法得分】")
        for method, score in sorted(recommendation['all_scores'].items(), key=lambda x: x[1], reverse=True):
            marker = "⭐" if method == recommendation['recommended'] else "  "
            report.append(f"  {marker} {self.methods[method].name}: {score:.2f}")
        
        report.append(f"\n{recommendation['reasoning']}")
        
        report.append(f"\n【备选方法】")
        for alt in recommendation['alternatives']:
            alt_method = self.methods[alt]
            alt_score = recommendation['all_scores'][alt]
            report.append(f"\n  {alt_method.name} (得分: {alt_score:.2f})")
            report.append(f"    适用场景: {', '.join(alt_method.best_for[:2])}")
        
        report.append("\n" + "="*60)
        
        return "\n".join(report)


# 便捷函数
def recommend_integration_method_v2(features: Dict[str, Any]) -> Dict[str, Any]:
    """快速推荐整合方法 v2"""
    engine = AgentDecisionEngineV2()
    return engine.recommend(features)


def get_recommendation_report_v2(features: Dict[str, Any]) -> str:
    """获取推荐报告 v2"""
    engine = AgentDecisionEngineV2()
    return engine.get_method_comparison(features)


if __name__ == "__main__":
    # 测试
    import sys
    sys.path.insert(0, '/home/cxsy2/.openclaw/workspace')
    
    from data_profiler import profile_data
    import scanpy as sc
    import numpy as np
    
    print("="*60)
    print("Agent Decision Engine v2 测试")
    print("="*60)
    
    # 测试1: 有批次的数据
    print("\n【测试1: 有批次的数据】")
    adata = sc.read_h5ad('/home/cxsy2/.openclaw/workspace/data/scib_benchmark/paul15_with_batch.h5ad')
    features, _ = profile_data(adata)
    
    engine = AgentDecisionEngineV2()
    print(engine.get_method_comparison(features))
    
    # 测试2: 无批次的数据
    print("\n" + "="*60)
    print("【测试2: 无批次的数据】")
    adata2 = sc.read_h5ad('/home/cxsy2/.openclaw/workspace/projects/lung_cancer_analysis/data/raw/pbmc3k_processed_v2.h5ad')
    features2, _ = profile_data(adata2)
    
    print(engine.get_method_comparison(features2))
