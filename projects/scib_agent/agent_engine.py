#!/usr/bin/env python3
"""
Agent 决策系统 - 决策引擎
基于数据特征推荐最优整合方法
"""

from typing import Dict, Any, List, Tuple
import json


class IntegrationMethod:
    """整合方法定义"""
    
    def __init__(self, name: str, description: str, pros: List[str], cons: List[str],
                 best_for: List[str], worst_for: List[str]):
        self.name = name
        self.description = description
        self.pros = pros
        self.cons = cons
        self.best_for = best_for
        self.worst_for = worst_for


class AgentDecisionEngine:
    """Agent 决策引擎"""
    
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
                best_for=['无批次效应', '小规模数据', '快速探索'],
                worst_for=['强批次效应', '大规模多批次']
            ),
            'harmony': IntegrationMethod(
                name='Harmony',
                description='基于软聚类的批次整合方法',
                pros=['速度快', '内存效率高', '保留生物变异', '适用于大规模数据'],
                cons=['对强批次效应效果有限', '可能过度校正'],
                best_for=['中等批次效应', '大规模数据', '需要快速结果'],
                worst_for=['弱批次效应', '细胞类型不平衡']
            ),
            'scanorama': IntegrationMethod(
                name='Scanorama',
                description='基于 MNN 的批次整合方法',
                pros=['校正效果好', '适用于强批次效应', '可解释性强'],
                cons=['计算成本高', '内存需求大', '对细胞类型不平衡敏感'],
                best_for=['强批次效应', '细胞类型平衡', '小规模数据'],
                worst_for=['大规模数据', '细胞类型不平衡', '内存受限']
            ),
            'scvi': IntegrationMethod(
                name='scVI',
                description='基于变分自编码器的深度学习方法',
                pros=['处理复杂批次效应', '不确定性估计', '适用于大规模数据', '可处理多模态'],
                cons=['需要GPU加速', '训练时间长', '超参数调优复杂'],
                best_for=['复杂批次效应', '大规模数据', '有GPU资源', '需要不确定性估计'],
                worst_for=['小规模数据', '无GPU', '需要快速结果']
            ),
            'bbknn': IntegrationMethod(
                name='BBKNN',
                description='基于批次平衡 KNN 的整合方法',
                pros=['速度快', '不改变表达矩阵', '适用于大规模数据'],
                cons=['仅修改邻居图', '对强批次效应效果有限'],
                best_for=['弱到中等批次效应', '大规模数据', '需要保留原始表达'],
                worst_for=['强批次效应', '需要降维可视化']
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
        """为方法打分"""
        score = 0.0
        
        # 基础分
        score += 1.0
        
        # 根据数据规模调整
        basic = features.get('basic_stats', {})
        size = basic.get('size_category', 'medium')
        
        if size == 'huge':
            # 大规模数据偏好 scVI, Harmony, BBKNN
            if method.name in ['scVI', 'Harmony', 'BBKNN']:
                score += 2.0
            elif method.name == 'Scanorama':
                score -= 1.0  # Scanorama 不适合大规模
        elif size == 'small':
            # 小规模数据偏好简单方法
            if method.name in ['No Integration', 'Harmony']:
                score += 1.0
            elif method.name == 'scVI':
                score -= 0.5  # scVI 对小数据可能过拟合
        
        # 根据批次特征调整
        batch = features.get('batch_characteristics', {})
        if batch.get('has_batch', False):
            n_batches = batch.get('n_batches', 1)
            balance = batch.get('batch_balance_category', 'balanced')
            
            if n_batches > 5:
                # 多批次偏好 scVI, Harmony
                if method.name in ['scVI', 'Harmony']:
                    score += 1.5
            
            if balance == 'imbalanced':
                # 批次不平衡时避免 Scanorama
                if method.name == 'Scanorama':
                    score -= 1.5
                # 偏好 scVI
                if method.name == 'scVI':
                    score += 1.0
        else:
            # 无批次时推荐 No Integration
            if method.name == 'No Integration (Baseline)':
                score += 3.0
        
        # 根据细胞类型复杂度调整
        ct = features.get('cell_type_characteristics', {})
        if ct.get('has_labels', False):
            complexity = ct.get('complexity', 'medium')
            rare_prop = ct.get('rare_cell_type_proportion', 0)
            
            if complexity == 'high' or rare_prop > 0.3:
                # 高复杂度或稀有细胞类型多，偏好 scVI
                if method.name == 'scVI':
                    score += 1.0
                # 避免过度校正的方法
                if method.name == 'Harmony':
                    score -= 0.5
        
        # 根据噪声水平调整
        noise = features.get('technical_noise', {})
        noise_level = noise.get('noise_level', 'medium')
        
        if noise_level == 'high':
            # 高噪声时偏好更鲁棒的方法
            if method.name == 'scVI':
                score += 1.0
        
        return score
    
    def _generate_reasoning(self, method_name: str, features: Dict[str, Any]) -> str:
        """生成推荐理由"""
        method = self.methods[method_name]
        
        reasons = []
        reasons.append(f"推荐方法: {method.name}")
        reasons.append(f"\n方法描述: {method.description}")
        
        # 根据特征解释
        basic = features.get('basic_stats', {})
        batch = features.get('batch_characteristics', {})
        
        reasons.append(f"\n推荐理由:")
        
        if not batch.get('has_batch', False):
            reasons.append("- 数据无批次信息，不需要整合")
        else:
            n_batches = batch.get('n_batches', 1)
            reasons.append(f"- 数据包含 {n_batches} 个批次，需要批次整合")
            
            balance = batch.get('batch_balance_category', 'balanced')
            if balance == 'imbalanced':
                reasons.append("- 批次间细胞数不平衡，需要鲁棒的整合方法")
        
        size = basic.get('size_category', 'medium')
        reasons.append(f"- 数据规模为 {size}，适合该方法的计算复杂度")
        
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
        report.append("整合方法对比与推荐")
        report.append("="*60)
        
        report.append(f"\n【推荐方法】{recommendation['method_info'].name}")
        report.append(f"置信度得分: {recommendation['all_scores'][recommendation['recommended']]:.2f}")
        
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
def recommend_integration_method(features: Dict[str, Any]) -> Dict[str, Any]:
    """快速推荐整合方法"""
    engine = AgentDecisionEngine()
    return engine.recommend(features)


def get_recommendation_report(features: Dict[str, Any]) -> str:
    """获取推荐报告"""
    engine = AgentDecisionEngine()
    return engine.get_method_comparison(features)


if __name__ == "__main__":
    # 测试
    import sys
    sys.path.insert(0, '/home/cxsy2/.openclaw/workspace')
    
    from data_profiler import profile_data
    import scanpy as sc
    import numpy as np
    
    adata = sc.read_h5ad('/home/cxsy2/.openclaw/workspace/projects/lung_cancer_analysis/data/raw/pbmc3k_processed_v2.h5ad')
    np.random.seed(42)
    adata.obs['batch'] = np.random.choice(['Batch1', 'Batch2', 'Batch3'], size=adata.n_obs)
    
    features, _ = profile_data(adata)
    
    engine = AgentDecisionEngine()
    print(engine.get_method_comparison(features))
