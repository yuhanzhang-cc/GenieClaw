#!/usr/bin/env python3
"""
Learnable Agent - 可学习的批次整合 Agent

核心特性：
1. 显式策略：能解释为什么推荐某个方法
2. 规则学习：从经验中提取可读的决策规则
3. 持续改进：预测 vs 实际对比，不断校准
"""

import numpy as np
import pandas as pd
import scanpy as sc
from typing import List, Dict, Any, Optional, Tuple
from dataclasses import dataclass, asdict
from datetime import datetime
from pathlib import Path
import json
import warnings
warnings.filterwarnings('ignore')

from dataset_profiler import DatasetProfiler, DatasetFeatures
from self_updating_agent import SelfUpdatingAgent, IntegrationRunner, TrainingResult


@dataclass
class StrategyRule:
    """显式策略规则"""
    name: str
    condition: str  # 人类可读的条件描述
    condition_func: callable  # 实际判断函数
    recommendation: str
    confidence: float
    support: int  # 基于多少案例
    examples: List[str]  # 支持该规则的案例
    
    def to_dict(self) -> Dict[str, Any]:
        return {
            'name': self.name,
            'condition': self.condition,
            'recommendation': self.recommendation,
            'confidence': self.confidence,
            'support': self.support,
            'examples': self.examples[:3]  # 只保留前3个示例
        }


@dataclass
class RecommendationExplanation:
    """推荐解释"""
    recommended_method: str
    confidence: float
    reasoning: str  # 主要理由
    strategy_rules: List[StrategyRule]  # 触发的规则
    similar_cases: List[Dict]  # 相似历史案例
    predicted_performance: Dict[str, float]  # 预测性能
    warnings: List[str]  # 警告信息
    alternatives: List[Tuple[str, float]]  # 备选方法及置信度


class RuleExtractor:
    """从经验数据中提取显式规则"""
    
    def __init__(self, experiences: List[Dict]):
        self.experiences = experiences
        self.rules = []
        
    def extract_rules(self) -> List[StrategyRule]:
        """提取所有策略规则"""
        self.rules = []
        
        # 规则1: 小数据集倾向
        self._extract_small_dataset_rule()
        
        # 规则2: 批次不平衡时的方法偏好
        self._extract_batch_imbalance_rule()
        
        # 规则3: 高批次效应时的方法偏好
        self._extract_high_batch_effect_rule()
        
        # 规则4: 细胞类型重叠度影响
        self._extract_celltype_overlap_rule()
        
        # 规则5: 高稀疏度数据偏好
        self._extract_high_sparsity_rule()
        
        return self.rules
    
    def _extract_small_dataset_rule(self):
        """提取小数据集规则"""
        small_data = [e for e in self.experiences if e.features['n_cells'] < 3000]
        if len(small_data) < 3:
            return
            
        # 统计小数据集上各方法的表现
        method_scores = {}
        for e in small_data:
            method = e.method
            score = e.performance.get('total', 0)
            if method not in method_scores:
                method_scores[method] = []
            method_scores[method].append(score)
        
        # 找最佳方法
        best_method = max(method_scores.items(), 
                         key=lambda x: np.mean(x[1]) if x[1] else 0)
        
        if best_method[1]:
            rule = StrategyRule(
                name="小数据集规则",
                condition="细胞数 < 3000",
                condition_func=lambda f: f.n_cells < 3000,
                recommendation=best_method[0],
                confidence=np.mean(best_method[1]),
                support=len(small_data),
                examples=[e.dataset_name for e in small_data[:3]]
            )
            self.rules.append(rule)
    
    def _extract_batch_imbalance_rule(self):
        """提取批次不平衡规则"""
        imbalanced = [e for e in self.experiences 
                     if e.features.get('batch_balance_score', 1) < 0.5]
        if len(imbalanced) < 3:
            return
            
        method_scores = {}
        for e in imbalanced:
            method = e.method
            score = e.performance.get('total', 0)
            if method not in method_scores:
                method_scores[method] = []
            method_scores[method].append(score)
        
        best_method = max(method_scores.items(),
                         key=lambda x: np.mean(x[1]) if x[1] else 0)
        
        if best_method[1]:
            rule = StrategyRule(
                name="批次不平衡规则",
                condition="批次平衡度 < 0.5",
                condition_func=lambda f: f.batch_balance_score < 0.5,
                recommendation=best_method[0],
                confidence=np.mean(best_method[1]),
                support=len(imbalanced),
                examples=[e.dataset_name for e in imbalanced[:3]]
            )
            self.rules.append(rule)
    
    def _extract_high_batch_effect_rule(self):
        """提取高批次效应规则"""
        high_effect = [e for e in self.experiences 
                      if e.features.get('pcr_batch_r2', 0) > 0.3]
        if len(high_effect) < 3:
            return
            
        method_scores = {}
        for e in high_effect:
            method = e.method
            score = e.performance.get('total', 0)
            if method not in method_scores:
                method_scores[method] = []
            method_scores[method].append(score)
        
        best_method = max(method_scores.items(),
                         key=lambda x: np.mean(x[1]) if x[1] else 0)
        
        if best_method[1]:
            rule = StrategyRule(
                name="高批次效应规则",
                condition="PCR batch R² > 0.3 (批次效应强)",
                condition_func=lambda f: f.pcr_batch_r2 > 0.3,
                recommendation=best_method[0],
                confidence=np.mean(best_method[1]),
                support=len(high_effect),
                examples=[e.dataset_name for e in high_effect[:3]]
            )
            self.rules.append(rule)
    
    def _extract_celltype_overlap_rule(self):
        """提取细胞类型重叠规则"""
        low_overlap = [e for e in self.experiences 
                      if e.features.get('batch_cell_type_overlap', 1) < 0.6]
        if len(low_overlap) < 3:
            return
            
        method_scores = {}
        for e in low_overlap:
            method = e.method
            score = e.performance.get('total', 0)
            if method not in method_scores:
                method_scores[method] = []
            method_scores[method].append(score)
        
        best_method = max(method_scores.items(),
                         key=lambda x: np.mean(x[1]) if x[1] else 0)
        
        if best_method[1]:
            rule = StrategyRule(
                name="低细胞类型重叠规则",
                condition="细胞类型跨批次重叠度 < 0.6",
                condition_func=lambda f: f.batch_cell_type_overlap < 0.6,
                recommendation=best_method[0],
                confidence=np.mean(best_method[1]),
                support=len(low_overlap),
                examples=[e.dataset_name for e in low_overlap[:3]]
            )
            self.rules.append(rule)
    
    def _extract_high_sparsity_rule(self):
        """提取高稀疏度规则"""
        high_sparsity = [e for e in self.experiences 
                        if e.features.get('sparsity', 0) > 0.9]
        if len(high_sparsity) < 3:
            return
            
        method_scores = {}
        for e in high_sparsity:
            method = e.method
            score = e.performance.get('total', 0)
            if method not in method_scores:
                method_scores[method] = []
            method_scores[method].append(score)
        
        best_method = max(method_scores.items(),
                         key=lambda x: np.mean(x[1]) if x[1] else 0)
        
        if best_method[1]:
            rule = StrategyRule(
                name="高稀疏度规则",
                condition="数据稀疏度 > 0.9",
                condition_func=lambda f: f.sparsity > 0.9,
                recommendation=best_method[0],
                confidence=np.mean(best_method[1]),
                support=len(high_sparsity),
                examples=[e.dataset_name for e in high_sparsity[:3]]
            )
            self.rules.append(rule)


class LearnableAgent:
    """
    可学习的批次整合 Agent
    
    使用方式：
    1. 学习阶段：在多个数据集上训练，积累经验
    2. 规则提取：从经验中总结显式策略规则
    3. 推荐阶段：对新数据给出可解释的推荐
    4. 验证阶段：实际运行，对比预测 vs 实际，持续改进
    """
    
    def __init__(self, db_path: str = "learnable_agent.db"):
        self.base_agent = SelfUpdatingAgent(db_path)
        self.rules = []
        self.learning_history = []
        
    def learn_from_dataset(self, adata: sc.AnnData, dataset_name: str,
                          batch_key: str = 'batch',
                          label_key: str = 'cell_type') -> Dict[str, Any]:
        """
        从单个数据集学习
        
        流程：
        1. 提取数据特征
        2. 运行所有方法获取真实性能
        3. 存储经验
        4. 重新提取规则
        """
        print(f"\n{'='*70}")
        print(f"📚 从数据集 '{dataset_name}' 学习")
        print(f"{'='*70}")
        
        # 1. 训练并获取结果
        result = self.base_agent.train_on_dataset(
            adata, dataset_name, batch_key, label_key
        )
        
        # 2. 更新规则
        self._update_rules()
        
        # 3. 记录学习历史
        self.learning_history.append({
            'dataset': dataset_name,
            'timestamp': datetime.now().isoformat(),
            'best_method': result['best_method'],
            'best_score': result['best_score'],
            'n_experiences': len(self.base_agent.db.get_all_experiences())
        })
        
        return result
    
    def _update_rules(self):
        """从所有经验中更新规则"""
        experiences = self.base_agent.db.get_all_experiences()
        extractor = RuleExtractor(experiences)
        self.rules = extractor.extract_rules()
        
        print(f"\n📋 已提取 {len(self.rules)} 条策略规则:")
        for rule in self.rules:
            print(f"  • {rule.name}: {rule.condition} → 推荐 {rule.recommendation} "
                  f"(置信度: {rule.confidence:.2f}, 支持: {rule.support}案例)")
    
    def recommend(self, adata: sc.AnnData, 
                  batch_key: str = 'batch',
                  label_key: str = 'cell_type',
                  dataset_name: str = "unknown") -> RecommendationExplanation:
        """
        对新数据集给出可解释的推荐
        """
        print(f"\n{'='*70}")
        print(f"🔍 为数据集 '{dataset_name}' 生成推荐")
        print(f"{'='*70}")
        
        # 1. 提取特征
        print("\n📊 分析数据特征...")
        profiler = DatasetProfiler(adata, batch_key, label_key)
        features = profiler.profile()
        
        # 打印关键特征
        print(f"\n  关键特征:")
        print(f"    • 细胞数: {features.n_cells}")
        print(f"    • 批次: {features.n_batches} (平衡度: {features.batch_balance_score:.2f})")
        print(f"    • 细胞类型: {features.n_cell_types}")
        print(f"    • 批次效应强度: {features.pcr_batch_r2:.3f} (R²)")
        print(f"    • 细胞类型重叠: {features.batch_cell_type_overlap:.2f}")
        print(f"    • 稀疏度: {features.sparsity:.2f}")
        
        # 2. 匹配触发的规则
        triggered_rules = [r for r in self.rules if r.condition_func(features)]
        
        # 3. 基于规则生成推荐
        if triggered_rules:
            # 按置信度排序，选最高的
            best_rule = max(triggered_rules, key=lambda r: r.confidence)
            recommended_method = best_rule.recommendation
            confidence = best_rule.confidence
            
            reasoning = f"基于规则 '{best_rule.name}': {best_rule.condition}"
        else:
            # 没有规则匹配，使用基础推荐引擎
            recommendations = self.base_agent.recommendation_engine.recommend(features)
            if recommendations:
                rec = recommendations[0]
                recommended_method = rec.method
                confidence = rec.confidence
                reasoning = rec.reasoning
            else:
                recommended_method = "No Integration"
                confidence = 0.5
                reasoning = "无历史经验，默认推荐"
        
        # 4. 获取相似案例
        from dataset_profiler import DatasetFeatures
        similar = self.base_agent.recommendation_engine.similarity_engine.find_similar_datasets(
            features, top_k=3
        )
        similar_cases = [
            {
                'dataset': rec.dataset_name,
                'method': rec.method,
                'score': rec.performance.get('total', 0),
                'similarity': sim
            }
            for rec, sim in similar
        ]
        
        # 5. 预测性能
        predicted_performance = self._predict_performance(features, recommended_method)
        
        # 6. 生成警告
        warnings = self._generate_warnings(features)
        
        # 7. 备选方法
        alternatives = self._get_alternatives(features, recommended_method)
        
        explanation = RecommendationExplanation(
            recommended_method=recommended_method,
            confidence=confidence,
            reasoning=reasoning,
            strategy_rules=triggered_rules,
            similar_cases=similar_cases,
            predicted_performance=predicted_performance,
            warnings=warnings,
            alternatives=alternatives
        )
        
        self._print_explanation(explanation)
        
        return explanation
    
    def _predict_performance(self, features: DatasetFeatures, 
                            method: str) -> Dict[str, float]:
        """预测某方法在该数据集上的性能"""
        # 基于相似案例的加权平均
        similar = self.base_agent.recommendation_engine.similarity_engine.find_similar_datasets(
            features, top_k=5
        )
        
        # 过滤出使用该方法的经验
        method_experiences = [s for s, sim in similar if s.method == method]
        
        if not method_experiences:
            return {'total': 0.5, 'batch_correction': 0.5, 'bio_conservation': 0.5}
        
        # 加权平均
        weights = [sim for rec, sim in similar if rec.method == method]
        total = np.average([rec.performance.get('total', 0.5) for rec, sim in similar if rec.method == method], 
                          weights=weights) if weights else 0.5
        batch = np.average([rec.performance.get('batch_correction', 0.5) for rec, sim in similar if rec.method == method],
                          weights=weights) if weights else 0.5
        bio = np.average([rec.performance.get('bio_conservation', 0.5) for rec, sim in similar if rec.method == method],
                        weights=weights) if weights else 0.5
        
        return {
            'total': float(total),
            'batch_correction': float(batch),
            'bio_conservation': float(bio)
        }
    
    def _generate_warnings(self, features: DatasetFeatures) -> List[str]:
        """生成警告信息"""
        warnings = []
        
        if features.n_cells < 1000:
            warnings.append("细胞数较少 (<1000)，结果可能不稳定")
        
        if features.batch_balance_score < 0.3:
            warnings.append("批次极度不平衡，整合效果可能受限")
        
        if features.pcr_batch_r2 > 0.5:
            warnings.append("批次效应极强，可能需要更激进的方法")
        
        if features.batch_cell_type_overlap < 0.4:
            warnings.append("细胞类型跨批次重叠度低，整合可能丢失生物学信号")
        
        return warnings
    
    def _get_alternatives(self, features: DatasetFeatures, 
                         exclude_method: str) -> List[Tuple[str, float]]:
        """获取备选方法"""
        all_methods = ['No Integration', 'Harmony', 'scVI', 'Scanorama', 'BBKNN']
        alternatives = []
        
        for method in all_methods:
            if method != exclude_method:
                pred = self._predict_performance(features, method)
                alternatives.append((method, pred['total']))
        
        # 按预测性能排序
        alternatives.sort(key=lambda x: x[1], reverse=True)
        return alternatives[:3]
    
    def _print_explanation(self, exp: RecommendationExplanation):
        """打印推荐解释"""
        print(f"\n{'='*70}")
        print(f"🎯 推荐结果")
        print(f"{'='*70}")
        print(f"\n推荐方法: {exp.recommended_method}")
        print(f"置信度: {exp.confidence:.1%}")
        print(f"\n💡 理由: {exp.reasoning}")
        
        if exp.strategy_rules:
            print(f"\n📋 触发的策略规则:")
            for rule in exp.strategy_rules:
                print(f"  • {rule.name}: {rule.condition}")
                print(f"    → 推荐 {rule.recommendation} (基于 {rule.support} 个案例)")
        
        print(f"\n📈 预测性能:")
        print(f"  • Total: {exp.predicted_performance['total']:.3f}")
        print(f"  • Batch Correction: {exp.predicted_performance['batch_correction']:.3f}")
        print(f"  • Bio Conservation: {exp.predicted_performance['bio_conservation']:.3f}")
        
        if exp.warnings:
            print(f"\n⚠️  警告:")
            for w in exp.warnings:
                print(f"  • {w}")
        
        print(f"\n🔀 备选方法:")
        for method, score in exp.alternatives:
            print(f"  • {method}: 预测 {score:.3f}")
        
        if exp.similar_cases:
            print(f"\n📚 相似历史案例:")
            for case in exp.similar_cases:
                print(f"  • {case['dataset']}: 使用 {case['method']} 得分 {case['score']:.3f} "
                      f"(相似度: {case['similarity']:.2f})")
    
    def validate_recommendation(self, adata: sc.AnnData, 
                                explanation: RecommendationExplanation,
                                batch_key: str = 'batch',
                                label_key: str = 'cell_type') -> Dict[str, Any]:
        """
        验证推荐：实际运行推荐的方法，对比预测 vs 实际
        """
        print(f"\n{'='*70}")
        print(f"✅ 验证推荐")
        print(f"{'='*70}")
        
        method = explanation.recommended_method
        
        # 实际运行
        print(f"\n实际运行 {method}...")
        runner = IntegrationRunner()
        actual_perf, runtime = runner.run_method(adata, method, batch_key, label_key)
        
        # 对比预测 vs 实际
        predicted = explanation.predicted_performance
        
        comparison = {
            'method': method,
            'predicted_total': predicted['total'],
            'actual_total': actual_perf.get('total', 0),
            'total_error': abs(predicted['total'] - actual_perf.get('total', 0)),
            'predicted_batch': predicted['batch_correction'],
            'actual_batch': actual_perf.get('batch_correction', 0),
            'predicted_bio': predicted['bio_conservation'],
            'actual_bio': actual_perf.get('bio_conservation', 0),
            'runtime_seconds': runtime
        }
        
        print(f"\n📊 预测 vs 实际对比:")
        print(f"  Total Score:")
        print(f"    预测: {comparison['predicted_total']:.3f}")
        print(f"    实际: {comparison['actual_total']:.3f}")
        print(f"    误差: {comparison['total_error']:.3f}")
        
        # 判断是否校准良好
        if comparison['total_error'] < 0.1:
            print(f"\n✅ 预测校准良好 (误差 < 0.1)")
        elif comparison['total_error'] < 0.2:
            print(f"\n⚠️  预测有一定偏差 (误差 0.1-0.2)")
        else:
            print(f"\n❌ 预测偏差较大 (误差 > 0.2)，需要更多训练数据")
        
        return comparison
    
    def export_rules(self, filepath: str = "learned_rules.json"):
        """导出学习到的规则"""
        rules_dict = [r.to_dict() for r in self.rules]
        
        with open(filepath, 'w') as f:
            json.dump({
                'rules': rules_dict,
                'n_experiences': len(self.base_agent.db.get_all_experiences()),
                'learning_history': self.learning_history,
                'export_time': datetime.now().isoformat()
            }, f, indent=2)
        
        print(f"\n💾 规则已导出到: {filepath}")
        return rules_dict
    
    def print_learned_knowledge(self):
        """打印所有学习到的知识"""
        print(f"\n{'='*70}")
        print(f"🧠 学习到的知识总结")
        print(f"{'='*70}")
        
        print(f"\n📊 经验统计:")
        print(f"  • 总经验数: {len(self.base_agent.db.get_all_experiences())}")
        print(f"  • 学习过的数据集: {len(self.learning_history)}")
        
        print(f"\n📋 策略规则 ({len(self.rules)} 条):")
        for i, rule in enumerate(self.rules, 1):
            print(f"\n  {i}. {rule.name}")
            print(f"     条件: {rule.condition}")
            print(f"     推荐: {rule.recommendation}")
            print(f"     置信度: {rule.confidence:.2f} (基于 {rule.support} 个案例)")
            if rule.examples:
                print(f"     示例: {', '.join(rule.examples[:3])}")


if __name__ == "__main__":
    # 演示
    print("🚀 Learnable Agent 演示")
    print("="*70)
    
    # 创建 Agent
    agent = LearnableAgent("demo_learnable.db")
    
    # 加载示例数据
    print("\n📦 加载示例数据 (paul15)...")
    adata = sc.datasets.paul15()
    
    # 模拟批次标签
    np.random.seed(42)
    adata.obs['batch'] = np.random.choice(['batch1', 'batch2'], size=adata.n_obs)
    adata.obs['cell_type'] = adata.obs['paul15_clusters'].astype(str)
    
    # 学习阶段
    result = agent.learn_from_dataset(adata, "paul15_demo", 'batch', 'cell_type')
    
    # 导出规则
    agent.export_rules("demo_rules.json")
    
    # 打印学习到的知识
    agent.print_learned_knowledge()
    
    # 对新数据生成推荐（这里用同一数据演示）
    explanation = agent.recommend(adata, 'batch', 'cell_type', "new_dataset")
    
    # 验证推荐
    comparison = agent.validate_recommendation(adata, explanation, 'batch', 'cell_type')
    
    print("\n✅ 演示完成!")
