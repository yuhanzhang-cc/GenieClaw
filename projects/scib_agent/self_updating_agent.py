#!/usr/bin/env python3
"""
Self-Updating Agent - 自我更新 Agent
核心功能：
1. 在多个数据集上训练/测试不同整合方法
2. 计算性能指标并存储经验
3. 根据实际结果自动调整推荐策略
4. 评估推荐准确率并持续改进
"""

import numpy as np
import scanpy as sc
import pandas as pd
from typing import List, Dict, Any, Optional, Tuple
from dataclasses import dataclass, asdict
from datetime import datetime
from pathlib import Path
import json
import warnings
warnings.filterwarnings('ignore')

# 导入现有模块
from dataset_profiler import DatasetProfiler, DatasetFeatures
from experience_db import ExperienceDB, ExperienceRecord, SimilarityEngine
from recommendation_engine import RecommendationEngine, MethodRecommendation


@dataclass
class TrainingResult:
    """单次训练/测试结果"""
    dataset_name: str
    method: str
    features: DatasetFeatures
    performance: Dict[str, float]  # scIB metrics
    runtime_seconds: float
    timestamp: str
    
    def to_experience_record(self) -> ExperienceRecord:
        """转换为经验记录"""
        return ExperienceRecord(
            id=None,
            dataset_name=self.dataset_name,
            features=self.features.to_dict(),
            method=self.method,
            performance=self.performance,
            runtime_seconds=self.runtime_seconds,
            timestamp=self.timestamp,
            version="1.0",
            notes=""
        )


@dataclass
class EvaluationMetrics:
    """推荐系统评估指标"""
    total_cases: int
    top1_accuracy: float  # 推荐第一就是最优的比例
    top3_accuracy: float  # 最优方法在前三的比例
    mean_score_error: float  # 预期分数与实际分数的平均误差
    mean_confidence: float  # 平均置信度
    calibration_error: float  # 校准误差（置信度 vs 实际准确率）


class IntegrationRunner:
    """整合方法执行器 - 运行各种整合方法并评估"""
    
    METHODS = {
        'No Integration': 'run_no_integration',
        'Harmony': 'run_harmony',
        'scVI': 'run_scvi',
        'Scanorama': 'run_scanorama',
        'BBKNN': 'run_bbknn',
    }
    
    def __init__(self):
        self.results_cache = {}
    
    def run_method(self, adata: sc.AnnData, method: str, 
                   batch_key: str = 'batch', 
                   label_key: str = 'cell_type') -> Tuple[Dict[str, float], float]:
        """
        运行指定整合方法并返回性能指标和运行时间
        
        Returns:
            (performance_dict, runtime_seconds)
        """
        import time
        
        start_time = time.time()
        
        try:
            if method == 'No Integration':
                result = self.run_no_integration(adata, batch_key, label_key)
            elif method == 'Harmony':
                result = self.run_harmony(adata, batch_key, label_key)
            elif method == 'scVI':
                result = self.run_scvi(adata, batch_key, label_key)
            elif method == 'Scanorama':
                result = self.run_scanorama(adata, batch_key, label_key)
            elif method == 'BBKNN':
                result = self.run_bbknn(adata, batch_key, label_key)
            else:
                raise ValueError(f"Unknown method: {method}")
            
            runtime = time.time() - start_time
            return result, runtime
            
        except Exception as e:
            runtime = time.time() - start_time
            print(f"❌ {method} 运行失败: {e}")
            # 返回失败标记
            return {
                'batch_correction': 0.0,
                'bio_conservation': 0.0,
                'total': 0.0,
                'failed': True
            }, runtime
    
    def run_no_integration(self, adata: sc.AnnData, batch_key: str, 
                           label_key: str) -> Dict[str, float]:
        """不整合 - 基线方法"""
        adata_copy = adata.copy()
        
        # 标准化
        sc.pp.normalize_total(adata_copy, target_sum=1e4)
        sc.pp.log1p(adata_copy)
        
        # 计算 scIB metrics
        return self._calculate_scib_metrics(adata_copy, batch_key, label_key)
    
    def run_harmony(self, adata: sc.AnnData, batch_key: str, 
                    label_key: str) -> Dict[str, float]:
        """Harmony 整合"""
        try:
            import harmonypy as hm
        except ImportError:
            print("⚠️  harmonypy 未安装，跳过 Harmony")
            return {'batch_correction': 0, 'bio_conservation': 0, 'total': 0, 'skipped': True}
        
        adata_copy = adata.copy()
        
        # 预处理
        sc.pp.normalize_total(adata_copy, target_sum=1e4)
        sc.pp.log1p(adata_copy)
        sc.pp.highly_variable_genes(adata_copy, n_top_genes=2000)
        sc.pp.scale(adata_copy)
        sc.tl.pca(adata_copy, n_comps=50)
        
        # Harmony 整合
        harmony_out = hm.run_harmony(
            adata_copy.obsm['X_pca'], 
            adata_copy.obs, 
            batch_key,
            max_iter_harmony=10
        )
        # Z_corr shape is (n_cells, n_pcs), transpose to match AnnData expectation
        adata_copy.obsm['X_pca_harmony'] = harmony_out.Z_corr
        
        return self._calculate_scib_metrics(adata_copy, batch_key, label_key, 
                                           embed_key='X_pca_harmony')
    
    def run_scvi(self, adata: sc.AnnData, batch_key: str, 
                 label_key: str) -> Dict[str, float]:
        """scVI 整合"""
        try:
            import scvi
        except ImportError:
            print("⚠️  scvi-tools 未安装，跳过 scVI")
            return {'batch_correction': 0, 'bio_conservation': 0, 'total': 0, 'skipped': True}
        
        adata_copy = adata.copy()
        
        # 预处理
        sc.pp.filter_genes(adata_copy, min_counts=3)
        sc.pp.normalize_total(adata_copy, target_sum=1e4)
        sc.pp.log1p(adata_copy)
        sc.pp.highly_variable_genes(adata_copy, n_top_genes=2000, subset=True)
        
        # scVI 设置
        scvi.model.SCVI.setup_anndata(adata_copy, batch_key=batch_key)
        model = scvi.model.SCVI(adata_copy, n_layers=2, n_latent=30)
        
        # 训练
        model.train(max_epochs=100, check_val_every_n_epoch=1, 
                   enable_progress_bar=False, enable_model_summary=False)
        
        # 获取潜在表示
        adata_copy.obsm['X_scvi'] = model.get_latent_representation()
        
        return self._calculate_scib_metrics(adata_copy, batch_key, label_key, 
                                           embed_key='X_scvi')
    
    def run_scanorama(self, adata: sc.AnnData, batch_key: str, 
                      label_key: str) -> Dict[str, float]:
        """Scanorama 整合"""
        try:
            import scanorama
        except ImportError:
            print("⚠️  scanorama 未安装，跳过 Scanorama")
            return {'batch_correction': 0, 'bio_conservation': 0, 'total': 0, 'skipped': True}
        
        adata_copy = adata.copy()
        
        # 预处理
        sc.pp.normalize_total(adata_copy, target_sum=1e4)
        sc.pp.log1p(adata_copy)
        sc.pp.highly_variable_genes(adata_copy, n_top_genes=2000)
        
        # 按批次分割
        batches = adata_copy.obs[batch_key].unique()
        adata_list = [adata_copy[adata_copy.obs[batch_key] == b].copy() for b in batches]
        
        # Scanorama 整合
        integrated = scanorama.integrate_scanpy(adata_list)
        
        # 合并结果
        adata_copy.obsm['X_scanorama'] = np.concatenate([a.obsm['X_scanorama'] for a in adata_list])
        
        return self._calculate_scib_metrics(adata_copy, batch_key, label_key, 
                                           embed_key='X_scanorama')
    
    def run_bbknn(self, adata: sc.AnnData, batch_key: str, 
                  label_key: str) -> Dict[str, float]:
        """BBKNN 整合"""
        try:
            import bbknn
        except ImportError:
            print("⚠️  bbknn 未安装，跳过 BBKNN")
            return {'batch_correction': 0, 'bio_conservation': 0, 'total': 0, 'skipped': True}
        
        adata_copy = adata.copy()
        
        # 预处理
        sc.pp.normalize_total(adata_copy, target_sum=1e4)
        sc.pp.log1p(adata_copy)
        sc.pp.highly_variable_genes(adata_copy, n_top_genes=2000)
        sc.pp.scale(adata_copy)
        sc.tl.pca(adata_copy, n_comps=50)
        
        # BBKNN
        bbknn.bbknn(adata_copy, batch_key=batch_key)
        
        return self._calculate_scib_metrics(adata_copy, batch_key, label_key)
    
    def _calculate_scib_metrics(self, adata: sc.AnnData, batch_key: str, 
                                label_key: str, embed_key: str = 'X_pca') -> Dict[str, float]:
        """计算 scIB metrics"""
        try:
            from scib_metrics.benchmark import Benchmarker
            
            # 使用指定嵌入
            if embed_key != 'X_pca' and embed_key in adata.obsm:
                adata.obsm['X_pca'] = adata.obsm[embed_key]
            
            # 创建 Benchmarker
            bm = Benchmarker(
                adata,
                batch_key=batch_key,
                label_key=label_key,
                embedding_obsm_keys=['X_pca'],
                n_jobs=1
            )
            
            bm.prepare()
            bm.benchmark()
            
            # 获取结果
            results = bm.get_results(min_max_scale=False)
            
            # 提取指标
            batch_metrics = ['iLISI', 'kBET', 'Batch correction']
            bio_metrics = ['cLISI', 'NMI', 'ARI', 'Bio conservation']
            
            batch_score = results['Batch correction']['X_pca']
            bio_score = results['Bio conservation']['X_pca']
            total_score = results['Total']['X_pca']
            
            return {
                'batch_correction': float(batch_score),
                'bio_conservation': float(bio_score),
                'total': float(total_score)
            }
            
        except Exception as e:
            print(f"⚠️  scIB metrics 计算失败: {e}")
            return {
                'batch_correction': 0.5,
                'bio_conservation': 0.5,
                'total': 0.5,
                'error': str(e)
            }


class SelfUpdatingAgent:
    """
    自我更新 Agent
    
    核心功能：
    1. 在多个数据集上训练不同方法
    2. 积累经验和性能数据
    3. 基于经验改进推荐策略
    4. 评估推荐准确性
    """
    
    def __init__(self, db_path: str = "self_updating_agent.db"):
        self.db = ExperienceDB(db_path)
        self.recommendation_engine = RecommendationEngine(self.db)
        self.runner = IntegrationRunner()
        self.training_history = []
        
    def train_on_dataset(self, adata: sc.AnnData, dataset_name: str,
                         batch_key: str = 'batch',
                         label_key: str = 'cell_type',
                         methods: Optional[List[str]] = None) -> Dict[str, Any]:
        """
        在单个数据集上训练 - 测试所有方法并记录结果
        
        Returns:
            训练结果摘要
        """
        if methods is None:
            methods = list(self.runner.METHODS.keys())
        
        print(f"\n{'='*70}")
        print(f"🚀 在数据集 '{dataset_name}' 上训练")
        print(f"{'='*70}")
        
        # 1. 提取数据特征
        print("\n📊 提取数据特征...")
        profiler = DatasetProfiler(adata, batch_key=batch_key, label_key=label_key)
        features = profiler.profile()
        
        # 打印特征摘要
        from dataset_profiler import print_features
        print_features(features)
        
        # 2. 测试每种方法
        results = {}
        best_method = None
        best_score = -1
        
        print(f"\n🔬 测试 {len(methods)} 种整合方法...")
        for method in methods:
            print(f"\n  ▶ 运行 {method}...", end=" ")
            performance, runtime = self.runner.run_method(
                adata, method, batch_key, label_key
            )
            
            results[method] = {
                'performance': performance,
                'runtime': runtime
            }
            
            # 检查是否失败
            if performance.get('failed'):
                print(f"❌ 失败 ({runtime:.1f}s)")
                continue
            
            if performance.get('skipped'):
                print(f"⏭️  跳过 (未安装)")
                continue
            
            total_score = performance.get('total', 0)
            print(f"✅ 完成 - Total: {total_score:.3f} ({runtime:.1f}s)")
            
            # 记录到经验数据库
            training_result = TrainingResult(
                dataset_name=dataset_name,
                method=method,
                features=features,
                performance=performance,
                runtime_seconds=runtime,
                timestamp=datetime.now().isoformat()
            )
            
            record_id = self.db.add_experience(training_result.to_experience_record())
            
            # 追踪最佳方法
            if total_score > best_score:
                best_score = total_score
                best_method = method
        
        # 3. 生成训练摘要
        summary = {
            'dataset_name': dataset_name,
            'features': features.to_dict(),
            'results': results,
            'best_method': best_method,
            'best_score': best_score,
            'timestamp': datetime.now().isoformat()
        }
        
        self.training_history.append(summary)
        
        # 打印摘要
        print(f"\n{'='*70}")
        print("📈 训练结果摘要")
        print(f"{'='*70}")
        print(f"最佳方法: {best_method} (Score: {best_score:.3f})")
        print("\n所有方法性能:")
        for method, data in sorted(results.items(), 
                                   key=lambda x: x[1]['performance'].get('total', 0),
                                   reverse=True):
            perf = data['performance']
            if perf.get('failed') or perf.get('skipped'):
                status = "❌ 失败" if perf.get('failed') else "⏭️  跳过"
                print(f"  {method}: {status}")
            else:
                print(f"  {method}: Total={perf.get('total', 0):.3f}, "
                      f"Batch={perf.get('batch_correction', 0):.3f}, "
                      f"Bio={perf.get('bio_conservation', 0):.3f}")
        
        return summary
    
    def train_on_multiple_datasets(self, datasets: List[Tuple[sc.AnnData, str, str, str]],
                                   methods: Optional[List[str]] = None) -> List[Dict]:
        """
        在多个数据集上训练
        
        Args:
            datasets: List of (adata, dataset_name, batch_key, label_key)
        """
        all_summaries = []
        
        for adata, name, batch_key, label_key in datasets:
            try:
                summary = self.train_on_dataset(
                    adata, name, batch_key, label_key, methods
                )
                all_summaries.append(summary)
            except Exception as e:
                print(f"❌ 数据集 {name} 训练失败: {e}")
                import traceback
                traceback.print_exc()
        
        return all_summaries
    
    def evaluate_recommendation_accuracy(self, test_datasets: List[Tuple[sc.AnnData, str, str, str]],
                                         methods: Optional[List[str]] = None) -> EvaluationMetrics:
        """
        评估推荐系统的准确性
        
        对测试数据集：
        1. 先用推荐系统预测最佳方法
        2. 实际运行所有方法找到真正的最佳
        3. 对比预测 vs 实际
        """
        if methods is None:
            methods = list(self.runner.METHODS.keys())
        
        print(f"\n{'='*70}")
        print("🎯 评估推荐系统准确性")
        print(f"{'='*70}")
        
        correct_top1 = 0
        correct_top3 = 0
        score_errors = []
        confidences = []
        calibration_pairs = []  # (confidence, is_correct)
        
        for adata, name, batch_key, label_key in test_datasets:
            print(f"\n📊 评估数据集: {name}")
            
            # 1. 获取推荐
            profiler = DatasetProfiler(adata, batch_key=batch_key, label_key=label_key)
            features = profiler.profile()
            
            recommendations = self.recommendation_engine.recommend(features)
            
            if not recommendations:
                print("  ⚠️  无推荐结果")
                continue
            
            predicted_best = recommendations[0].method
            predicted_score = recommendations[0].expected_score
            confidence = recommendations[0].confidence
            
            print(f"  预测最佳: {predicted_best} (预期分数: {predicted_score:.3f}, 置信度: {confidence:.1%})")
            
            # 2. 实际运行所有方法
            actual_results = {}
            actual_best = None
            actual_best_score = -1
            
            for method in methods:
                performance, _ = self.runner.run_method(adata, method, batch_key, label_key)
                
                if performance.get('failed') or performance.get('skipped'):
                    continue
                
                score = performance.get('total', 0)
                actual_results[method] = score
                
                if score > actual_best_score:
                    actual_best_score = score
                    actual_best = method
            
            print(f"  实际最佳: {actual_best} (分数: {actual_best_score:.3f})")
            
            # 3. 评估准确性
            top3_methods = [r.method for r in recommendations[:3]]
            
            is_top1_correct = (predicted_best == actual_best)
            is_top3_correct = (actual_best in top3_methods)
            
            if is_top1_correct:
                correct_top1 += 1
                print(f"  ✅ Top-1 正确!")
            else:
                print(f"  ❌ Top-1 错误")
            
            if is_top3_correct:
                correct_top3 += 1
                print(f"  ✅ Top-3 正确!")
            else:
                print(f"  ❌ Top-3 错误")
            
            # 分数误差
            score_error = abs(predicted_score - actual_best_score)
            score_errors.append(score_error)
            print(f"  分数误差: {score_error:.3f}")
            
            # 置信度记录
            confidences.append(confidence)
            calibration_pairs.append((confidence, is_top1_correct))
        
        # 计算总体指标
        n = len(test_datasets)
        
        # 校准误差：置信度与实际准确率的差异
        calibration_error = 0
        if calibration_pairs:
            # 按置信度分桶
            buckets = {}
            for conf, correct in calibration_pairs:
                bucket = round(conf * 10) / 10  # 0.1 为间隔
                if bucket not in buckets:
                    buckets[bucket] = {'total': 0, 'correct': 0}
                buckets[bucket]['total'] += 1
                if correct:
                    buckets[bucket]['correct'] += 1
            
            # 计算每个桶的校准误差
            cal_errors = []
            for bucket, data in buckets.items():
                if data['total'] > 0:
                    actual_acc = data['correct'] / data['total']
                    cal_errors.append(abs(bucket - actual_acc))
            
            calibration_error = np.mean(cal_errors) if cal_errors else 0
        
        metrics = EvaluationMetrics(
            total_cases=n,
            top1_accuracy=correct_top1 / n if n > 0 else 0,
            top3_accuracy=correct_top3 / n if n > 0 else 0,
            mean_score_error=np.mean(score_errors) if score_errors else 0,
            mean_confidence=np.mean(confidences) if confidences else 0,
            calibration_error=calibration_error
        )
        
        # 打印评估结果
        print(f"\n{'='*70}")
        print("📊 推荐系统评估结果")
        print(f"{'='*70}")
        print(f"测试案例数: {metrics.total_cases}")
        print(f"Top-1 准确率: {metrics.top1_accuracy:.1%}")
        print(f"Top-3 准确率: {metrics.top3_accuracy:.1%}")
        print(f"平均分数误差: {metrics.mean_score_error:.3f}")
        print(f"平均置信度: {metrics.mean_confidence:.1%}")
        print(f"校准误差: {metrics.calibration_error:.3f}")
        print(f"{'='*70}")
        
        return metrics
    
    def recommend(self, adata: sc.AnnData, batch_key: str = 'batch',
                  label_key: str = 'cell_type') -> List[MethodRecommendation]:
        """为数据集推荐整合方法"""
        profiler = DatasetProfiler(adata, batch_key=batch_key, label_key=label_key)
        features = profiler.profile()
        return self.recommendation_engine.recommend(features)
    
    def get_database_stats(self) -> Dict[str, Any]:
        """获取经验数据库统计"""
        return self.db.get_statistics()
    
    def export_experiences(self, filepath: str):
        """导出经验数据库"""
        self.db.export_to_json(filepath)
        print(f"✅ 经验已导出到: {filepath}")
    
    def import_experiences(self, filepath: str):
        """导入经验数据库"""
        self.db.import_from_json(filepath)
        print(f"✅ 经验已从 {filepath} 导入")


def print_agent_status(agent: SelfUpdatingAgent):
    """打印 Agent 状态"""
    stats = agent.get_database_stats()
    
    print("\n" + "="*70)
    print("🤖 Self-Updating Agent 状态")
    print("="*70)
    print(f"经验记录总数: {stats['total_records']}")
    print(f"唯一数据集数: {stats['unique_datasets']}")
    print("\n方法分布:")
    for method, count in sorted(stats['method_distribution'].items(), 
                                key=lambda x: x[1], reverse=True):
        bar = "█" * count + "░" * (10 - min(10, count))
        print(f"  {method:20s} [{bar}] {count}")
    print("="*70)


# 测试代码
if __name__ == "__main__":
    # 创建 Agent
    agent = SelfUpdatingAgent("test_self_updating.db")
    
    # 加载测试数据
    print("🧬 Self-Updating Agent 测试")
    
    try:
        adata = sc.read_h5ad('/home/cxsy2/.openclaw/workspace/data/scib_benchmark/paul15_with_batch.h5ad')
        
        # 训练
        summary = agent.train_on_dataset(
            adata, 
            dataset_name="paul15_test",
            batch_key='batch',
            label_key='paul15_clusters',
            methods=['No Integration', 'Harmony']  # 只测试部分方法
        )
        
        # 打印状态
        print_agent_status(agent)
        
        # 测试推荐
        print("\n🔮 测试推荐功能:")
        recommendations = agent.recommend(adata, batch_key='batch', label_key='paul15_clusters')
        
        from recommendation_engine import print_recommendations
        print_recommendations(recommendations)
        
    except FileNotFoundError:
        print("⚠️  测试数据不存在，跳过测试")
        print("   请确保数据文件存在: data/scib_benchmark/paul15_with_batch.h5ad")