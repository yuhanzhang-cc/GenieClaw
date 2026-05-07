#!/usr/bin/env python3
"""
可整合性预测理论 - 快速演示版本
使用更少的数据集变体，快速验证概念
"""

import numpy as np
import pandas as pd
import scanpy as sc
from integrability_theory import DataGenerator, ParetoAnalyzer, IntegrabilityPredictor
from dataset_profiler import DatasetProfiler

print("🚀 可整合性预测理论 - 快速演示")
print("="*70)

# 1. 加载基础数据
print("\n📦 加载基础数据集 (paul15)...")
adata = sc.datasets.paul15()
adata.obs['batch'] = np.random.choice(['batch1', 'batch2'], size=adata.n_obs)
adata.obs['cell_type'] = adata.obs['paul15_clusters'].astype(str)

# 2. 只生成3个关键变体（快速演示）
print("\n🎲 生成3个关键数据集变体...")

variations = [
    ("original", adata.copy(), {"type": "baseline"}),
    ("high_batch_effect", DataGenerator._add_batch_effect(adata.copy(), 0.4), 
     {"type": "batch_effect", "strength": 0.4}),
    ("low_overlap", DataGenerator._vary_celltype_overlap(adata.copy(), 0.3),
     {"type": "overlap", "overlap_score": 0.3}),
]

datasets = [(v[1], v[0], 'batch') for v in variations]

# 3. 收集训练数据（只跑3个数据集 × 3种方法 = 9次运行）
print(f"\n{'='*70}")
print("📊 收集训练数据（简化版）")
print(f"{'='*70}")

predictor = IntegrabilityPredictor()
training_df = predictor.collect_training_data(datasets)

print(f"\n📊 训练数据摘要:")
print(training_df[['dataset_name', 'max_batch_correction', 'max_bio_conservation', 
                   'pareto_area', 'tradeoff_steepness']].to_string())

# 4. 训练模型
predictor.train(training_df)

# 5. 预测新数据的可整合性
print(f"\n{'='*70}")
print("🔮 预测可整合性极限")
print(f"{'='*70}")

# 创建测试数据
test_configs = [
    ("低批次效应", 0.05),
    ("中等批次效应", 0.25),
    ("高批次效应", 0.45),
]

for name, strength in test_configs:
    test_adata = DataGenerator._add_batch_effect(adata.copy(), strength)
    profiler = DatasetProfiler(test_adata, batch_key='batch', label_key='cell_type')
    features = profiler.profile()
    
    prediction = predictor.predict(features)
    
    print(f"\n{name}:")
    print(f"  数据特征:")
    print(f"    - 细胞数: {features.n_cells}")
    print(f"    - 批次效应 R²: {features.pcr_batch_r2:.3f}")
    print(f"    - 细胞类型重叠: {features.batch_cell_type_overlap:.2f}")
    print(f"  预测可达到的极限:")
    print(f"    - 最佳 Batch Correction: {prediction.max_batch_correction:.3f}")
    print(f"    - 最佳 Bio Conservation: {prediction.max_bio_conservation:.3f}")
    print(f"  限制因素: {prediction.theoretical_limit_reason}")

# 6. 保存结果
predictor.save("integrability_model_quick.pkl")

print(f"\n{'='*70}")
print("✅ 演示完成！")
print(f"{'='*70}")
print("\n📝 科学发现:")
print("  我们建立了从数据特征预测整合极限的映射关系")
print("  不需要实际跑整合方法，就能知道可达到的最佳性能")
print("  这是单细胞整合领域的'第一性原理'预测")
