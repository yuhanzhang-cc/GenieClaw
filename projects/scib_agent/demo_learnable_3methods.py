#!/usr/bin/env python3
"""
Learnable Agent 演示 - 3 种方法版本
使用: No Integration, Harmony, scVI
"""

import numpy as np
import scanpy as sc
from learnable_agent import LearnableAgent

print("🚀 Learnable Agent 演示 (3 种方法)")
print("="*70)

# 创建 Agent
agent = LearnableAgent("demo_3methods.db")

# 加载示例数据
print("\n📦 加载示例数据 (paul15)...")
adata = sc.datasets.paul15()

# 模拟批次标签
np.random.seed(42)
adata.obs['batch'] = np.random.choice(['batch1', 'batch2'], size=adata.n_obs)
adata.obs['cell_type'] = adata.obs['paul15_clusters'].astype(str)

print(f"数据: {adata.n_obs} 细胞 x {adata.n_vars} 基因")
print(f"批次: {adata.obs['batch'].unique().tolist()}")
print(f"细胞类型: {len(adata.obs['cell_type'].unique())} 种")

# 学习阶段
print("\n" + "="*70)
print("📚 阶段 1: 从数据集学习")
print("="*70)

result = agent.learn_from_dataset(adata, "paul15_demo", 'batch', 'cell_type')

# 导出规则
agent.export_rules("demo_3methods_rules.json")

# 打印学习到的知识
agent.print_learned_knowledge()

# 推荐阶段
print("\n" + "="*70)
print("🔍 阶段 2: 为新数据生成推荐")
print("="*70)

explanation = agent.recommend(adata, 'batch', 'cell_type', "new_dataset")

# 验证阶段
print("\n" + "="*70)
print("✅ 阶段 3: 验证推荐准确性")
print("="*70)

comparison = agent.validate_recommendation(adata, explanation, 'batch', 'cell_type')

print("\n" + "="*70)
print("🎉 演示完成!")
print("="*70)

# 总结
print("\n📊 总结:")
print(f"  • 学习方法数: 3 种 (No Integration, Harmony, scVI)")
print(f"  • 提取规则数: {len(agent.rules)} 条")
print(f"  • 推荐方法: {explanation.recommended_method}")
print(f"  • 预测准确率: {1 - comparison['total_error']:.1%}")
