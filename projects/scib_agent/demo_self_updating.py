#!/usr/bin/env python3
"""
Demo: Self-Updating Agent 演示
展示核心功能：训练 → 推荐 → 评估
"""

import scanpy as sc
from pathlib import Path

# 导入模块
from self_updating_agent import SelfUpdatingAgent, print_agent_status
from recommendation_engine import print_recommendations


def demo():
    """完整演示流程"""
    
    print("\n" + "="*70)
    print("🚀 Self-Updating Agent 演示")
    print("="*70)
    
    # 1. 创建 Agent
    print("\n📦 步骤 1: 创建 Agent")
    print("-"*70)
    agent = SelfUpdatingAgent("demo_experiences.db")
    print("✅ Agent 创建成功")
    print_agent_status(agent)
    
    # 2. 加载数据
    print("\n📊 步骤 2: 加载测试数据")
    print("-"*70)
    data_path = Path("/home/cxsy2/.openclaw/workspace/data/scib_benchmark/paul15_with_batch.h5ad")
    
    if not data_path.exists():
        print(f"❌ 数据文件不存在: {data_path}")
        print("   请确保数据文件存在后再运行演示")
        return
    
    adata = sc.read_h5ad(data_path)
    print(f"✅ 加载数据: {adata.shape}")
    print(f"   批次: {adata.obs['batch'].nunique()}")
    print(f"   细胞类型: {adata.obs['paul15_clusters'].nunique()}")
    
    # 3. 训练（只测试部分方法以节省时间）
    print("\n🎓 步骤 3: 训练（测试整合方法）")
    print("-"*70)
    print("注意: 演示只测试部分方法以节省时间")
    
    summary = agent.train_on_dataset(
        adata,
        dataset_name="paul15_demo",
        batch_key="batch",
        label_key="paul15_clusters",
        methods=["No Integration", "Harmony"]  # 演示只测试两种方法
    )
    
    # 4. 查看训练后的状态
    print("\n📈 步骤 4: 训练后状态")
    print("-"*70)
    print_agent_status(agent)
    
    # 5. 获取推荐
    print("\n🎯 步骤 5: 获取方法推荐")
    print("-"*70)
    recommendations = agent.recommend(adata, batch_key="batch", label_key="paul15_clusters")
    print_recommendations(recommendations)
    
    # 6. 导出经验
    print("\n💾 步骤 6: 导出经验数据库")
    print("-"*70)
    export_path = "demo_experiences_export.json"
    agent.export_experiences(export_path)
    
    # 7. 总结
    print("\n" + "="*70)
    print("✅ 演示完成!")
    print("="*70)
    print(f"""
演示总结:
- 训练了 {len(summary['results'])} 种方法
- 最佳方法: {summary['best_method']} (Score: {summary['best_score']:.3f})
- 经验记录已保存到: demo_experiences.db
- 经验已导出到: {export_path}

下一步:
1. 运行 batch_training.py 进行完整训练
2. 运行 analyze_performance.py 生成分析报告
3. 使用推荐功能为你的数据选择整合方法
""")


if __name__ == "__main__":
    demo()