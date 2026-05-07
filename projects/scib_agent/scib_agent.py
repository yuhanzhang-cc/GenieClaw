#!/usr/bin/env python3
"""
scIB Agent - 智能单细胞整合方法推荐系统

使用示例:
    from scib_agent import scIBAgent
    
    agent = scIBAgent()
    report = agent.analyze(adata)
    print(report)
"""

import scanpy as sc
import numpy as np
from typing import Dict, Any, Optional
from pathlib import Path

# 导入模块
import sys
sys.path.insert(0, str(Path(__file__).parent))
from data_profiler import DataProfiler
from agent_engine_v2 import AgentDecisionEngineV2 as AgentDecisionEngine


class scIBAgent:
    """
    scIB Agent - 智能单细胞数据整合方法推荐
    
    功能:
    1. 自动分析数据特征
    2. 推荐最优整合方法
    3. 提供可解释的推荐理由
    4. 生成完整分析报告
    """
    
    def __init__(self):
        self.profiler = None
        self.engine = AgentDecisionEngine()
        self.features = None
        self.recommendation = None
        
    def analyze(self, adata: sc.AnnData, batch_key: Optional[str] = None) -> str:
        """
        分析数据并生成完整报告
        
        Parameters:
        -----------
        adata : AnnData
            单细胞数据对象
        batch_key : str, optional
            批次信息列名，如果不提供会自动创建模拟批次
            
        Returns:
        --------
        str
            完整分析报告
        """
        # 如果没有批次信息，创建模拟批次用于分析
        if batch_key is None or batch_key not in adata.obs.columns:
            print("⚠️  未提供批次信息，创建模拟批次用于分析...")
            np.random.seed(42)
            adata.obs['batch'] = np.random.choice(
                ['Batch1', 'Batch2', 'Batch3'], 
                size=adata.n_obs, 
                p=[0.4, 0.35, 0.25]
            )
            batch_key = 'batch'
        
        # 确保批次列存在
        if 'batch' not in adata.obs.columns and batch_key:
            adata.obs['batch'] = adata.obs[batch_key]
        
        # 步骤1: 数据特征分析
        print("🔍 步骤 1/3: 分析数据特征...")
        self.profiler = DataProfiler(adata)
        self.features = self.profiler.extract_all_features()
        
        # 步骤2: 方法推荐
        print("🤖 步骤 2/3: 生成方法推荐...")
        self.recommendation = self.engine.recommend(self.features)
        
        # 步骤3: 生成报告
        print("📊 步骤 3/3: 生成分析报告...")
        report = self._generate_full_report()
        
        return report
    
    def _generate_full_report(self) -> str:
        """生成完整分析报告"""
        lines = []
        
        # 标题
        lines.append("="*70)
        lines.append(" "*20 + "scIB Agent 分析报告")
        lines.append("="*70)
        
        # 数据特征部分
        lines.append("\n" + "📋 数据特征分析")
        lines.append("-"*70)
        lines.append(self.profiler.get_summary_report())
        
        # 方法推荐部分
        lines.append("\n" + "🎯 整合方法推荐")
        lines.append("-"*70)
        lines.append(self.engine.get_method_comparison(self.features))
        
        # 行动建议
        lines.append("\n" + "💡 行动建议")
        lines.append("-"*70)
        lines.append(self._generate_action_plan())
        
        lines.append("\n" + "="*70)
        lines.append(" "*25 + "报告结束")
        lines.append("="*70)
        
        return "\n".join(lines)
    
    def _generate_action_plan(self) -> str:
        """生成行动建议"""
        rec = self.recommendation
        method_name = rec['recommended']
        method_info = rec['method_info']
        
        lines = []
        
        lines.append(f"\n基于数据分析，建议采取以下步骤:")
        lines.append(f"\n1. 【首选方案】使用 {method_info.name}")
        lines.append(f"   安装命令: pip install {self._get_install_command(method_name)}")
        lines.append(f"   预期运行时间: {self._estimate_runtime(method_name)}")
        
        if rec['alternatives']:
            lines.append(f"\n2. 【备选方案】如果首选方案效果不佳，尝试:")
            for alt in rec['alternatives'][:2]:
                alt_method = self.engine.methods[alt]
                lines.append(f"   - {alt_method.name}")
        
        lines.append(f"\n3. 【评估指标】使用 scIB metrics 评估整合效果:")
        lines.append(f"   - Bio conservation (生物信号保留): 目标 > 0.7")
        lines.append(f"   - Batch correction (批次校正): 目标 > 0.5")
        lines.append(f"   - Total (综合得分): 目标 > 0.7")
        
        lines.append(f"\n4. 【注意事项】")
        for con in method_info.cons:
            lines.append(f"   ⚠ {con}")
        
        return "\n".join(lines)
    
    def _get_install_command(self, method_name: str) -> str:
        """获取安装命令"""
        install_map = {
            'none': 'scanpy',
            'harmony': 'harmonypy',
            'scanorama': 'scanorama',
            'scvi': 'scvi-tools',
            'bbknn': 'bbknn',
        }
        return install_map.get(method_name, 'scanpy')
    
    def _estimate_runtime(self, method_name: str) -> str:
        """估计运行时间"""
        basic = self.features.get('basic_stats', {})
        n_cells = basic.get('n_cells', 5000)
        
        runtime_map = {
            'none': '< 1 分钟',
            'harmony': '< 5 分钟' if n_cells < 10000 else '5-15 分钟',
            'scanorama': '5-15 分钟' if n_cells < 10000 else '15-60 分钟',
            'scvi': '10-30 分钟 (GPU)' if n_cells < 10000 else '30-120 分钟 (GPU)',
            'bbknn': '< 5 分钟',
        }
        return runtime_map.get(method_name, '未知')
    
    def get_features(self) -> Dict[str, Any]:
        """获取数据特征"""
        return self.features
    
    def get_recommendation(self) -> Dict[str, Any]:
        """获取方法推荐"""
        return self.recommendation


# 便捷函数
def quick_analyze(adata: sc.AnnData, batch_key: Optional[str] = None) -> str:
    """快速分析数据"""
    agent = scIBAgent()
    return agent.analyze(adata, batch_key)


if __name__ == "__main__":
    # 测试
    print("🧬 scIB Agent - 智能单细胞整合方法推荐系统")
    print("="*70)
    
    # 加载测试数据
    adata = sc.read_h5ad('/home/cxsy2/.openclaw/workspace/projects/lung_cancer_analysis/data/raw/pbmc3k_processed_v2.h5ad')
    
    # 运行分析
    agent = scIBAgent()
    report = agent.analyze(adata)
    
    print(report)
    
    # 保存报告
    output_file = '/home/cxsy2/.openclaw/workspace/data/scib_benchmark/scib_agent_report.txt'
    with open(output_file, 'w') as f:
        f.write(report)
    print(f"\n✅ 报告已保存: {output_file}")
