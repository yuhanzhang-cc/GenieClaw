#!/usr/bin/env python3
"""
Agent 2: Biological Risk Scorer
计算脱靶位点的风险评分
"""

import pandas as pd
import numpy as np
import os

def calculate_risk_score(row):
    """
    计算风险评分 (0-100)
    
    权重配置:
    - 实验活性 (GUIDE-Seq Reads): 30%
    - 错配数: 20%
    - 基因组区域类型: 30%
    - 基因重要性 (模拟): 20%
    """
    
    # 1. 实验活性评分 (30%) - 越高越危险
    reads = row.get('experimental_activity', 0)
    max_reads = 7539  # 数据中的最大值
    activity_score = min(100, (reads / max_reads) * 100)
    
    # 2. 错配评分 (20%) - 越少越危险
    mismatch = row.get('mismatch_count', 6)
    mismatch_score = max(0, (6 - mismatch) / 6 * 100)  # 0错配=100分, 6错配=0分
    
    # 3. 区域类型评分 (30%) - 越关键越危险
    region_weights = {
        'exon': 100,      # 外显子 - 最高风险
        'utr5': 90,       # 5'UTR - 高风险
        'utr3': 80,       # 3'UTR - 中高风险
        'promoter': 85,   # 启动子 - 高风险
        'intron': 40,     # 内含子 - 中风险
        'intergenic': 10  # 基因间区 - 低风险
    }
    region_type = row.get('region_type', 'intergenic')
    region_score = region_weights.get(region_type, 10)
    
    # 4. 基因重要性评分 (20%) - 模拟数据
    # 实际应用中可以用基因必需性数据库 (如 DepMap)
    gene_importance = 50  # 默认值
    
    # 加权计算
    risk_score = (
        activity_score * 0.30 +
        mismatch_score * 0.20 +
        region_score * 0.30 +
        gene_importance * 0.20
    )
    
    return min(100, max(0, risk_score))

def assign_risk_level(score):
    """根据风险评分分配风险等级"""
    if score >= 80:
        return 'CRITICAL'  # 关键 - 需要立即关注
    elif score >= 60:
        return 'HIGH'      # 高风险
    elif score >= 40:
        return 'MEDIUM'    # 中等风险
    elif score >= 20:
        return 'LOW'       # 低风险
    else:
        return 'MINIMAL'   # 可忽略

def run_agent2(genomic_context_path, exp_validation_path, output_dir):
    """运行 Agent 2"""
    
    print("=" * 60)
    print("Agent 2: Biological Risk Scorer")
    print("=" * 60)
    
    # 读取数据
    genomic_df = pd.read_csv(genomic_context_path)
    exp_df = pd.read_csv(exp_validation_path)
    
    # 合并数据
    merged = genomic_df.merge(
        exp_df[['name', 'experimental_activity', 'mismatch_count', 'cell_type', 
                'sgRNA_sequence', 'Offtarget_Sequence']],
        on='name',
        how='left'
    )
    
    print(f"\n处理 {len(merged)} 个脱靶位点...")
    
    # 计算风险评分
    merged['risk_score'] = merged.apply(calculate_risk_score, axis=1)
    merged['risk_level'] = merged['risk_score'].apply(assign_risk_level)
    
    # 添加风险解释
    risk_explanations = {
        'CRITICAL': '高实验活性 + 关键基因组区域，极可能造成功能性损伤',
        'HIGH': '高实验活性或位于重要区域，需要关注',
        'MEDIUM': '中等风险，建议验证',
        'LOW': '低风险，可能无显著影响',
        'MINIMAL': '风险可忽略'
    }
    merged['risk_explanation'] = merged['risk_level'].map(risk_explanations)
    
    # 排序: 高风险在前
    merged = merged.sort_values(['risk_score', 'experimental_activity'], 
                                ascending=[False, False])
    
    # 选择输出列
    output_cols = [
        'name', 'chrom', 'start', 'end', 'strand',
        'experimental_activity', 'mismatch_count', 'region_type',
        'risk_score', 'risk_level', 'risk_explanation',
        'cell_type', 'sgRNA_sequence', 'Offtarget_Sequence'
    ]
    
    result = merged[output_cols]
    
    # 保存结果
    output_path = os.path.join(output_dir, 'agent2_risk_scores.csv')
    result.to_csv(output_path, index=False)
    
    print(f"\n✅ Agent 2 完成: {output_path}")
    
    # 统计
    print("\n风险等级分布:")
    print(result['risk_level'].value_counts())
    
    print("\n区域类型 vs 风险等级:")
    print(pd.crosstab(result['region_type'], result['risk_level']))
    
    print("\n=== TOP 10 高风险位点 ===")
    top10 = result.head(10)[['name', 'experimental_activity', 'region_type', 
                             'risk_score', 'risk_level']]
    print(top10.to_string(index=False))
    
    return result

if __name__ == '__main__':
    import sys
    
    output_dir = 'output'
    os.makedirs(output_dir, exist_ok=True)
    
    genomic_path = os.path.join(output_dir, 'agent1_genomic_context.csv')
    exp_path = 'input/experimental_validation.csv'
    
    if not os.path.exists(genomic_path):
        print(f"Error: {genomic_path} not found. Run Agent 1 first.")
        sys.exit(1)
    
    result = run_agent2(genomic_path, exp_path, output_dir)
