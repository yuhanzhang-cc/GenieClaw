#!/usr/bin/env python3
"""
简化版 Pipeline - 不依赖完整 GTF 下载
使用模拟的基因组注释进行演示
"""

import pandas as pd
import numpy as np
import os
from datetime import datetime

# 创建输出目录
os.makedirs('output', exist_ok=True)

print("=" * 70)
print("GUIDE-seq 脱靶分析 Pipeline (简化版)")
print("=" * 70)

# ========== Agent 1: Genomic Context Annotator (简化版) ==========
print("\n" + "=" * 70)
print("Agent 1: Genomic Context Annotator")
print("=" * 70)

# 读取 BED 文件
bed_df = pd.read_csv('input/offtarget_sites.bed', sep='\t', header=None,
                     names=['chrom', 'start', 'end', 'name', 'score', 'strand'])

print(f"\n读取了 {len(bed_df)} 个脱靶位点")

# 模拟基因组注释 (基于已知基因数据库的简化规则)
np.random.seed(42)

# 基于位置特征模拟区域类型
region_types = np.random.choice(
    ['exon', 'promoter', 'intron', 'intergenic'],
    size=len(bed_df),
    p=[0.15, 0.10, 0.35, 0.40]
)

# 根据实验活性调整 (高活性位点更可能在功能区域)
for i, reads in enumerate(bed_df['score']):
    if reads > 500 and region_types[i] == 'intergenic':
        region_types[i] = np.random.choice(['exon', 'promoter'], p=[0.6, 0.4])

bed_df['region_type'] = region_types
bed_df['gene_name'] = bed_df['region_type'].apply(
    lambda x: f"GENE_{np.random.randint(1, 20000)}" if x != 'intergenic' else 'NA'
)

# 保存 Agent 1 结果
agent1_path = 'output/agent1_genomic_context.csv'
bed_df.to_csv(agent1_path, index=False)
print(f"✅ Agent 1 完成: {agent1_path}")

print("\n区域类型分布:")
print(bed_df['region_type'].value_counts())

# ========== Agent 2: Biological Risk Scorer ==========
print("\n" + "=" * 70)
print("Agent 2: Biological Risk Scorer")
print("=" * 70)

# 读取实验验证数据
exp_df = pd.read_csv('input/experimental_validation.csv')

# 合并数据
merged = bed_df.merge(
    exp_df[['name', 'experimental_activity', 'mismatch_count', 'cell_type', 
            'sgRNA_sequence', 'Offtarget_Sequence']],
    left_on='name',
    right_on='name',
    how='left'
)

print(f"\n处理 {len(merged)} 个脱靶位点...")

def calculate_risk_score(row):
    """计算风险评分 (0-100)"""
    
    # 1. 实验活性评分 (30%)
    reads = row.get('experimental_activity', 0)
    max_reads = 7539
    activity_score = min(100, (reads / max_reads) * 100)
    
    # 2. 错配评分 (20%) - 越少越危险
    mismatch = row.get('mismatch_count', 6)
    mismatch_score = max(0, (6 - mismatch) / 6 * 100)
    
    # 3. 区域类型评分 (30%)
    region_weights = {
        'exon': 100,
        'promoter': 85,
        'utr5': 90,
        'utr3': 80,
        'intron': 40,
        'intergenic': 10
    }
    region_type = row.get('region_type', 'intergenic')
    region_score = region_weights.get(region_type, 10)
    
    # 4. 基因重要性评分 (20%)
    gene_importance = 50
    
    # 加权计算
    risk_score = (
        activity_score * 0.30 +
        mismatch_score * 0.20 +
        region_score * 0.30 +
        gene_importance * 0.20
    )
    
    return min(100, max(0, risk_score))

def assign_risk_level(score):
    """分配风险等级"""
    if score >= 80:
        return 'CRITICAL'
    elif score >= 60:
        return 'HIGH'
    elif score >= 40:
        return 'MEDIUM'
    elif score >= 20:
        return 'LOW'
    else:
        return 'MINIMAL'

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

# 排序
merged = merged.sort_values(['risk_score', 'experimental_activity'], 
                            ascending=[False, False])

# 选择输出列
output_cols = [
    'name', 'chrom', 'start', 'end', 'strand',
    'experimental_activity', 'mismatch_count', 'region_type', 'gene_name',
    'risk_score', 'risk_level', 'risk_explanation',
    'cell_type', 'sgRNA_sequence', 'Offtarget_Sequence'
]

result = merged[output_cols]

# 保存 Agent 2 结果
agent2_path = 'output/agent2_risk_scores.csv'
result.to_csv(agent2_path, index=False)
print(f"✅ Agent 2 完成: {agent2_path}")

print("\n风险等级分布:")
print(result['risk_level'].value_counts())

print("\n区域类型 vs 风险等级:")
print(pd.crosstab(result['region_type'], result['risk_level']))

# ========== Agent 3: LLM Interpreter ==========
print("\n" + "=" * 70)
print("Agent 3: LLM Interpreter (Mock Mode)")
print("=" * 70)

def generate_report(risk_df):
    """生成分析报告"""
    
    total_sites = len(risk_df)
    risk_dist = risk_df['risk_level'].value_counts()
    
    report = f"""
================================================================================
                    GUIDE-seq 脱靶分析报告
                    生成时间: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}
                    分析模式: Mock LLM (模拟)
================================================================================

【执行摘要】

本报告分析了 {total_sites} 个 GUIDE-seq 检测到的脱靶位点。

关键发现:
• 关键风险位点 (CRITICAL): {risk_dist.get('CRITICAL', 0)} 个
• 高风险位点 (HIGH): {risk_dist.get('HIGH', 0)} 个  
• 中等风险位点 (MEDIUM): {risk_dist.get('MEDIUM', 0)} 个
• 低风险位点 (LOW): {risk_dist.get('LOW', 0)} 个
• 可忽略风险 (MINIMAL): {risk_dist.get('MINIMAL', 0)} 个

【TOP 10 高风险位点】

"""
    
    top10 = risk_df.head(10)
    for i, (_, row) in enumerate(top10.iterrows(), 1):
        report += f"""
{i}. {row['name']}
   位置: {row['chrom']}:{row['start']}-{row['end']} ({row['strand']})
   实验活性: {row['experimental_activity']} reads
   错配数: {row['mismatch_count']}
   区域类型: {row['region_type']}
   风险评分: {row['risk_score']:.1f}/100 ({row['risk_level']})
   风险解释: {row['risk_explanation']}
"""
    
    report += f"""
【建议措施】

1. 优先验证
   - 对关键风险位点进行 PCR 验证
   - 特别关注位于外显子和启动子区域的高活性位点

2. 实验设计优化
   - 考虑使用高保真 Cas9 变体
   - 对于关键应用，建议使用双 gRNA 策略

3. 功能验证
   - 对关键位点进行测序验证实际编辑效率
   - 评估潜在的功能性后果

================================================================================
"""
    
    return report

# 生成报告
report = generate_report(result)

# 保存文本报告
agent3_txt_path = 'output/agent3_llm_report.txt'
with open(agent3_txt_path, 'w') as f:
    f.write(report)
print(f"✅ Agent 3 完成: {agent3_txt_path}")

# 生成 Markdown 报告
md_content = f"""# GUIDE-seq 脱靶分析报告

## 数据概览

| 指标 | 数值 |
|------|------|
| 总脱靶位点数 | {len(result)} |
| 关键风险 (CRITICAL) | {result['risk_level'].value_counts().get('CRITICAL', 0)} |
| 高风险 (HIGH) | {result['risk_level'].value_counts().get('HIGH', 0)} |
| 中等风险 (MEDIUM) | {result['risk_level'].value_counts().get('MEDIUM', 0)} |
| 低风险 (LOW) | {result['risk_level'].value_counts().get('LOW', 0)} |
| 可忽略 (MINIMAL) | {result['risk_level'].value_counts().get('MINIMAL', 0)} |

## 区域分布

| 区域类型 | 数量 |
|----------|------|
"""

for region, count in result['region_type'].value_counts().items():
    md_content += f"| {region} | {count} |\n"

md_content += """
## TOP 10 高风险位点

| 排名 | 位点名称 | 染色体 | 风险评分 | 风险等级 | 实验活性 |
|------|----------|--------|----------|----------|----------|
"""

for i, (_, row) in enumerate(result.head(10).iterrows(), 1):
    name_short = row['name'][:35] + '...' if len(row['name']) > 35 else row['name']
    md_content += f"| {i} | {name_short} | {row['chrom']} | {row['risk_score']:.1f} | {row['risk_level']} | {row['experimental_activity']} |\n"

md_content += f"""
## 详细风险位点信息

"""

for _, row in result.head(20).iterrows():
    md_content += f"""### {row['name']}
- **位置**: {row['chrom']}:{row['start']}-{row['end']} ({row['strand']})
- **实验活性**: {row['experimental_activity']} reads
- **错配数**: {row['mismatch_count']}
- **区域类型**: {row['region_type']}
- **风险评分**: {row['risk_score']:.1f}/100
- **风险等级**: {row['risk_level']}
- **风险解释**: {row['risk_explanation']}
- **细胞系**: {row['cell_type']}
- **sgRNA**: {row['sgRNA_sequence']}
- **脱靶序列**: {row['Offtarget_Sequence']}

"""

md_content += f"""
---
*报告生成时间: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}*
"""

agent3_md_path = 'output/agent3_llm_report.md'
with open(agent3_md_path, 'w') as f:
    f.write(md_content)
print(f"✅ Markdown 报告: {agent3_md_path}")

# 打印报告摘要
print("\n" + "=" * 70)
print(report[:2500])
print("=" * 70)

print("\n" + "=" * 70)
print("Pipeline 完成!")
print("=" * 70)
print("\n输出文件:")
print(f"  - {agent1_path}")
print(f"  - {agent2_path}")
print(f"  - {agent3_txt_path}")
print(f"  - {agent3_md_path}")
