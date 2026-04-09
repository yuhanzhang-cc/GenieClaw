#!/usr/bin/env python3
"""
Agent 3: LLM Interpreter (Mock Mode)
生成自然语言报告 - 模拟模式，避免 API 费用
"""

import pandas as pd
import os
from datetime import datetime

def generate_mock_llm_summary(risk_df):
    """生成模拟的 LLM 分析报告"""
    
    total_sites = len(risk_df)
    critical_count = len(risk_df[risk_df['risk_level'] == 'CRITICAL'])
    high_count = len(risk_df[risk_df['risk_level'] == 'HIGH'])
    medium_count = len(risk_df[risk_df['risk_level'] == 'MEDIUM'])
    
    # 按靶点分组统计
    target_summary = risk_df.groupby('sgRNA_sequence').agg({
        'risk_score': 'mean',
        'experimental_activity': 'sum',
        'risk_level': lambda x: (x == 'CRITICAL').sum()
    }).round(2)
    target_summary.columns = ['avg_risk_score', 'total_reads', 'critical_count']
    target_summary = target_summary.sort_values('avg_risk_score', ascending=False)
    
    # 区域分布
    region_dist = risk_df['region_type'].value_counts()
    
    # 高活性位点
    high_activity = risk_df[risk_df['experimental_activity'] >= 500]
    
    report = f"""
================================================================================
                    GUIDE-seq 脱靶分析报告
                    生成时间: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}
                    分析模式: Mock LLM (模拟)
================================================================================

【执行摘要】

本报告分析了 {total_sites} 个 GUIDE-seq 检测到的脱靶位点。基于实验活性、
基因组位置和错配数，我们评估了每个位点的生物学风险。

关键发现:
• 关键风险位点 (CRITICAL): {critical_count} 个
• 高风险位点 (HIGH): {high_count} 个  
• 中等风险位点 (MEDIUM): {medium_count} 个
• 需要优先验证的位点: {critical_count + high_count} 个

【详细分析】

1. 实验活性分布
   - 最高活性位点: {risk_df.iloc[0]['name']} ({risk_df.iloc[0]['experimental_activity']} reads)
   - 高活性位点 (≥500 reads): {len(high_activity)} 个
   - 平均活性: {risk_df['experimental_activity'].mean():.1f} reads

2. 基因组区域分布
{region_dist.to_string()}

3. 风险评分最高的靶点 sgRNA:
"""
    
    for i, (seq, row) in enumerate(target_summary.head(5).iterrows(), 1):
        report += f"   {i}. {seq[:20]}... (平均风险: {row['avg_risk_score']:.1f}, 关键位点数: {int(row['critical_count'])})\n"
    
    report += f"""
4. 关键风险位点详情

以下位点需要立即关注:

"""
    
    critical_sites = risk_df[risk_df['risk_level'].isin(['CRITICAL', 'HIGH'])].head(10)
    for idx, row in critical_sites.iterrows():
        report += f"""
【{row['risk_level']}】{row['name']}
   位置: {row['chrom']}:{row['start']}-{row['end']} ({row['strand']})
   实验活性: {row['experimental_activity']} reads
   错配数: {row['mismatch_count']}
   区域类型: {row['region_type']}
   风险评分: {row['risk_score']:.1f}/100
   风险解释: {row['risk_explanation']}
   细胞系: {row['cell_type']}
   序列: {row['Offtarget_Sequence']}
"""
    
    report += f"""
【建议措施】

基于以上分析，我们建议:

1. 优先验证
   - 对 {critical_count} 个关键风险位点进行 PCR 验证
   - 特别关注位于外显子和启动子区域的高活性位点

2. 实验设计优化
   - 考虑使用高保真 Cas9 变体 (如 SpCas9-HF1, eSpCas9)
   - 对于关键应用，建议使用双 gRNA 策略

3. 功能验证
   - 对关键位点进行测序验证实际编辑效率
   - 评估潜在的功能性后果 (如基因敲除、调控元件破坏)

4. 替代方案
   - 如果风险过高，考虑重新设计 gRNA
   - 优先选择特异性更高的靶点

【技术说明】

本分析使用以下权重计算风险评分:
- 实验活性 (GUIDE-Seq Reads): 30%
- 错配数: 20%  
- 基因组区域类型: 30%
- 基因重要性: 20%

风险等级定义:
- CRITICAL (≥80): 高活性 + 关键区域，极可能造成功能性损伤
- HIGH (60-79): 需要关注的高风险位点
- MEDIUM (40-59): 中等风险，建议验证
- LOW (20-39): 低风险
- MINIMAL (<20): 风险可忽略

================================================================================
报告结束
================================================================================
"""
    
    return report

def run_agent3(risk_scores_path, output_dir):
    """运行 Agent 3"""
    
    print("=" * 60)
    print("Agent 3: LLM Interpreter (Mock Mode)")
    print("=" * 60)
    
    # 读取风险评分数据
    risk_df = pd.read_csv(risk_scores_path)
    
    print(f"\n为 {len(risk_df)} 个脱靶位点生成报告...")
    
    # 生成报告
    report = generate_mock_llm_summary(risk_df)
    
    # 保存报告
    report_path = os.path.join(output_dir, 'agent3_llm_report.txt')
    with open(report_path, 'w') as f:
        f.write(report)
    
    print(f"\n✅ Agent 3 完成: {report_path}")
    
    # 同时生成简洁的 Markdown 报告
    md_report = generate_markdown_summary(risk_df)
    md_path = os.path.join(output_dir, 'agent3_llm_report.md')
    with open(md_path, 'w') as f:
        f.write(md_report)
    print(f"✅ Markdown 报告: {md_path}")
    
    # 打印报告摘要
    print("\n" + "=" * 60)
    print(report[:2000] + "...")
    print("=" * 60)
    
    return report

def generate_markdown_summary(risk_df):
    """生成 Markdown 格式的简洁报告"""
    
    total = len(risk_df)
    risk_dist = risk_df['risk_level'].value_counts()
    region_dist = risk_df['region_type'].value_counts()
    
    md = f"""# GUIDE-seq 脱靶分析报告

## 数据概览

| 指标 | 数值 |
|------|------|
| 总脱靶位点数 | {total} |
| 关键风险 (CRITICAL) | {risk_dist.get('CRITICAL', 0)} |
| 高风险 (HIGH) | {risk_dist.get('HIGH', 0)} |
| 中等风险 (MEDIUM) | {risk_dist.get('MEDIUM', 0)} |
| 低风险 (LOW) | {risk_dist.get('LOW', 0)} |

## 区域分布

| 区域类型 | 数量 |
|----------|------|
"""
    
    for region, count in region_dist.items():
        md += f"| {region} | {count} |\n"
    
    md += f"""
## TOP 10 高风险位点

| 排名 | 位点名称 | 染色体 | 风险评分 | 风险等级 | 实验活性 |
|------|----------|--------|----------|----------|----------|
"""
    
    for i, (_, row) in enumerate(risk_df.head(10).iterrows(), 1):
        md += f"| {i} | {row['name'][:30]}... | {row['chrom']} | {row['risk_score']:.1f} | {row['risk_level']} | {row['experimental_activity']} |\n"
    
    md += """
## 建议

1. **优先验证**: 对关键风险和高风险位点进行实验验证
2. **优化设计**: 考虑使用高保真 Cas9 变体
3. **功能评估**: 评估潜在的功能性后果

---
*报告生成时间: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}*
"""
    
    return md

if __name__ == '__main__':
    import sys
    from datetime import datetime
    
    output_dir = 'output'
    os.makedirs(output_dir, exist_ok=True)
    
    risk_path = os.path.join(output_dir, 'agent2_risk_scores.csv')
    
    if not os.path.exists(risk_path):
        print(f"Error: {risk_path} not found. Run Agent 2 first.")
        sys.exit(1)
    
    report = run_agent3(risk_path, output_dir)
