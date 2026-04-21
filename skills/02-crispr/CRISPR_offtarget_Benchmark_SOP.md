# CRISPR Off-target Benchmark SOP

## 概述
本 SOP 用于验证 OffTarget Oracle 模型在 GUIDE-seq/CIRCLE-seq/SITE-seq 数据集上的表现。

## 已完成：GUIDE-seq 流程

### 步骤 1：数据准备
- 已知答案数据集：GUIDE-seq Reads（实验验证的切割活性）
- 模型输出：OffTarget Oracle 风险评分

### 步骤 2：格式转换
- 转换为 BED 文件格式
- 准备验证文件

### 步骤 3：运行测试
- 先测试 VEGFA_Site1
- 扩展到全部 13 个 sgRNA

### 步骤 4：相关性验证
- 统计方法：Spearman correlation
- 输出：相关系数 + p-value

### 步骤 5：结果修复
- 修复前：32 个位点全是 Low risk
- 修复后：19 个 Medium risk + 13 个 Low risk

## 关键结果

| Metric | Value |
|--------|-------|
| Sample size | 22 off-target sites |
| Spearman correlation | 0.6336 |
| p-value | 0.0015 |
| True positives | 3 |
| False positives | 0 |
| False negatives | 0 |

## 待完成：CIRCLE-seq 和 SITE-seq

- 复用相同流程框架
- 调整输入数据格式
- 分别验证模型表现

## 常见问题

### Q: 为什么全是 Low risk？
A: 需要检查格式转换步骤，确保 BED 文件格式正确。

### Q: GTF 文件需要排序吗？
A: 需要，使用 `bedtools sort` 命令。:wq 
