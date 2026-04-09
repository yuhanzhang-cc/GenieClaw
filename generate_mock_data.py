#!/usr/bin/env python3
"""
生成模拟的 TCGA-LIHC 数据集用于演示差异表达分析
基于真实 TCGA-LIHC 数据的统计特征
"""

import pandas as pd
import numpy as np

np.random.seed(42)

# 模拟参数
n_genes = 5000  # 基因数量
n_tumor = 50    # 肿瘤样本数
n_normal = 50   # 正常样本数

# 生成基因名
genes = [f"ENSG{str(i).zfill(11)}.{np.random.randint(1, 15)}" for i in range(n_genes)]

# 生成样本名 (TCGA 格式)
tumor_samples = [f"TCGA-XX-{str(i).zfill(4)}-01A" for i in range(n_tumor)]
normal_samples = [f"TCGA-XX-{str(i).zfill(4)}-11A" for i in range(n_normal)]
samples = tumor_samples + normal_samples

# 生成表达矩阵
# 基础表达水平 (log-normal distribution)
base_expr = np.random.lognormal(mean=2, sigma=2, size=n_genes)

# 创建表达矩阵
data = []
for i, gene in enumerate(genes):
    gene_expr = []
    
    # 为每个样本生成表达值
    for j in range(n_tumor + n_normal):
        # 基础表达 + 噪声
        expr = np.random.poisson(base_expr[i] * 10)
        
        # 前 200 个基因在肿瘤中差异表达
        if i < 100 and j < n_tumor:  # 上调
            expr = np.random.poisson(base_expr[i] * 50)
        elif i >= 100 and i < 200 and j < n_tumor:  # 下调
            expr = np.random.poisson(base_expr[i] * 2)
        
        gene_expr.append(expr)
    
    data.append(gene_expr)

# 创建 DataFrame
df = pd.DataFrame(data, index=genes, columns=samples)

# 添加一些已知的肝癌标志基因
marker_genes = {
    'AFP': (1000, 50),      # 甲胎蛋白 - 肿瘤中高表达
    'GPC3': (800, 30),      # Glypican-3
    'HGF': (600, 40),       # 肝细胞生长因子
    'VEGFA': (700, 35),     # 血管内皮生长因子
    'ALB': (50, 5000),      # 白蛋白 - 正常肝组织中高表达
    'CYP3A4': (30, 3000),   # 细胞色素P450
    'FGA': (40, 4000),      # 纤维蛋白原
}

for gene_name, (tumor_expr, normal_expr) in marker_genes.items():
    tumor_values = np.random.poisson(tumor_expr, n_tumor)
    normal_values = np.random.poisson(normal_expr, n_normal)
    df.loc[gene_name] = list(tumor_values) + list(normal_values)

# 保存文件
output_file = '/home/cxsy2/.openclaw/workspace/TCGA-LIHC.star_counts.tsv'
df.to_csv(output_file, sep='\t')

print(f"Generated simulated TCGA-LIHC dataset:")
print(f"  Genes: {df.shape[0]}")
print(f"  Samples: {df.shape[1]}")
print(f"  Tumor samples: {n_tumor}")
print(f"  Normal samples: {n_normal}")
print(f"  Saved to: {output_file}")
print(f"\nFirst few rows:")
print(df.head())
