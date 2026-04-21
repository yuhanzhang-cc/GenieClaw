"""
创建包含肿瘤通路的测试数据集
用于 Virtual Lab Director Phase 3 测试
"""

import scanpy as sc
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

np.random.seed(42)

# 创建数据
n_cells = 500
n_genes = 2000

# 细胞类型分配
cell_types = np.random.choice(['Tumor', 'T_cell', 'B_cell', 'Macrophage'], n_cells, p=[0.4, 0.2, 0.2, 0.2])

# 基础表达矩阵
X = csr_matrix(np.random.poisson(1, (n_cells, n_genes)).astype(np.float32))

# 基因名称
gene_names = [f'Gene_{i}' for i in range(n_genes)]

# 定义肿瘤增殖相关基因（关键驱动基因）
tumor_proliferation_genes = {
    'MYC': {'high_in': 'Tumor', 'mean_expr': 25, 'effect': 'strong'},
    'PCNA': {'high_in': 'Tumor', 'mean_expr': 20, 'effect': 'strong'},
    'MKI67': {'high_in': 'Tumor', 'mean_expr': 18, 'effect': 'strong'},
    'CCND1': {'high_in': 'Tumor', 'mean_expr': 15, 'effect': 'medium'},
    'CDK4': {'high_in': 'Tumor', 'mean_expr': 12, 'effect': 'medium'},
    'E2F1': {'high_in': 'Tumor', 'mean_expr': 14, 'effect': 'medium'},
    'FOXM1': {'high_in': 'Tumor', 'mean_expr': 16, 'effect': 'strong'},
    'PLK1': {'high_in': 'Tumor', 'mean_expr': 13, 'effect': 'medium'},
    'AURKB': {'high_in': 'Tumor', 'mean_expr': 11, 'effect': 'medium'},
    'BCL2': {'high_in': 'Tumor', 'mean_expr': 10, 'effect': 'weak'},
}

# 定义免疫相关基因
immune_genes = {
    'CD3D': {'high_in': 'T_cell', 'mean_expr': 20},
    'CD3E': {'high_in': 'T_cell', 'mean_expr': 18},
    'CD8A': {'high_in': 'T_cell', 'mean_expr': 15},
    'CD79A': {'high_in': 'B_cell', 'mean_expr': 19},
    'CD79B': {'high_in': 'B_cell', 'mean_expr': 17},
    'MS4A1': {'high_in': 'B_cell', 'mean_expr': 16},
    'CD14': {'high_in': 'Macrophage', 'mean_expr': 18},
    'LYZ': {'high_in': 'Macrophage', 'mean_expr': 16},
}

# 替换基因名称并添加表达
for gene, info in tumor_proliferation_genes.items():
    # 找一个随机位置
    idx = np.random.randint(0, n_genes)
    gene_names[idx] = gene
    
    # 在肿瘤细胞中高表达
    tumor_cells = np.where(cell_types == 'Tumor')[0]
    X[tumor_cells, idx] = np.random.poisson(info['mean_expr'], size=len(tumor_cells))
    
    # 在其他细胞中低表达
    other_cells = np.where(cell_types != 'Tumor')[0]
    X[other_cells, idx] = np.random.poisson(2, size=len(other_cells))

for gene, info in immune_genes.items():
    idx = np.random.randint(0, n_genes)
    while gene_names[idx] in tumor_proliferation_genes:  # 避免重复
        idx = np.random.randint(0, n_genes)
    gene_names[idx] = gene
    
    target_cells = np.where(cell_types == info['high_in'])[0]
    X[target_cells, idx] = np.random.poisson(info['mean_expr'], size=len(target_cells))

# 创建 AnnData
adata = sc.AnnData(X=X)
adata.obs_names = [f'Cell_{i}' for i in range(n_cells)]
adata.var_names = gene_names
adata.obs['cell_type'] = cell_types
adata.obs['condition'] = 'control'  # 用于 scGen

# 保存
output_path = '/home/cxsy2/.openclaw/workspace/data/tumor_microenv.h5ad'
adata.write_h5ad(output_path)

print(f"✅ 肿瘤微环境数据集已创建: {output_path}")
print(f"   维度: {adata.n_obs} 细胞 × {adata.n_vars} 基因")
print(f"\n细胞类型分布:")
print(adata.obs['cell_type'].value_counts())
print(f"\n肿瘤增殖基因:")
for gene in tumor_proliferation_genes.keys():
    if gene in adata.var_names:
        expr = adata[:, gene].X.toarray().flatten()
        tumor_expr = expr[adata.obs['cell_type'] == 'Tumor'].mean()
        print(f"   {gene}: 肿瘤细胞平均表达 = {tumor_expr:.2f}")
