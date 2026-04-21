"""
创建测试数据集
用于 Virtual Lab Director 的测试
"""

import scanpy as sc
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

# 设置随机种子
np.random.seed(42)

# 创建模拟数据
n_cells = 500
n_genes = 2000

# 细胞类型
cell_types = np.random.choice(['T_cell', 'B_cell', 'Monocyte', 'NK_cell'], n_cells)

# 创建表达矩阵（稀疏）
X = csr_matrix(np.random.poisson(2, (n_cells, n_genes)).astype(np.float32))

# 添加一些高表达基因（模拟 marker genes）
marker_genes = {
    'T_cell': ['CD3D', 'CD3E', 'TRAC'],
    'B_cell': ['CD79A', 'CD79B', 'MS4A1'],
    'Monocyte': ['CD14', 'LYZ', 'S100A9'],
    'NK_cell': ['NKG7', 'GNLY', 'KLRD1']
}

# 基因名称
gene_names = [f'Gene_{i}' for i in range(n_genes)]
# 替换部分为真实 marker gene 名称
for cell_type, markers in marker_genes.items():
    for marker in markers:
        if marker not in gene_names:
            idx = np.random.randint(0, n_genes)
            gene_names[idx] = marker

# 为不同细胞类型增加 marker gene 表达
for i, cell_type in enumerate(cell_types):
    if cell_type in marker_genes:
        for marker in marker_genes[cell_type]:
            if marker in gene_names:
                idx = gene_names.index(marker)
                X[i, idx] = np.random.poisson(20)  # 高表达

# 添加肿瘤相关基因（用于虚拟敲除测试）
tumor_genes = ['MYC', 'KRAS', 'EGFR', 'TP53', 'BCL2']
for gene in tumor_genes:
    if gene not in gene_names:
        idx = np.random.randint(0, n_genes)
        gene_names[idx] = gene
    idx = gene_names.index(gene)
    # 随机在部分细胞中高表达
    high_expr_cells = np.random.choice(n_cells, size=n_cells//3, replace=False)
    X[high_expr_cells, idx] = np.random.poisson(15, size=len(high_expr_cells))

# 创建 AnnData
adata = sc.AnnData(X=X)
adata.obs_names = [f'Cell_{i}' for i in range(n_cells)]
adata.var_names = gene_names
adata.obs['cell_type'] = cell_types
adata.obs['sample'] = 'test_sample'

# 保存
output_path = '/home/cxsy2/.openclaw/workspace/data/test_pbmc.h5ad'
adata.write_h5ad(output_path)

print(f"✅ 测试数据集已创建: {output_path}")
print(f"   维度: {adata.n_obs} 细胞 × {adata.n_vars} 基因")
print(f"   细胞类型: {adata.obs['cell_type'].value_counts().to_dict()}")
print(f"\n包含的肿瘤相关基因: {tumor_genes}")
print(f"包含的 marker genes: {sum(marker_genes.values(), [])}")
