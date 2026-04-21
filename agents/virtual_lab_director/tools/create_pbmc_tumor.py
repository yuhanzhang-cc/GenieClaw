"""
将 PBMC 数据转换为模拟肿瘤数据集
用于 Virtual Lab Director 测试
"""

import scanpy as sc
import numpy as np
import pandas as pd

# 读取 PBMC 数据
adata = sc.read_h5ad('/home/cxsy2/.openclaw/workspace/data/pbmc3k_raw.h5ad')
print(f"原始数据: {adata.n_obs} 细胞 × {adata.n_vars} 基因")

# 基础预处理
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000)
adata = adata[:, adata.var['highly_variable']].copy()

print(f"预处理后: {adata.n_obs} 细胞 × {adata.n_vars} 基因")

# 聚类识别细胞类型
sc.pp.scale(adata)
sc.tl.pca(adata, n_comps=30)
sc.pp.neighbors(adata, n_neighbors=10)
sc.tl.leiden(adata, resolution=0.5)
sc.tl.umap(adata)

# 基于 marker 基因注释细胞类型
marker_genes = {
    'CD4 T': ['IL7R', 'CD4'],
    'CD8 T': ['CD8A', 'CD8B'],
    'B cell': ['CD79A', 'CD79B', 'MS4A1'],
    'Monocyte': ['CD14', 'LYZ'],
    'NK': ['GNLY', 'NKG7'],
}

# 简单的细胞类型分配
cell_types = []
for cell in adata.obs['leiden']:
    ct = f"Cluster_{cell}"
    cell_types.append(ct)

adata.obs['cell_type'] = cell_types

# 模拟肿瘤微环境：
# 1. 将部分细胞标记为 "Tumor"
# 2. 添加肿瘤增殖基因的高表达

# 随机选择 30% 细胞作为 "肿瘤细胞"
np.random.seed(42)
n_tumor = int(adata.n_obs * 0.3)
tumor_indices = np.random.choice(adata.n_obs, n_tumor, replace=False)

# 更新细胞类型
new_cell_types = adata.obs['cell_type'].copy()
for idx in tumor_indices:
    new_cell_types.iloc[idx] = 'Tumor'
adata.obs['cell_type'] = new_cell_types

print(f"\n细胞类型分布:")
print(adata.obs['cell_type'].value_counts())

# 添加肿瘤增殖基因的高表达（如果基因存在）
tumor_genes = ['MYC', 'PCNA', 'MKI67', 'CCND1', 'CDK4', 'E2F1', 'FOXM1', 'PLK1', 'AURKB']

# 检查哪些基因存在于数据中
available_tumor_genes = [g for g in tumor_genes if g in adata.var_names]
print(f"\n数据集中存在的肿瘤基因: {available_tumor_genes}")

# 对于不存在的基因，我们随机选择一些高变基因作为"替代"
missing_genes = [g for g in tumor_genes if g not in adata.var_names]
if missing_genes:
    print(f"缺失的肿瘤基因: {missing_genes}")
    # 随机选择高变基因作为替代
    hvg = adata.var_names[adata.var['highly_variable']].tolist()
    np.random.seed(42)
    replacement_genes = np.random.choice(hvg, len(missing_genes), replace=False)
    
    # 重命名这些基因
    var_names_list = list(adata.var_names)
    for old_name, new_name in zip(replacement_genes, missing_genes):
        idx = var_names_list.index(old_name)
        var_names_list[idx] = new_name
        print(f"  将 {old_name} 重命名为 {new_name}")
    adata.var.index = var_names_list

# 在肿瘤细胞中高表达这些基因
for gene in tumor_genes:
    if gene in adata.var_names:
        # 获取当前表达
        current_expr = adata[:, gene].X.toarray().flatten()
        
        # 在肿瘤细胞中增加表达
        tumor_mask = adata.obs['cell_type'] == 'Tumor'
        new_expr = current_expr.copy()
        new_expr[tumor_mask] = np.random.poisson(20, size=tumor_mask.sum())
        
        # 更新表达矩阵
        import scipy.sparse as sp
        if hasattr(adata.X, 'toarray'):
            X = adata.X.toarray()
        else:
            X = adata.X.copy()
        gene_idx = list(adata.var_names).index(gene)
        X[:, gene_idx] = new_expr
        adata.X = sp.csr_matrix(X)

# 保存
output_path = '/home/cxsy2/.openclaw/workspace/data/pbmc_tumor_simulated.h5ad'
adata.write_h5ad(output_path)

print(f"\n✅ 模拟肿瘤数据集已创建: {output_path}")
print(f"   维度: {adata.n_obs} 细胞 × {adata.n_vars} 基因")

# 验证肿瘤基因表达
print(f"\n肿瘤基因在肿瘤细胞中的平均表达:")
for gene in tumor_genes[:5]:
    if gene in adata.var_names:
        tumor_expr = adata[adata.obs['cell_type'] == 'Tumor', gene].X.toarray().mean()
        normal_expr = adata[adata.obs['cell_type'] != 'Tumor', gene].X.toarray().mean()
        print(f"   {gene}: 肿瘤细胞={tumor_expr:.2f}, 其他={normal_expr:.2f}")
