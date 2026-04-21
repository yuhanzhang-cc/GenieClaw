"""
创建真实的肺癌单细胞模拟数据集
基于已知的肺癌 marker 基因和细胞类型
"""

import scanpy as sc
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

np.random.seed(42)

# 创建数据
n_cells = 3000
n_genes = 3000

print("🧬 创建肺癌单细胞模拟数据集...")

# 定义细胞类型（肺癌微环境）
cell_types_list = ['Tumor_Epithelial', 'T_Cell', 'B_Cell', 'Macrophage', 'Fibroblast', 'Endothelial']
cell_type_probs = [0.35, 0.20, 0.10, 0.15, 0.15, 0.05]  # 肿瘤细胞占 35%

cell_types = np.random.choice(cell_types_list, n_cells, p=cell_type_probs)

# 基础表达矩阵（稀疏）
X = csr_matrix(np.random.poisson(1, (n_cells, n_genes)).astype(np.float32))

# 基因名称
gene_names = [f'Gene_{i}' for i in range(n_genes)]

# 定义肺癌相关的 marker 基因
MARKER_GENES = {
    # 肿瘤细胞 marker
    'Tumor_Epithelial': ['EPCAM', 'KRT5', 'KRT6A', 'SOX2', 'TP63', 'EGFR', 'MET'],
    # T 细胞 marker
    'T_Cell': ['CD3D', 'CD3E', 'CD4', 'CD8A', 'FOXP3', 'PDCD1', 'CTLA4'],
    # B 细胞 marker
    'B_Cell': ['CD79A', 'CD79B', 'MS4A1', 'CD19', 'MZB1'],
    # 巨噬细胞 marker
    'Macrophage': ['CD14', 'LYZ', 'CD68', 'CSF1R', 'MARCO'],
    # 成纤维细胞 marker
    'Fibroblast': ['COL1A1', 'COL1A2', 'ACTA2', 'PDGFRA', 'FAP'],
    # 内皮细胞 marker
    'Endothelial': ['PECAM1', 'VWF', 'CDH5', 'KDR', 'ENG'],
}

# 肿瘤增殖相关基因（用于虚拟敲除测试）
TUMOR_PROLIFERATION_GENES = {
    'MYC': {'mean_expr': 25, 'effect': 'strong'},
    'PCNA': {'mean_expr': 22, 'effect': 'strong'},
    'MKI67': {'mean_expr': 20, 'effect': 'strong'},
    'CCND1': {'mean_expr': 18, 'effect': 'medium'},
    'CDK4': {'mean_expr': 15, 'effect': 'medium'},
    'CDK6': {'mean_expr': 14, 'effect': 'medium'},
    'E2F1': {'mean_expr': 16, 'effect': 'medium'},
    'FOXM1': {'mean_expr': 19, 'effect': 'strong'},
    'PLK1': {'mean_expr': 17, 'effect': 'medium'},
    'AURKB': {'mean_expr': 15, 'effect': 'medium'},
    'BCL2': {'mean_expr': 12, 'effect': 'weak'},
    'EGFR': {'mean_expr': 20, 'effect': 'strong'},  # 肺癌驱动基因
    'KRAS': {'mean_expr': 18, 'effect': 'strong'},  # 肺癌驱动基因
}

# 为 marker 基因分配位置
used_indices = set()

for cell_type, markers in MARKER_GENES.items():
    for gene in markers:
        # 找一个未使用的随机位置
        while True:
            idx = np.random.randint(0, n_genes)
            if idx not in used_indices:
                used_indices.add(idx)
                gene_names[idx] = gene
                break
        
        # 在该细胞类型中高表达
        target_cells = np.where(cell_types == cell_type)[0]
        X[target_cells, idx] = np.random.poisson(15, size=len(target_cells))

# 为肿瘤增殖基因分配位置
for gene, info in TUMOR_PROLIFERATION_GENES.items():
    if gene not in gene_names:
        while True:
            idx = np.random.randint(0, n_genes)
            if idx not in used_indices:
                used_indices.add(idx)
                gene_names[idx] = gene
                break
    else:
        idx = gene_names.index(gene)
    
    # 在肿瘤细胞中高表达
    tumor_cells = np.where(cell_types == 'Tumor_Epithelial')[0]
    X[tumor_cells, idx] = np.random.poisson(info['mean_expr'], size=len(tumor_cells))
    
    # 在其他细胞中低表达
    other_cells = np.where(cell_types != 'Tumor_Epithelial')[0]
    X[other_cells, idx] = np.random.poisson(2, size=len(other_cells))

# 创建 AnnData
adata = sc.AnnData(X=X)
adata.obs_names = [f'Cell_{i}' for i in range(n_cells)]
adata.var_names = gene_names
adata.obs['cell_type'] = cell_types
adata.obs['condition'] = 'control'

# 添加一些模拟的样本信息
adata.obs['sample'] = np.random.choice(['Patient_1', 'Patient_2', 'Patient_3'], n_cells)
adata.obs['batch'] = np.random.choice(['Batch_1', 'Batch_2'], n_cells)

# 保存
output_path = '/home/cxsy2/.openclaw/workspace/data/lung_cancer_simulated.h5ad'
adata.write_h5ad(output_path)

print(f"✅ 肺癌模拟数据集已创建: {output_path}")
print(f"   维度: {adata.n_obs} 细胞 × {adata.n_vars} 基因")
print()
print("细胞类型分布:")
print(adata.obs['cell_type'].value_counts())
print()
print("肿瘤增殖基因在肿瘤细胞中的表达:")
for gene in list(TUMOR_PROLIFERATION_GENES.keys())[:5]:
    if gene in adata.var_names:
        tumor_expr = adata[adata.obs['cell_type'] == 'Tumor_Epithelial', gene].X.toarray().mean()
        other_expr = adata[adata.obs['cell_type'] != 'Tumor_Epithelial', gene].X.toarray().mean()
        print(f"   {gene}: 肿瘤细胞={tumor_expr:.1f}, 其他={other_expr:.1f}")
