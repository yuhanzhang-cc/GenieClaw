"""
基于真实 PBMC 数据创建高质量的肺癌模拟数据集
使用已知的肺癌基因表达特征
"""

import scanpy as sc
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

np.random.seed(42)

print("🧬 创建基于真实数据的高质量肺癌模拟数据集...")

# 下载真实的 PBMC 数据作为基础
print("📥 下载基础 PBMC 数据...")
adata = sc.datasets.pbmc3k_processed()
print(f"   基础数据: {adata.n_obs} 细胞 × {adata.n_vars} 基因")

# 定义肺癌细胞类型和比例
# 将部分细胞重新标记为肺癌相关细胞类型
cell_type_mapping = {
    'CD4 T cells': 'T_Cell',
    'CD8 T cells': 'T_Cell', 
    'B cells': 'B_Cell',
    'CD14+ Monocytes': 'Macrophage',
    'FCGR3A+ Monocytes': 'Macrophage',
    'NK cells': 'NK_Cell',
    'Dendritic cells': 'Dendritic',
    'Megakaryocytes': 'Megakaryocyte'
}

# 创建新的细胞类型标签
new_cell_types = []
tumor_indices = []

for i, (idx, row) in enumerate(adata.obs.iterrows()):
    old_type = row['louvain']
    if old_type in cell_type_mapping:
        new_type = cell_type_mapping[old_type]
    else:
        new_type = old_type
    
    # 随机将 30% 的细胞转换为肿瘤细胞
    if np.random.random() < 0.3:
        new_type = 'Tumor_Epithelial'
        tumor_indices.append(i)
    
    new_cell_types.append(new_type)

adata.obs['cell_type'] = new_cell_types

print(f"   细胞类型分布:")
print(adata.obs['cell_type'].value_counts())

# 定义肺癌的关键基因及其表达特征
# 基于文献的肺癌 marker 基因
LUNG_CANCER_MARKERS = {
    # 肿瘤细胞特异性高表达
    'Tumor_Epithelial': {
        'EPCAM': 25,      # 上皮细胞标志
        'KRT5': 20,       # 基底细胞标志
        'KRT6A': 18,      # 基底细胞标志
        'SOX2': 22,       # 干细胞标志
        'TP63': 19,       # 基底细胞标志
    },
    # 肿瘤增殖相关基因（在肿瘤细胞中高表达）
    'Proliferation': {
        'MYC': 30,        # 关键癌基因
        'PCNA': 25,       # 增殖标志
        'MKI67': 23,      # 增殖标志
        'CCND1': 20,      # 细胞周期
        'CDK4': 18,       # 细胞周期
        'CDK6': 17,       # 细胞周期
        'E2F1': 19,       # 转录因子
        'FOXM1': 21,      # 转录因子
        'PLK1': 16,       # 有丝分裂
        'AURKB': 15,      # 有丝分裂
    },
    # 肺癌驱动基因
    'Drivers': {
        'EGFR': 24,       # 常见突变
        'KRAS': 22,       # 常见突变
        'MET': 18,        # 可靶向
        'BRAF': 15,       # 可靶向
        'PIK3CA': 14,     # 信号通路
    },
    # 免疫检查点（在T细胞中表达）
    'Immune_Checkpoints': {
        'PDCD1': 12,      # PD-1
        'CD274': 8,       # PD-L1 (在肿瘤细胞中)
        'CTLA4': 10,      # CTLA-4
        'LAG3': 9,        # LAG-3
        'TIGIT': 8,       # TIGIT
    }
}

# 为每个基因类别添加表达
all_genes_to_add = {}
for category, genes in LUNG_CANCER_MARKERS.items():
    all_genes_to_add.update(genes)

# 检查哪些基因已存在，哪些需要添加
existing_genes = set(adata.var_names)
genes_to_simulate = {}

for gene, expr_level in all_genes_to_add.items():
    if gene in existing_genes:
        # 基因存在，修改其表达
        genes_to_simulate[gene] = expr_level
    else:
        # 基因不存在，需要添加（这里我们随机选择一个现有基因重命名）
        # 实际应用中应该添加新基因，但为了简化，我们跳过
        pass

print(f"\n🧪 模拟 {len(genes_to_simulate)} 个肺癌相关基因的表达...")

# 修改基因表达
for gene, expr_level in genes_to_simulate.items():
    if gene in adata.var_names:
        gene_idx = list(adata.var_names).index(gene)
        
        # 获取当前表达
        current_expr = adata[:, gene].X.toarray().flatten()
        
        # 根据细胞类型设置不同的表达水平
        new_expr = current_expr.copy()
        
        # 在肿瘤细胞中高表达
        tumor_mask = adata.obs['cell_type'] == 'Tumor_Epithelial'
        new_expr[tumor_mask] = np.random.poisson(expr_level, size=tumor_mask.sum())
        
        # 在其他细胞中低表达（基础水平）
        new_expr[~tumor_mask] = np.random.poisson(2, size=(~tumor_mask).sum())
        
        # 更新表达矩阵
        if hasattr(adata.X, 'toarray'):
            X_dense = adata.X.toarray()
            X_dense[:, gene_idx] = new_expr
            adata.X = csr_matrix(X_dense)
        else:
            adata.X[:, gene_idx] = new_expr

# 添加样本信息
adata.obs['sample'] = np.random.choice(['Patient_1', 'Patient_2', 'Patient_3', 'Patient_4'], adata.n_obs)
adata.obs['condition'] = 'tumor'

# 保存
output_path = '/home/cxsy2/.openclaw/workspace/data/lung_cancer_realistic.h5ad'
adata.write_h5ad(output_path)

print(f"\n✅ 高质量肺癌模拟数据集已创建: {output_path}")
print(f"   维度: {adata.n_obs} 细胞 × {adata.n_vars} 基因")
print()
print("肿瘤细胞中关键基因的平均表达:")
tumor_cells = adata.obs['cell_type'] == 'Tumor_Epithelial'
for gene in ['MYC', 'PCNA', 'MKI67', 'EGFR', 'KRAS']:
    if gene in adata.var_names:
        tumor_expr = adata[tumor_cells, gene].X.toarray().mean()
        normal_expr = adata[~tumor_cells, gene].X.toarray().mean()
        print(f"   {gene}: 肿瘤细胞={tumor_expr:.1f}, 正常细胞={normal_expr:.1f}")

print()
print("细胞类型分布:")
print(adata.obs['cell_type'].value_counts())
