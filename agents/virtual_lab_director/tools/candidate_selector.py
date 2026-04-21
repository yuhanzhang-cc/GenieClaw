"""
智能候选基因选择器
结合高变基因 + 先验知识（肿瘤相关基因）
"""

import scanpy as sc
import numpy as np
from typing import List, Dict

# 预定义的肿瘤相关基因集
TUMOR_GENE_SETS = {
    "proliferation": ["MYC", "PCNA", "MKI67", "CCND1", "CDK4", "CDK6", "E2F1", "FOXM1", "PLK1", "AURKB"],
    "apoptosis": ["BCL2", "BAX", "CASP3", "CASP9", "PARP1", "FAS", "TP53"],
    "growth_factors": ["EGFR", "ERBB2", "IGF1R", "MET", "PDGFRA"],
    "signaling": ["KRAS", "NRAS", "BRAF", "PIK3CA", "AKT1", "MTOR"],
    "immune_checkpoints": ["PDCD1", "CD274", "CTLA4", "LAG3", "TIGIT"],
}

# 所有肿瘤相关基因
ALL_TUMOR_GENES = [g for genes in TUMOR_GENE_SETS.values() for g in genes]


def smart_candidate_selection(adata: sc.AnnData,
                              n_candidates: int = 5,
                              cell_type_key: str = "cell_type",
                              target_cell_type: str = None) -> List[str]:
    """
    智能候选基因选择
    
    策略：
    1. 优先选择数据集中存在的肿瘤相关基因
    2. 选择在目标细胞类型中高表达的基因
    3. 补充高变基因
    
    Parameters:
    -----------
    adata : AnnData
        输入数据
    n_candidates : int
        候选基因数量
    cell_type_key : str
        细胞类型列名
    target_cell_type : str
        目标细胞类型（如 "Tumor"）
    
    Returns:
    --------
    candidates : List[str]
        候选基因列表
    """
    # 自动检测目标细胞类型
    if target_cell_type is None:
        # 查找包含 "Tumor" 或 "Cancer" 或 "Epithelial" 的细胞类型
        all_cell_types = adata.obs[cell_type_key].unique()
        for ct in all_cell_types:
            if any(keyword in ct.lower() for keyword in ['tumor', 'cancer', 'malignant']):
                target_cell_type = ct
                break
        if target_cell_type is None:
            # 如果没有明确的肿瘤细胞类型，使用最多的细胞类型
            target_cell_type = adata.obs[cell_type_key].value_counts().index[0]
    
    print(f"🎯 智能候选基因选择 (目标: {target_cell_type} 细胞)...")
    
    candidates = []
    
    # 1. 检查数据集中有哪些肿瘤相关基因
    available_tumor_genes = [g for g in ALL_TUMOR_GENES if g in adata.var_names]
    print(f"   发现 {len(available_tumor_genes)} 个肿瘤相关基因: {available_tumor_genes}")
    
    if available_tumor_genes and target_cell_type in adata.obs[cell_type_key].values:
        # 计算这些基因在肿瘤细胞中的表达
        tumor_cells = adata.obs[cell_type_key] == target_cell_type
        
        gene_scores = {}
        for gene in available_tumor_genes:
            # 计算肿瘤细胞 vs 其他细胞的表达差异
            tumor_expr = adata[tumor_cells, gene].X.toarray().flatten().mean()
            other_expr = adata[~tumor_cells, gene].X.toarray().flatten().mean()
            
            # 分数 = 肿瘤细胞表达 × 特异性（肿瘤细胞/其他细胞）
            if other_expr > 0:
                specificity = tumor_expr / other_expr
            else:
                specificity = tumor_expr
            
            gene_scores[gene] = tumor_expr * specificity
        
        # 按分数排序
        sorted_genes = sorted(gene_scores.items(), key=lambda x: x[1], reverse=True)
        
        print(f"   肿瘤基因评分:")
        for gene, score in sorted_genes[:n_candidates]:
            print(f"      {gene}: score={score:.2f}")
        
        # 选择 top N
        candidates = [g for g, s in sorted_genes[:n_candidates]]
    
    # 2. 如果肿瘤基因不够，补充高变基因
    if len(candidates) < n_candidates:
        print(f"   补充高变基因...")
        
        # 预处理
        adata_norm = adata.copy()
        sc.pp.normalize_total(adata_norm, target_sum=1e4)
        sc.pp.log1p(adata_norm)
        sc.pp.highly_variable_genes(adata_norm, n_top_genes=100)
        
        hvg = adata_norm.var[adata_norm.var['highly_variable']].index.tolist()
        
        # 排除已选的
        remaining = n_candidates - len(candidates)
        for gene in hvg:
            if gene not in candidates:
                candidates.append(gene)
                remaining -= 1
                if remaining <= 0:
                    break
    
    print(f"   最终候选基因: {candidates}")
    return candidates


# 测试
if __name__ == "__main__":
    adata = sc.read_h5ad('/home/cxsy2/.openclaw/workspace/data/tumor_microenv.h5ad')
    candidates = smart_candidate_selection(adata, n_candidates=5)
    print(f"\n✅ 选中的候选基因: {candidates}")
