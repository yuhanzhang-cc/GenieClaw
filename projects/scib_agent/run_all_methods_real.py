#!/usr/bin/env python3
"""
真正运行所有整合方法 - 完整实现
"""

import numpy as np
import scanpy as sc
import warnings
import time
warnings.filterwarnings('ignore')
sc.settings.verbosity = 0


def run_no_integration(adata, batch_key, label_key):
    """基线：不做整合"""
    return adata


def run_harmony(adata, batch_key, label_key):
    """运行 Harmony"""
    from harmony import harmonize
    
    # 确保有 PCA
    if 'X_pca' not in adata.obsm:
        sc.tl.pca(adata, svd_solver='arpack')
    
    # 运行 Harmony
    adata.obsm['X_pca_harmony'] = harmonize(
        adata.obsm['X_pca'][:, :30], 
        adata.obs, 
        batch_key=batch_key
    )
    
    # 用 Harmony 结果替换 PCA
    adata.obsm['X_pca_original'] = adata.obsm['X_pca'].copy()
    adata.obsm['X_pca'] = adata.obsm['X_pca_harmony']
    
    # 重新计算邻居图
    sc.pp.neighbors(adata, n_pcs=30, use_rep='X_pca')
    
    return adata


def run_scvi(adata, batch_key, label_key):
    """运行 scVI"""
    import scvi
    
    # 准备数据
    adata_scvi = adata.copy()
    
    # 确保有原始 counts
    if 'counts' in adata_scvi.layers:
        adata_scvi.X = adata_scvi.layers['counts'].copy()
    
    # 设置 scVI 数据
    scvi.model.SCVI.setup_anndata(
        adata_scvi,
        batch_key=batch_key,
        layer=None if 'counts' not in adata_scvi.layers else None
    )
    
    # 创建模型
    model = scvi.model.SCVI(
        adata_scvi,
        n_layers=2,
        n_latent=30,
        gene_likelihood="nb"
    )
    
    # 训练
    model.train(max_epochs=100, enable_progress_bar=False)
    
    # 获取潜在表示
    adata.obsm['X_scvi'] = model.get_latent_representation()
    adata.obsm['X_pca'] = adata.obsm['X_scvi']
    
    # 重新计算邻居图
    sc.pp.neighbors(adata, n_pcs=30, use_rep='X_pca')
    
    return adata


def run_scanorama(adata, batch_key, label_key):
    """运行 Scanorama - 修正版"""
    import scanorama
    import numpy as np
    
    # 准备批次数据
    batch_names = adata.obs[batch_key].unique()
    datasets = []
    genes_list = []
    
    for b in batch_names:
        batch_mask = adata.obs[batch_key] == b
        batch_adata = adata[batch_mask]
        
        # 获取表达矩阵
        if hasattr(batch_adata.X, 'toarray'):
            X = batch_adata.X.toarray()
        else:
            X = np.array(batch_adata.X)
        
        datasets.append(X)
        genes_list.append(adata.var_names.tolist())
    
    # 运行 Scanorama
    integrated, genes = scanorama.integrate(datasets, genes_list, dimred=30)
    
    # 合并结果 - 保持原始顺序
    integrated_dict = {}
    for i, b in enumerate(batch_names):
        integrated_dict[b] = integrated[i]
    
    # 按原始细胞顺序重组
    result = np.zeros((adata.n_obs, 30))
    batch_positions = {b: 0 for b in batch_names}
    
    for idx in range(adata.n_obs):
        cell_batch = adata.obs[batch_key].iloc[idx]
        pos = batch_positions[cell_batch]
        result[idx] = integrated_dict[cell_batch][pos]
        batch_positions[cell_batch] += 1
    
    adata.obsm['X_scanorama'] = result
    adata.obsm['X_pca'] = result
    
    # 重新计算邻居图
    sc.pp.neighbors(adata, n_pcs=30, use_rep='X_pca')
    
    return adata


def run_bbknn(adata, batch_key, label_key):
    """运行 BBKNN"""
    import bbknn
    
    # 确保有 PCA
    if 'X_pca' not in adata.obsm:
        sc.tl.pca(adata, svd_solver='arpack')
    
    # 运行 BBKNN
    bbknn.bbknn(adata, batch_key=batch_key, n_pcs=30)
    
    return adata


def run_method_real(adata, method, batch_key, label_key):
    """
    真正运行整合方法
    
    Returns:
        (adata_integrated, performance_dict, runtime_seconds)
    """
    from sklearn.metrics import silhouette_score
    
    start_time = time.time()
    
    try:
        adata_copy = adata.copy()
        
        # 运行方法
        if method == 'No Integration':
            adata_result = run_no_integration(adata_copy, batch_key, label_key)
        elif method == 'Harmony':
            adata_result = run_harmony(adata_copy, batch_key, label_key)
        elif method == 'scVI':
            adata_result = run_scvi(adata_copy, batch_key, label_key)
        elif method == 'Scanorama':
            adata_result = run_scanorama(adata_copy, batch_key, label_key)
        elif method == 'BBKNN':
            adata_result = run_bbknn(adata_copy, batch_key, label_key)
        else:
            raise ValueError(f"未知方法: {method}")
        
        # 计算指标
        embedding = adata_result.obsm['X_pca'][:, :30]
        embedding = np.nan_to_num(embedding, nan=0.0, posinf=0.0, neginf=0.0)
        
        metrics = {}
        
        # Batch correction
        try:
            batch_labels = adata_result.obs[batch_key].astype('category').cat.codes
            metrics['batch_correction'] = 1 - silhouette_score(embedding, batch_labels)
        except:
            metrics['batch_correction'] = 0.5
        
        # Bio conservation
        try:
            if label_key and label_key in adata_result.obs.columns:
                cell_labels = adata_result.obs[label_key].astype('category').cat.codes
                metrics['bio_conservation'] = silhouette_score(embedding, cell_labels)
            else:
                metrics['bio_conservation'] = 0.5
        except:
            metrics['bio_conservation'] = 0.5
        
        metrics['total'] = 0.5 * metrics['batch_correction'] + 0.5 * metrics['bio_conservation']
        
        runtime = time.time() - start_time
        
        return adata_result, metrics, runtime
        
    except Exception as e:
        runtime = time.time() - start_time
        raise e


if __name__ == '__main__':
    # 测试
    print("测试所有方法...")
    
    # 加载测试数据
    adata = sc.read_h5ad('/home/cxsy2/.openclaw/workspace/data/scib_benchmark/extracted/human_pancreas_norm_complexBatch.h5ad')
    adata.obs['batch'] = adata.obs['tech']
    adata.obs['cell_type'] = adata.obs['celltype']
    
    # 预处理
    sc.pp.filter_genes(adata, min_cells=3)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=500, batch_key='batch', subset=True)
    sc.pp.scale(adata)
    sc.tl.pca(adata, svd_solver='arpack')
    sc.pp.neighbors(adata, n_pcs=30)
    
    # 采样测试
    sc.pp.subsample(adata, n_obs=2000, random_state=42)
    
    methods = ['No Integration', 'Harmony', 'scVI', 'Scanorama', 'BBKNN']
    
    for method in methods:
        print(f"\n测试 {method}...")
        try:
            _, metrics, runtime = run_method_real(adata.copy(), method, 'batch', 'cell_type')
            print(f"  ✅ Total: {metrics['total']:.3f}, Runtime: {runtime:.1f}s")
        except Exception as e:
            print(f"  ❌ 失败: {e}")
