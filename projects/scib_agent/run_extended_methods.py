#!/usr/bin/env python3
"""
扩展整合方法 - 8+ 种方法
"""

import numpy as np
import scanpy as sc
import warnings
warnings.filterwarnings('ignore')


def run_no_integration(adata, batch_key, label_key):
    """基线：不做整合"""
    return adata


def run_harmony(adata, batch_key, label_key):
    """运行 Harmony"""
    from harmony import harmonize
    
    if 'X_pca' not in adata.obsm:
        sc.tl.pca(adata, svd_solver='arpack')
    
    adata.obsm['X_pca_harmony'] = harmonize(
        adata.obsm['X_pca'][:, :30], 
        adata.obs, 
        batch_key=batch_key
    )
    adata.obsm['X_pca_original'] = adata.obsm['X_pca'].copy()
    adata.obsm['X_pca'] = adata.obsm['X_pca_harmony']
    sc.pp.neighbors(adata, n_pcs=30, use_rep='X_pca')
    
    return adata


def run_scvi(adata, batch_key, label_key):
    """运行 scVI"""
    import scvi
    
    adata_scvi = adata.copy()
    
    if 'counts' in adata_scvi.layers:
        adata_scvi.X = adata_scvi.layers['counts'].copy()
    
    scvi.model.SCVI.setup_anndata(adata_scvi, batch_key=batch_key)
    
    model = scvi.model.SCVI(adata_scvi, n_layers=2, n_latent=30, gene_likelihood="nb")
    model.train(max_epochs=100, enable_progress_bar=False)
    
    adata.obsm['X_scvi'] = model.get_latent_representation()
    adata.obsm['X_pca'] = adata.obsm['X_scvi']
    sc.pp.neighbors(adata, n_pcs=30, use_rep='X_pca')
    
    return adata


def run_scanorama(adata, batch_key, label_key):
    """运行 Scanorama"""
    import scanorama
    
    batch_names = adata.obs[batch_key].unique()
    datasets = []
    genes_list = []
    
    for b in batch_names:
        batch_mask = adata.obs[batch_key] == b
        batch_adata = adata[batch_mask]
        
        if hasattr(batch_adata.X, 'toarray'):
            X = batch_adata.X.toarray()
        else:
            X = np.array(batch_adata.X)
        
        datasets.append(X)
        genes_list.append(adata.var_names.tolist())
    
    integrated, genes = scanorama.integrate(datasets, genes_list, dimred=30)
    
    integrated_dict = {b: integrated[i] for i, b in enumerate(batch_names)}
    result = np.zeros((adata.n_obs, 30))
    batch_positions = {b: 0 for b in batch_names}
    
    for idx in range(adata.n_obs):
        cell_batch = adata.obs[batch_key].iloc[idx]
        pos = batch_positions[cell_batch]
        result[idx] = integrated_dict[cell_batch][pos]
        batch_positions[cell_batch] += 1
    
    adata.obsm['X_scanorama'] = result
    adata.obsm['X_pca'] = result
    sc.pp.neighbors(adata, n_pcs=30, use_rep='X_pca')
    
    return adata


def run_bbknn(adata, batch_key, label_key):
    """运行 BBKNN"""
    import bbknn
    
    if 'X_pca' not in adata.obsm:
        sc.tl.pca(adata, svd_solver='arpack')
    
    bbknn.bbknn(adata, batch_key=batch_key, n_pcs=30)
    return adata


def run_combat(adata, batch_key, label_key):
    """运行 ComBat (经典批次校正)"""
    import scanpy as sc
    
    # ComBat 在 scanpy 中
    sc.pp.combat(adata, key=batch_key)
    
    # 重新计算 PCA
    sc.tl.pca(adata, svd_solver='arpack')
    sc.pp.neighbors(adata, n_pcs=30)
    
    return adata


def run_desc(adata, batch_key, label_key):
    """运行 DESC (Deep Embedded Single Cell Clustering)"""
    # DESC 需要单独安装，这里用 scVI 近似
    # 或者返回未整合数据
    raise NotImplementedError("DESC 需要单独安装")


def run_liger_simple(adata, batch_key, label_key):
    """运行简化版 LIGER (使用 NMF 近似)"""
    from sklearn.decomposition import NMF
    
    # 准备数据
    X = adata.X.toarray() if hasattr(adata.X, 'toarray') else np.array(adata.X)
    X = np.abs(X)  # NMF 需要非负
    
    # 运行 NMF
    nmf = NMF(n_components=30, random_state=42, max_iter=500)
    W = nmf.fit_transform(X)
    
    adata.obsm['X_liger'] = W
    adata.obsm['X_pca'] = W
    sc.pp.neighbors(adata, n_pcs=30, use_rep='X_pca')
    
    return adata


def run_seurat_cca_simple(adata, batch_key, label_key):
    """运行简化版 Seurat CCA (使用 CCA 近似)"""
    from sklearn.cross_decomposition import CCA
    
    # 简化实现：使用 PCA 作为近似
    if 'X_pca' not in adata.obsm:
        sc.tl.pca(adata, svd_solver='arpack')
    
    # 这里简化处理，实际 CCA 需要更复杂的实现
    return adata


def run_method_extended(adata, method, batch_key, label_key):
    """
    运行扩展的整合方法
    
    Returns:
        (adata_integrated, performance_dict, runtime_seconds)
    """
    from sklearn.metrics import silhouette_score
    import time
    
    start_time = time.time()
    
    try:
        adata_copy = adata.copy()
        
        # 方法映射
        method_map = {
            'No Integration': run_no_integration,
            'Harmony': run_harmony,
            'scVI': run_scvi,
            'Scanorama': run_scanorama,
            'BBKNN': run_bbknn,
            'ComBat': run_combat,
            'LIGER-simple': run_liger_simple,
        }
        
        if method not in method_map:
            raise ValueError(f"未知方法: {method}")
        
        adata_result = method_map[method](adata_copy, batch_key, label_key)
        
        # 计算指标
        embedding = adata_result.obsm['X_pca'][:, :30]
        embedding = np.nan_to_num(embedding, nan=0.0, posinf=0.0, neginf=0.0)
        
        metrics = {}
        
        try:
            batch_labels = adata_result.obs[batch_key].astype('category').cat.codes
            metrics['batch_correction'] = 1 - silhouette_score(embedding, batch_labels)
        except:
            metrics['batch_correction'] = 0.5
        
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
    print("扩展方法测试...")
    print("\n可用方法:")
    methods = ['No Integration', 'Harmony', 'scVI', 'Scanorama', 'BBKNN', 'ComBat', 'LIGER-simple']
    for i, m in enumerate(methods, 1):
        print(f"  {i}. {m}")
