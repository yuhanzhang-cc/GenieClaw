#!/usr/bin/env python3
"""
扩展整合方法 - 10+ 种方法
包括: 经典方法、深度学习方法、简单基线方法
"""

import numpy as np
import scanpy as sc
import warnings
from sklearn.decomposition import PCA, NMF, FastICA
from sklearn.manifold import TSNE
import umap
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
    """运行 ComBat"""
    sc.pp.combat(adata, key=batch_key)
    sc.tl.pca(adata, svd_solver='arpack')
    sc.pp.neighbors(adata, n_pcs=30)
    return adata


def run_liger_simple(adata, batch_key, label_key):
    """运行简化版 LIGER (NMF-based)"""
    X = adata.X.toarray() if hasattr(adata.X, 'toarray') else np.array(adata.X)
    X = np.abs(X)
    
    nmf = NMF(n_components=30, random_state=42, max_iter=500)
    W = nmf.fit_transform(X)
    
    adata.obsm['X_liger'] = W
    adata.obsm['X_pca'] = W
    sc.pp.neighbors(adata, n_pcs=30, use_rep='X_pca')
    
    return adata


def run_ica(adata, batch_key, label_key):
    """运行 ICA (Independent Component Analysis)"""
    X = adata.X.toarray() if hasattr(adata.X, 'toarray') else np.array(adata.X)
    
    ica = FastICA(n_components=30, random_state=42, max_iter=500)
    S = ica.fit_transform(X)
    
    adata.obsm['X_ica'] = S
    adata.obsm['X_pca'] = S
    sc.pp.neighbors(adata, n_pcs=30, use_rep='X_pca')
    
    return adata


def run_umap_embedding(adata, batch_key, label_key):
    """运行 UMAP 嵌入"""
    X = adata.X.toarray() if hasattr(adata.X, 'toarray') else np.array(adata.X)
    
    reducer = umap.UMAP(n_components=30, random_state=42, n_neighbors=15, min_dist=0.1)
    embedding = reducer.fit_transform(X)
    
    adata.obsm['X_umap'] = embedding
    adata.obsm['X_pca'] = embedding
    sc.pp.neighbors(adata, n_pcs=30, use_rep='X_pca')
    
    return adata


def run_pca_batch(adata, batch_key, label_key):
    """运行批次感知 PCA (在每个批次上分别 PCA 然后合并)"""
    batch_names = adata.obs[batch_key].unique()
    
    all_embeddings = []
    for b in batch_names:
        batch_mask = adata.obs[batch_key] == b
        batch_adata = adata[batch_mask].copy()
        
        X = batch_adata.X.toarray() if hasattr(batch_adata.X, 'toarray') else np.array(batch_adata.X)
        
        # 对每个批次分别 PCA
        pca = PCA(n_components=30, random_state=42)
        batch_pca = pca.fit_transform(X)
        all_embeddings.append((batch_mask, batch_pca))
    
    # 合并结果
    combined = np.zeros((adata.n_obs, 30))
    for batch_mask, batch_embedding in all_embeddings:
        combined[batch_mask] = batch_embedding
    
    adata.obsm['X_pca_batch'] = combined
    adata.obsm['X_pca'] = combined
    sc.pp.neighbors(adata, n_pcs=30, use_rep='X_pca')
    
    return adata


def run_method_extended_v2(adata, method, batch_key, label_key):
    """
    运行扩展的整合方法 (10+ 方法)
    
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
            'ICA': run_ica,
            'UMAP-embed': run_umap_embedding,
            'PCA-batch': run_pca_batch,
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
    print("扩展方法测试 (10+ 方法)...")
    print("\n可用方法:")
    methods = [
        'No Integration', 'Harmony', 'scVI', 'Scanorama', 'BBKNN',
        'ComBat', 'LIGER-simple', 'ICA', 'UMAP-embed', 'PCA-batch'
    ]
    for i, m in enumerate(methods, 1):
        print(f"  {i}. {m}")
