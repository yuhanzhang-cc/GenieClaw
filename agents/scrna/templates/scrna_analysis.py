"""
单细胞 RNA-seq 分析模板
========================

标准分析流程：
1. 数据读取与质控
2. 预处理（归一化、高变基因）
3. 降维与聚类
4. 细胞类型注释
5. 差异表达分析
6. 可视化

作者: scRNA Agent
日期: 2026-04-19
"""

import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# 设置 Scanpy 参数
sc.settings.verbosity = 3  # 输出信息级别: errors (0), warnings (1), info (2), hints (3)
sc.settings.set_figure_params(dpi=80, facecolor='white')

# ====================
# 1. 数据读取
# ====================

def load_data(data_path, sample_name="sample"):
    """
    读取单细胞数据
    
    Parameters:
    -----------
    data_path : str
        数据路径（10X 格式目录或 h5ad 文件）
    sample_name : str
        样本名称
    
    Returns:
    --------
    adata : AnnData
        读取的数据对象
    """
    if data_path.endswith('.h5ad'):
        adata = sc.read_h5ad(data_path)
    else:
        # 读取 10X 数据
        adata = sc.read_10x_mtx(data_path, var_names='gene_symbols', cache=True)
    
    adata.obs['sample'] = sample_name
    print(f"数据加载完成: {adata.n_obs} 细胞 × {adata.n_vars} 基因")
    return adata


# ====================
# 2. 质控
# ====================

def qc_metrics(adata, min_genes=200, max_genes=8000, min_cells=3, mt_threshold=20):
    """
    计算质控指标并过滤
    
    Parameters:
    -----------
    adata : AnnData
        输入数据
    min_genes : int
        每个细胞最少基因数
    max_genes : int
        每个细胞最多基因数
    min_cells : int
        每个基因最少细胞数
    mt_threshold : float
        线粒体基因百分比阈值
    """
    # 计算质控指标
    adata.obs['n_genes'] = (adata.X > 0).sum(axis=1)
    adata.obs['n_counts'] = adata.X.sum(axis=1)
    
    # 线粒体基因百分比
    adata.var['mt'] = adata.var_names.str.startswith('MT-')
    adata.obs['percent_mt'] = (
        adata[:, adata.var['mt']].X.sum(axis=1) / adata.obs['n_counts'] * 100
    )
    
    # 过滤
    print(f"过滤前: {adata.n_obs} 细胞, {adata.n_vars} 基因")
    
    sc.pp.filter_cells(adata, min_genes=min_genes)
    sc.pp.filter_cells(adata, max_genes=max_genes)
    sc.pp.filter_genes(adata, min_cells=min_cells)
    adata = adata[adata.obs['percent_mt'] < mt_threshold, :]
    
    print(f"过滤后: {adata.n_obs} 细胞, {adata.n_vars} 基因")
    return adata


def plot_qc(adata, save_path=None):
    """绘制质控图"""
    fig, axes = plt.subplots(1, 3, figsize=(15, 4))
    
    sc.pl.violin(adata, ['n_genes', 'n_counts', 'percent_mt'], 
                 jitter=0.4, multi_panel=True, ax=axes, show=False)
    
    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
    plt.show()


# ====================
# 3. 预处理
# ====================

def preprocess(adata, n_top_genes=2000, target_sum=1e4):
    """
    标准化预处理
    
    Parameters:
    -----------
    adata : AnnData
        输入数据
    n_top_genes : int
        高变基因数量
    target_sum : float
        归一化目标总和
    """
    # 保存原始数据
    adata.raw = adata.copy()
    
    # 归一化
    sc.pp.normalize_total(adata, target_sum=target_sum)
    sc.pp.log1p(adata)
    
    # 高变基因
    sc.pp.highly_variable_genes(adata, n_top_genes=n_top_genes, subset=True)
    
    # 缩放
    sc.pp.scale(adata, max_value=10)
    
    print(f"预处理后: {adata.n_obs} 细胞 × {adata.n_vars} 高变基因")
    return adata


# ====================
# 4. 降维与聚类
# ====================

def dimensionality_reduction(adata, n_pcs=30, n_neighbors=15):
    """
    降维分析
    
    Parameters:
    -----------
    adata : AnnData
        输入数据
    n_pcs : int
        PCA 主成分数
    n_neighbors : int
        邻居数
    """
    # PCA
    sc.tl.pca(adata, n_comps=n_pcs, svd_solver='arpack')
    sc.pl.pca_variance_ratio(adata, log=True, n_pcs=n_pcs)
    
    # 邻居图
    sc.pp.neighbors(adata, n_neighbors=n_neighbors, n_pcs=n_pcs)
    
    # UMAP
    sc.tl.umap(adata)
    
    # 聚类
    sc.tl.leiden(adata, resolution=0.8)
    
    return adata


def plot_clusters(adata, color_by='leiden', save_path=None):
    """绘制聚类结果"""
    sc.pl.umap(adata, color=[color_by, 'sample'], 
               wspace=0.5, ncols=2, show=False)
    
    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
    plt.show()


# ====================
# 5. 差异表达分析
# ====================

def differential_expression(adata, groupby='leiden', method='wilcoxon'):
    """
    差异表达分析
    
    Parameters:
    -----------
    adata : AnnData
        输入数据
    groupby : str
        分组列名
    method : str
        检验方法
    """
    # 使用 raw 数据进行差异分析
    adata_de = adata.raw.to_adata()
    adata_de.obs = adata.obs.copy()
    
    sc.tl.rank_genes_groups(adata_de, groupby=groupby, method=method)
    sc.pl.rank_genes_groups(adata_de, n_genes=25, sharey=False)
    
    # 提取结果
    result = adata_de.uns['rank_genes_groups']
    groups = result['names'].dtype.names
    
    de_results = {}
    for group in groups:
        de_results[group] = pd.DataFrame({
            'gene': result['names'][group],
            'logfoldchange': result['logfoldchanges'][group],
            'pval': result['pvals'][group],
            'pval_adj': result['pvals_adj'][group]
        })
    
    return de_results


# ====================
# 6. 完整流程
# ====================

def run_full_analysis(data_path, output_dir='./results', sample_name='sample'):
    """
    运行完整分析流程
    
    Parameters:
    -----------
    data_path : str
        数据路径
    output_dir : str
        输出目录
    sample_name : str
        样本名称
    """
    import os
    os.makedirs(output_dir, exist_ok=True)
    
    # 1. 读取数据
    adata = load_data(data_path, sample_name)
    
    # 2. 质控
    adata = qc_metrics(adata)
    plot_qc(adata, save_path=f'{output_dir}/qc_metrics.pdf')
    
    # 3. 预处理
    adata = preprocess(adata)
    
    # 4. 降维聚类
    adata = dimensionality_reduction(adata)
    plot_clusters(adata, save_path=f'{output_dir}/clusters_umap.pdf')
    
    # 5. 差异表达
    de_results = differential_expression(adata)
    
    # 保存结果
    adata.write_h5ad(f'{output_dir}/processed_data.h5ad')
    
    for cluster, df in de_results.items():
        df.to_csv(f'{output_dir}/de_genes_cluster_{cluster}.csv', index=False)
    
    print(f"\n分析完成！结果保存在: {output_dir}")
    return adata, de_results


# ====================
# 使用示例
# ====================

if __name__ == '__main__':
    # 示例: 分析 PBMC 数据
    # adata, de_results = run_full_analysis(
    #     data_path='path/to/pbmc_data',
    #     output_dir='./pbmc_results',
    #     sample_name='PBMC'
    # )
    pass
