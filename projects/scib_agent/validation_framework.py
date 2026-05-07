"""
整合方法验证框架
验证整合是否真正帮助下游分析
"""

import scanpy as sc
import numpy as np
import pandas as pd
from typing import Dict, List, Tuple
import warnings
warnings.filterwarnings('ignore')


class IntegrationValidator:
    """整合效果验证器"""
    
    def __init__(self, adata: sc.AnnData, batch_key: str = 'batch', 
                 label_key: str = 'celltype'):
        self.adata = adata
        self.batch_key = batch_key
        self.label_key = label_key
        self.results = {}
        
    def validate_all(self, adata_integrated: sc.AnnData, method_name: str) -> Dict:
        """运行所有验证"""
        print(f"\n{'='*60}")
        print(f"🔬 验证整合方法: {method_name}")
        print(f"{'='*60}")
        
        results = {
            'method': method_name,
            'integration_metrics': self._validate_integration(adata_integrated),
            'marker_consistency': self._validate_markers(adata_integrated),
            'batch_mixing': self._validate_batch_mixing(adata_integrated),
            'cell_type_purity': self._validate_cell_type_purity(adata_integrated),
        }
        
        # 综合评分
        results['overall_score'] = self._calculate_overall_score(results)
        results['passed'] = results['overall_score'] > 0.6
        
        self._print_results(results)
        return results
    
    def _validate_integration(self, adata: sc.AnnData) -> Dict:
        """1. 基础整合效果"""
        from scib_metrics import nmi_ari_cluster_labels_leiden, silhouette_batch
        
        # NMI/ARI (生物信号保留)
        sc.pp.neighbors(adata)
        sc.tl.leiden(adata)
        nmi, ari = nmi_ari_cluster_labels_leiden(
            adata, 
            label_key=self.label_key,
            cluster_key='leiden'
        )
        
        # Batch ASW (批次混合)
        batch_asw = silhouette_batch(adata, batch_key=self.batch_key, embed='X_pca')
        
        return {
            'nmi': float(nmi),
            'ari': float(ari),
            'batch_asw': float(batch_asw),
            'score': (nmi + ari + (1-batch_asw)) / 3  # 越高越好
        }
    
    def _validate_markers(self, adata: sc.AnnData) -> Dict:
        """2. Marker 基因跨批次一致性"""
        # 对每个细胞类型，找 marker 基因
        markers_by_batch = {}
        
        for batch in adata.obs[self.batch_key].unique():
            batch_data = adata[adata.obs[self.batch_key] == batch]
            # 简单找高表达基因
            mean_expr = np.array(batch_data.X.mean(axis=0)).flatten()
            top_genes = np.argsort(mean_expr)[-10:]  # top 10
            markers_by_batch[batch] = set(top_genes)
        
        # 计算跨批次 marker 重叠
        batches = list(markers_by_batch.keys())
        overlaps = []
        for i in range(len(batches)):
            for j in range(i+1, len(batches)):
                overlap = len(markers_by_batch[batches[i]] & markers_by_batch[batches[j]])
                union = len(markers_by_batch[batches[i]] | markers_by_batch[batches[j]])
                overlaps.append(overlap / union if union > 0 else 0)
        
        mean_overlap = np.mean(overlaps) if overlaps else 0
        
        return {
            'marker_consistency': mean_overlap,
            'score': mean_overlap  # 越高越好
        }
    
    def _validate_batch_mixing(self, adata: sc.AnnData) -> Dict:
        """3. 批次混合度（k-近邻中不同批次的比例）"""
        sc.pp.neighbors(adata, n_neighbors=15)
        
        batch_labels = adata.obs[self.batch_key].values
        n_cells = adata.n_obs
        
        # 计算每个细胞的邻居批次多样性
        diversities = []
        for i in range(n_cells):
            # 获取邻居索引
            neighbors = adata.obsp['distances'][i].nonzero()[1]
            if len(neighbors) == 0:
                continue
            
            # 邻居批次
            neighbor_batches = batch_labels[neighbors]
            unique_batches = len(set(neighbor_batches))
            diversities.append(unique_batches / len(neighbor_batches))
        
        mean_diversity = np.mean(diversities) if diversities else 0
        
        return {
            'batch_diversity': mean_diversity,
            'score': mean_diversity  # 越高越好（批次混合好）
        }
    
    def _validate_cell_type_purity(self, adata: sc.AnnData) -> Dict:
        """4. 细胞类型纯度（同类型细胞是否聚到一起）"""
        sc.pp.neighbors(adata)
        sc.tl.leiden(adata, resolution=0.5)
        
        # 计算每个 cluster 的主导细胞类型纯度
        purities = []
        for cluster in adata.obs['leiden'].unique():
            cluster_cells = adata[adata.obs['leiden'] == cluster]
            type_counts = cluster_cells.obs[self.label_key].value_counts()
            purity = type_counts.iloc[0] / len(cluster_cells) if len(cluster_cells) > 0 else 0
            purities.append(purity)
        
        mean_purity = np.mean(purities) if purities else 0
        
        return {
            'cell_type_purity': mean_purity,
            'score': mean_purity  # 越高越好
        }
    
    def _calculate_overall_score(self, results: Dict) -> float:
        """计算综合得分"""
        scores = [
            results['integration_metrics']['score'],
            results['marker_consistency']['score'],
            results['batch_mixing']['score'],
            results['cell_type_purity']['score']
        ]
        return np.mean(scores)
    
    def _print_results(self, results: Dict):
        """打印结果"""
        print(f"\n📊 验证结果:")
        print(f"  整合指标 (NMI/ARI/BatchASW): {results['integration_metrics']['score']:.3f}")
        print(f"  Marker 一致性: {results['marker_consistency']['marker_consistency']:.3f}")
        print(f"  批次混合度: {results['batch_mixing']['batch_diversity']:.3f}")
        print(f"  细胞类型纯度: {results['cell_type_purity']['cell_type_purity']:.3f}")
        print(f"\n  综合得分: {results['overall_score']:.3f}")
        print(f"  验证结果: {'✅ 通过' if results['passed'] else '❌ 失败'}")


def compare_methods(adata: sc.AnnData, methods_results: Dict[str, sc.AnnData]) -> pd.DataFrame:
    """对比多个整合方法"""
    validator = IntegrationValidator(adata)
    
    all_results = []
    for method_name, adata_integrated in methods_results.items():
        result = validator.validate_all(adata_integrated, method_name)
        all_results.append({
            'Method': method_name,
            'Overall Score': result['overall_score'],
            'Integration': result['integration_metrics']['score'],
            'Markers': result['marker_consistency']['marker_consistency'],
            'Batch Mixing': result['batch_mixing']['batch_diversity'],
            'Purity': result['cell_type_purity']['cell_type_purity'],
            'Passed': result['passed']
        })
    
    df = pd.DataFrame(all_results)
    df = df.sort_values('Overall Score', ascending=False)
    
    print("\n" + "="*80)
    print("📈 方法对比总结")
    print("="*80)
    print(df.to_string(index=False))
    
    return df


if __name__ == "__main__":
    print("整合验证框架")
    print("使用: validator = IntegrationValidator(adata)")
    print("      results = validator.validate_all(adata_integrated, 'MethodName')")
