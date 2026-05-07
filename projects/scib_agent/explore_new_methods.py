#!/usr/bin/env python3
"""
探索新整合方法 - 自动测试并评估新方法的性能
"""

import scanpy as sc
import numpy as np
import pandas as pd
from pathlib import Path
from typing import Dict, List, Optional
import time
import traceback


class MethodExplorer:
    """新方法探索器"""
    
    def __init__(self):
        self.available_methods = {}
        self.method_stats = {}
        self._detect_methods()
    
    def _detect_methods(self):
        """检测可用的整合方法"""
        # 检查scVI
        try:
            import scvi
            self.available_methods['scVI'] = self._run_scvi
            print("✓ scVI detected")
        except ImportError:
            print("✗ scVI not available")
        
        # 检查Scanorama
        try:
            import scanorama
            self.available_methods['Scanorama'] = self._run_scanorama
            print("✓ Scanorama detected")
        except ImportError:
            print("✗ Scanorama not available")
        
        # 检查BBKNN
        try:
            import bbknn
            self.available_methods['BBKNN'] = self._run_bbkn
            print("✓ BBKNN detected")
        except ImportError:
            print("✗ BBKNN not available")
        
        # 检查Combat
        try:
            from combat.pycombat import pycombat
            self.available_methods['ComBat'] = self._run_combat
            print("✓ ComBat detected")
        except ImportError:
            print("✗ ComBat not available")
        
        print(f"\nTotal available methods: {len(self.available_methods)}")
    
    def _run_scvi(self, adata: sc.AnnData, batch_key: str = 'batch') -> sc.AnnData:
        """运行scVI整合"""
        import scvi
        
        # 准备数据
        adata_scvi = adata.copy()
        scvi.model.SCVI.setup_anndata(adata_scvi, batch_key=batch_key)
        
        # 训练模型
        model = scvi.model.SCVI(adata_scvi, n_layers=2, n_latent=30)
        model.train(max_epochs=100, accelerator='cpu')
        
        # 获取潜在表示
        adata_scvi.obsm['X_scVI'] = model.get_latent_representation()
        
        # 用潜在表示替换表达矩阵用于后续分析
        adata_result = adata_scvi.copy()
        adata_result.X = adata_scvi.obsm['X_scVI']
        
        return adata_result
    
    def _run_scanorama(self, adata: sc.AnnData, batch_key: str = 'batch') -> sc.AnnData:
        """运行Scanorama整合"""
        import scanorama
        
        # 分割成批次列表
        batches = adata.obs[batch_key].unique()
        adatas = [adata[adata.obs[batch_key] == b].copy() for b in batches]
        
        # 运行Scanorama
        integrated, genes = scanorama.integrate_scanpy(adatas)
        
        # 合并结果
        adata_result = sc.concat(integrated, label=batch_key, keys=batches)
        
        return adata_result
    
    def _run_bbkn(self, adata: sc.AnnData, batch_key: str = 'batch') -> sc.AnnData:
        """运行BBKNN整合"""
        import bbknn
        
        adata_result = adata.copy()
        
        # 计算PCA
        if 'X_pca' not in adata_result.obsm:
            sc.pp.pca(adata_result)
        
        # 运行BBKNN
        bbknn.bbknn(adata_result, batch_key=batch_key)
        
        return adata_result
    
    def _run_combat(self, adata: sc.AnnData, batch_key: str = 'batch') -> sc.AnnData:
        """运行ComBat批次校正"""
        from combat.pycombat import pycombat
        
        # 准备数据
        data = adata.X.T  # ComBat期望基因×细胞
        batch = adata.obs[batch_key].values
        
        # 运行ComBat
        corrected = pycombat(data, batch)
        
        # 创建新的AnnData
        adata_result = adata.copy()
        adata_result.X = corrected.T
        
        return adata_result
    
    def test_method(self, method_name: str, adata: sc.AnnData, 
                    batch_key: str = 'batch') -> Dict:
        """测试单个方法"""
        if method_name not in self.available_methods:
            return {'success': False, 'error': 'Method not available'}
        
        start_time = time.time()
        
        try:
            # 运行整合
            result = self.available_methods[method_name](adata, batch_key)
            
            runtime = time.time() - start_time
            
            return {
                'success': True,
                'runtime': runtime,
                'n_cells': result.n_obs,
                'n_genes': result.n_vars
            }
        
        except Exception as e:
            runtime = time.time() - start_time
            return {
                'success': False,
                'runtime': runtime,
                'error': str(e)[:100],
                'traceback': traceback.format_exc()
            }
    
    def compare_methods(self, adata: sc.AnnData, batch_key: str = 'batch') -> pd.DataFrame:
        """对比所有可用方法"""
        results = []
        
        for method_name in self.available_methods.keys():
            print(f"\nTesting {method_name}...")
            result = self.test_method(method_name, adata, batch_key)
            result['method'] = method_name
            results.append(result)
            
            if result['success']:
                print(f"  ✓ Success ({result['runtime']:.1f}s)")
            else:
                print(f"  ✗ Failed: {result.get('error', 'Unknown')}")
        
        return pd.DataFrame(results)
    
    def install_missing_methods(self):
        """尝试安装缺失的方法"""
        import subprocess
        
        packages = {
            'scVI': 'scvi-tools',
            'Scanorama': 'scanorama',
            'BBKNN': 'bbknn',
            'ComBat': 'combat-py'
        }
        
        for method, package in packages.items():
            if method not in self.available_methods:
                print(f"\nAttempting to install {package}...")
                try:
                    subprocess.run(['pip', 'install', '-q', package], check=True)
                    print(f"  ✓ {package} installed")
                except Exception as e:
                    print(f"  ✗ Failed: {e}")
        
        # 重新检测
        print("\nRe-detecting methods...")
        self._detect_methods()


def main():
    """主函数"""
    print("="*60)
    print("Method Explorer - Detecting and testing integration methods")
    print("="*60)
    
    explorer = MethodExplorer()
    
    if len(explorer.available_methods) == 0:
        print("\nNo methods available. Attempting to install...")
        explorer.install_missing_methods()
    
    # 加载测试数据
    test_data_path = Path("data/scib_benchmark/paul15_with_batch.h5ad")
    if test_data_path.exists():
        print(f"\nLoading test data: {test_data_path}")
        adata = sc.read_h5ad(test_data_path)
        print(f"  {adata.n_obs} cells, {adata.n_vars} genes")
        
        # 对比方法
        results = explorer.compare_methods(adata)
        
        print("\n" + "="*60)
        print("Results Summary")
        print("="*60)
        print(results.to_string())
    else:
        print(f"\nTest data not found: {test_data_path}")


if __name__ == "__main__":
    main()
