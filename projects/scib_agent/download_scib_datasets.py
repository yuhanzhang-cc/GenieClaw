#!/usr/bin/env python3
"""
下载scIB benchmark数据集
"""

import requests
import scanpy as sc
import pandas as pd
from pathlib import Path
from typing import Optional
import hashlib


class SCIBDatasetDownloader:
    """scIB数据集下载器"""
    
    def __init__(self, output_dir: Path = Path("data/scib_benchmark")):
        self.output_dir = output_dir
        self.output_dir.mkdir(parents=True, exist_ok=True)
        
        # scIB benchmark数据集URL
        self.datasets = {
            "pancreas": {
                "url": "https://ndownloader.figshare.com/files/24539828",
                "filename": "pancreas.h5ad",
                "description": "Human pancreas (4 batches: CelSeq, CelSeq2, Fluidigm, SMART-Seq2)",
                "expected_cells": 16382,
                "batch_key": "batch",
                "label_key": "cell_type"
            },
            "lung": {
                "url": "https://figshare.com/ndownloader/files/24539828",  # 需要确认正确URL
                "filename": "lung.h5ad",
                "description": "Human lung (3 batches)",
                "expected_cells": 10000,
                "batch_key": "batch",
                "label_key": "cell_type"
            },
            "immune": {
                "url": "https://figshare.com/ndownloader/files/24539828",  # 需要确认正确URL
                "filename": "immune.h5ad",
                "description": "Human immune (5 batches)",
                "expected_cells": 15000,
                "batch_key": "batch",
                "label_key": "cell_type"
            }
        }
    
    def download_file(self, url: str, output_path: Path, 
                      timeout: int = 300) -> bool:
        """下载文件"""
        print(f"Downloading from {url}...")
        print(f"  Output: {output_path}")
        
        try:
            response = requests.get(url, stream=True, timeout=timeout)
            response.raise_for_status()
            
            total_size = int(response.headers.get('content-length', 0))
            downloaded = 0
            
            with open(output_path, 'wb') as f:
                for chunk in response.iter_content(chunk_size=8192):
                    if chunk:
                        f.write(chunk)
                        downloaded += len(chunk)
                        if total_size > 0:
                            progress = downloaded / total_size * 100
                            if downloaded % (1024*1024) < 8192:  # 每MB打印一次
                                print(f"  Progress: {progress:.1f}% ({downloaded/1024/1024:.1f}MB)")
            
            print(f"  ✓ Download complete: {output_path.stat().st_size/1024/1024:.1f}MB")
            return True
            
        except Exception as e:
            print(f"  ✗ Download failed: {e}")
            if output_path.exists():
                output_path.unlink()
            return False
    
    def validate_dataset(self, filepath: Path, expected_cells: int = None) -> dict:
        """验证下载的数据集"""
        print(f"Validating {filepath.name}...")
        
        try:
            adata = sc.read_h5ad(filepath)
            
            validation = {
                "valid": True,
                "n_cells": adata.n_obs,
                "n_genes": adata.n_vars,
                "obs_columns": list(adata.obs.columns),
                "var_columns": list(adata.var.columns)[:5]  # 只显示前5个
            }
            
            # 检查批次信息
            if 'batch' in adata.obs.columns:
                batches = adata.obs['batch'].unique()
                validation["n_batches"] = len(batches)
                validation["batch_distribution"] = adata.obs['batch'].value_counts().to_dict()
            
            # 检查标签信息
            for col in ['cell_type', 'louvain', 'leiden', 'cluster']:
                if col in adata.obs.columns:
                    validation["label_column"] = col
                    validation["n_cell_types"] = adata.obs[col].nunique()
                    break
            
            # 检查细胞数
            if expected_cells:
                ratio = adata.n_obs / expected_cells
                validation["cell_count_ratio"] = ratio
                if 0.8 < ratio < 1.2:
                    validation["cell_count_ok"] = True
                else:
                    validation["cell_count_ok"] = False
                    validation["warning"] = f"Cell count mismatch: {adata.n_obs} vs {expected_cells}"
            
            print(f"  ✓ Valid: {adata.n_obs} cells, {validation.get('n_batches', '?')} batches")
            return validation
            
        except Exception as e:
            return {
                "valid": False,
                "error": str(e)
            }
    
    def download_dataset(self, name: str, force: bool = False) -> Optional[Path]:
        """下载单个数据集"""
        if name not in self.datasets:
            print(f"Unknown dataset: {name}")
            print(f"Available: {list(self.datasets.keys())}")
            return None
        
        info = self.datasets[name]
        output_path = self.output_dir / info["filename"]
        
        if output_path.exists() and not force:
            print(f"{name} already exists at {output_path}")
            # 验证现有文件
            validation = self.validate_dataset(output_path, info.get("expected_cells"))
            if validation["valid"]:
                return output_path
            else:
                print(f"  Existing file invalid, re-downloading...")
        
        print(f"\n{'='*60}")
        print(f"Downloading {name}")
        print(f"Description: {info['description']}")
        print(f"{'='*60}")
        
        if self.download_file(info["url"], output_path):
            # 验证
            validation = self.validate_dataset(output_path, info.get("expected_cells"))
            
            if validation["valid"]:
                # 保存元数据
                metadata_path = output_path.with_suffix('.json')
                import json
                with open(metadata_path, 'w') as f:
                    json.dump({
                        "name": name,
                        "download_info": info,
                        "validation": validation,
                        "downloaded_at": pd.Timestamp.now().isoformat()
                    }, f, indent=2)
                
                return output_path
            else:
                print(f"  Validation failed: {validation.get('error', 'Unknown')}")
                return None
        
        return None
    
    def download_all(self, force: bool = False):
        """下载所有数据集"""
        results = {}
        
        for name in self.datasets.keys():
            path = self.download_dataset(name, force=force)
            results[name] = path
        
        # 打印总结
        print(f"\n{'='*60}")
        print("Download Summary")
        print(f"{'='*60}")
        
        for name, path in results.items():
            if path:
                print(f"✓ {name}: {path}")
            else:
                print(f"✗ {name}: Failed")
        
        return results


def main():
    import argparse
    
    parser = argparse.ArgumentParser(description="Download scIB benchmark datasets")
    parser.add_argument("--dataset", choices=["pancreas", "lung", "immune", "all"],
                       default="all", help="Dataset to download")
    parser.add_argument("--output-dir", type=Path, default=Path("data/scib_benchmark"))
    parser.add_argument("--force", action="store_true", help="Force re-download")
    
    args = parser.parse_args()
    
    downloader = SCIBDatasetDownloader(args.output_dir)
    
    if args.dataset == "all":
        downloader.download_all(force=args.force)
    else:
        downloader.download_dataset(args.dataset, force=args.force)


if __name__ == "__main__":
    main()
