#!/usr/bin/env python3
"""
自动化数据收集器 - 从公开资源批量获取单细胞数据集
"""

import requests
import json
import pandas as pd
from pathlib import Path
from typing import List, Dict, Optional
import scanpy as sc
import anndata


class DatasetCollector:
    """自动化数据集收集器"""
    
    def __init__(self, output_dir: Path = Path("data/collected_datasets")):
        self.output_dir = output_dir
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.catalog_path = output_dir / "dataset_catalog.json"
        self.catalog = self._load_catalog()
    
    def _load_catalog(self) -> Dict:
        """加载数据集目录"""
        if self.catalog_path.exists():
            with open(self.catalog_path) as f:
                return json.load(f)
        return {"datasets": [], "version": "1.0"}
    
    def _save_catalog(self):
        """保存数据集目录"""
        with open(self.catalog_path, 'w') as f:
            json.dump(self.catalog, f, indent=2)
    
    def add_dataset(self, 
                    name: str,
                    source: str,
                    url: str,
                    n_cells: int = None,
                    n_genes: int = None,
                    n_batches: int = None,
                    batch_key: str = None,
                    label_key: str = None,
                    description: str = "",
                    tags: List[str] = None):
        """添加数据集到目录"""
        dataset = {
            "name": name,
            "source": source,
            "url": url,
            "n_cells": n_cells,
            "n_genes": n_genes,
            "n_batches": n_batches,
            "batch_key": batch_key,
            "label_key": label_key,
            "description": description,
            "tags": tags or [],
            "local_path": None,
            "status": "registered"
        }
        
        # 检查是否已存在
        existing = [d for d in self.catalog["datasets"] if d["name"] == name]
        if existing:
            print(f"Dataset {name} already exists, updating...")
            idx = self.catalog["datasets"].index(existing[0])
            self.catalog["datasets"][idx] = dataset
        else:
            self.catalog["datasets"].append(dataset)
        
        self._save_catalog()
        return dataset
    
    def download_dataset(self, name: str, force: bool = False) -> Optional[Path]:
        """下载数据集"""
        dataset = self._get_dataset(name)
        if not dataset:
            print(f"Dataset {name} not found in catalog")
            return None
        
        local_path = self.output_dir / f"{name}.h5ad"
        
        if local_path.exists() and not force:
            print(f"Dataset {name} already downloaded at {local_path}")
            dataset["local_path"] = str(local_path)
            dataset["status"] = "downloaded"
            self._save_catalog()
            return local_path
        
        print(f"Downloading {name} from {dataset['source']}...")
        
        try:
            if dataset["source"] == "cellxgene":
                return self._download_cellxgene(dataset, local_path)
            elif dataset["source"] == "figshare":
                return self._download_figshare(dataset, local_path)
            elif dataset["source"] == "zenodo":
                return self._download_zenodo(dataset, local_path)
            else:
                return self._download_generic(dataset, local_path)
        except Exception as e:
            print(f"Error downloading {name}: {e}")
            dataset["status"] = f"error: {str(e)}"
            self._save_catalog()
            return None
    
    def _download_cellxgene(self, dataset: Dict, local_path: Path) -> Optional[Path]:
        """从CellXGene下载"""
        # 使用cellxgene-census API
        try:
            import cellxgene_census as cx
            
            census = cx.open_soma(census_version="stable")
            
            # 根据数据集名称或ID获取
            # 这里简化处理，实际使用时需要根据具体ID
            adata = cx.get_anndata(
                census=census,
                organism="Homo sapiens",
                obs_value_filter=dataset.get("filter", "")
            )
            
            adata.write_h5ad(local_path)
            
            dataset["local_path"] = str(local_path)
            dataset["status"] = "downloaded"
            self._save_catalog()
            
            return local_path
        except ImportError:
            print("cellxgene-census not installed, skipping CellXGene download")
            return None
    
    def _download_figshare(self, dataset: Dict, local_path: Path) -> Optional[Path]:
        """从Figshare下载"""
        url = dataset["url"]
        response = requests.get(url, stream=True, timeout=300)
        response.raise_for_status()
        
        with open(local_path, 'wb') as f:
            for chunk in response.iter_content(chunk_size=8192):
                f.write(chunk)
        
        dataset["local_path"] = str(local_path)
        dataset["status"] = "downloaded"
        self._save_catalog()
        
        return local_path
    
    def _download_zenodo(self, dataset: Dict, local_path: Path) -> Optional[Path]:
        """从Zenodo下载"""
        # Zenodo API
        url = dataset["url"]
        response = requests.get(url, stream=True, timeout=300)
        response.raise_for_status()
        
        with open(local_path, 'wb') as f:
            for chunk in response.iter_content(chunk_size=8192):
                f.write(chunk)
        
        dataset["local_path"] = str(local_path)
        dataset["status"] = "downloaded"
        self._save_catalog()
        
        return local_path
    
    def _download_generic(self, dataset: Dict, local_path: Path) -> Optional[Path]:
        """通用下载方法"""
        url = dataset["url"]
        response = requests.get(url, stream=True, timeout=300)
        response.raise_for_status()
        
        with open(local_path, 'wb') as f:
            for chunk in response.iter_content(chunk_size=8192):
                f.write(chunk)
        
        dataset["local_path"] = str(local_path)
        dataset["status"] = "downloaded"
        self._save_catalog()
        
        return local_path
    
    def _get_dataset(self, name: str) -> Optional[Dict]:
        """获取数据集信息"""
        for d in self.catalog["datasets"]:
            if d["name"] == name:
                return d
        return None
    
    def validate_dataset(self, name: str) -> Dict:
        """验证数据集质量"""
        dataset = self._get_dataset(name)
        if not dataset or not dataset.get("local_path"):
            return {"valid": False, "error": "Dataset not downloaded"}
        
        try:
            adata = sc.read_h5ad(dataset["local_path"])
            
            validation = {
                "valid": True,
                "n_cells": adata.n_obs,
                "n_genes": adata.n_vars,
                "has_batch_key": dataset.get("batch_key") in adata.obs.columns,
                "has_label_key": dataset.get("label_key") in adata.obs.columns,
                "obs_columns": list(adata.obs.columns),
                "var_columns": list(adata.var.columns),
            }
            
            # 检查批次信息
            if validation["has_batch_key"]:
                batch_key = dataset["batch_key"]
                batches = adata.obs[batch_key].unique()
                validation["n_batches"] = len(batches)
                validation["batch_distribution"] = adata.obs[batch_key].value_counts().to_dict()
            
            # 检查标签信息
            if validation["has_label_key"]:
                label_key = dataset["label_key"]
                validation["n_cell_types"] = adata.obs[label_key].nunique()
            
            dataset["validation"] = validation
            dataset["status"] = "validated"
            self._save_catalog()
            
            return validation
            
        except Exception as e:
            return {"valid": False, "error": str(e)}
    
    def list_datasets(self, status: str = None) -> pd.DataFrame:
        """列出所有数据集"""
        datasets = self.catalog["datasets"]
        if status:
            datasets = [d for d in datasets if d["status"] == status]
        return pd.DataFrame(datasets)
    
    def get_batch_for_training(self, n_datasets: int = 5) -> List[Path]:
        """获取一批可用于训练的数据集"""
        ready_datasets = [
            d for d in self.catalog["datasets"]
            if d.get("status") == "validated" and d.get("local_path")
        ]
        
        paths = []
        for d in ready_datasets[:n_datasets]:
            paths.append(Path(d["local_path"]))
        
        return paths


# 预定义的高质量数据集
PREMIUM_DATASETS = [
    {
        "name": "pancreas_scib",
        "source": "figshare",
        "url": "https://ndownloader.figshare.com/files/24539828",
        "n_cells": 16382,
        "n_genes": 18959,
        "n_batches": 4,
        "batch_key": "batch",
        "label_key": "cell_type",
        "description": "Pancreas dataset from scIB benchmark",
        "tags": ["pancreas", "human", "scib"]
    },
    {
        "name": "lung_atlas",
        "source": "cellxgene",
        "url": "census",
        "filter": "tissue_general == 'lung' and is_primary_data == True",
        "batch_key": "dataset_id",
        "label_key": "cell_type",
        "description": "Human lung atlas from CellXGene",
        "tags": ["lung", "human", "atlas"]
    },
    {
        "name": "immune_cell_atlas",
        "source": "cellxgene",
        "url": "census",
        "filter": "cell_type_ontology_term_id in ['CL:0000542', 'CL:0000236']",
        "batch_key": "dataset_id",
        "label_key": "cell_type",
        "description": "Immune cell atlas",
        "tags": ["immune", "human", "atlas"]
    },
    {
        "name": "mouse_brain_10x",
        "source": "10x_genomics",
        "url": "https://cf.10xgenomics.com/samples/cell-exp/6.0.0/Brain_3p_LT/Brain_3p_LT_filtered_feature_bc_matrix.h5",
        "batch_key": "batch",
        "label_key": "cell_type",
        "description": "Mouse brain 10x Genomics",
        "tags": ["brain", "mouse", "10x"]
    },
]


def initialize_premium_datasets(collector: DatasetCollector):
    """初始化高质量数据集目录"""
    for ds in PREMIUM_DATASETS:
        collector.add_dataset(**ds)
    print(f"Added {len(PREMIUM_DATASETS)} premium datasets to catalog")


if __name__ == "__main__":
    import argparse
    
    parser = argparse.ArgumentParser(description="Auto dataset collector")
    parser.add_argument("--init", action="store_true", help="Initialize with premium datasets")
    parser.add_argument("--list", action="store_true", help="List all datasets")
    parser.add_argument("--download", type=str, help="Download specific dataset")
    parser.add_argument("--validate", type=str, help="Validate specific dataset")
    parser.add_argument("--download-all", action="store_true", help="Download all registered datasets")
    
    args = parser.parse_args()
    
    collector = DatasetCollector()
    
    if args.init:
        initialize_premium_datasets(collector)
    
    if args.list:
        df = collector.list_datasets()
        print(df.to_string())
    
    if args.download:
        collector.download_dataset(args.download)
    
    if args.validate:
        result = collector.validate_dataset(args.validate)
        print(json.dumps(result, indent=2))
    
    if args.download_all:
        for ds in collector.catalog["datasets"]:
            if ds["status"] == "registered":
                print(f"\nDownloading {ds['name']}...")
                collector.download_dataset(ds["name"])
