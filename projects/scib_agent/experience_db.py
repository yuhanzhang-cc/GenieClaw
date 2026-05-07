#!/usr/bin/env python3
"""
Experience Database - 经验数据库
存储和管理数据集→方法→性能的经验记录
"""

import json
import sqlite3
import numpy as np
from datetime import datetime
from pathlib import Path
from typing import List, Dict, Any, Optional, Tuple
from dataclasses import dataclass, asdict
from dataset_profiler import DatasetFeatures


@dataclass
class ExperienceRecord:
    """单条经验记录"""
    id: Optional[int]
    dataset_name: str
    features: Dict[str, Any]  # DatasetFeatures 的字典形式
    method: str  # 'Harmony', 'scVI', 'Scanorama', 'BBKNN', 'No Integration'
    performance: Dict[str, float]  # scIB metrics
    runtime_seconds: float
    timestamp: str
    version: str = "1.0"
    notes: str = ""
    
    def to_dict(self) -> Dict[str, Any]:
        return {
            'id': self.id,
            'dataset_name': self.dataset_name,
            'features': self.features,
            'method': self.method,
            'performance': self.performance,
            'runtime_seconds': self.runtime_seconds,
            'timestamp': self.timestamp,
            'version': self.version,
            'notes': self.notes
        }


class ExperienceDB:
    """经验数据库管理器"""
    
    def __init__(self, db_path: str = "experiences.db"):
        self.db_path = Path(db_path)
        self._init_db()
    
    def _init_db(self):
        """初始化数据库"""
        conn = sqlite3.connect(self.db_path)
        cursor = conn.cursor()
        
        cursor.execute('''
            CREATE TABLE IF NOT EXISTS experiences (
                id INTEGER PRIMARY KEY AUTOINCREMENT,
                dataset_name TEXT NOT NULL,
                features TEXT NOT NULL,  -- JSON
                method TEXT NOT NULL,
                performance TEXT NOT NULL,  -- JSON
                runtime_seconds REAL,
                timestamp TEXT,
                version TEXT,
                notes TEXT
            )
        ''')
        
        # 创建索引加速查询
        cursor.execute('CREATE INDEX IF NOT EXISTS idx_method ON experiences(method)')
        cursor.execute('CREATE INDEX IF NOT EXISTS idx_dataset ON experiences(dataset_name)')
        
        conn.commit()
        conn.close()
    
    def add_experience(self, record: ExperienceRecord) -> int:
        """添加经验记录"""
        conn = sqlite3.connect(self.db_path)
        cursor = conn.cursor()
        
        cursor.execute('''
            INSERT INTO experiences 
            (dataset_name, features, method, performance, runtime_seconds, timestamp, version, notes)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?)
        ''', (
            record.dataset_name,
            json.dumps(record.features),
            record.method,
            json.dumps(record.performance),
            record.runtime_seconds,
            record.timestamp or datetime.now().isoformat(),
            record.version,
            record.notes
        ))
        
        record_id = cursor.lastrowid
        conn.commit()
        conn.close()
        
        return record_id
    
    def get_all_experiences(self) -> List[ExperienceRecord]:
        """获取所有经验"""
        conn = sqlite3.connect(self.db_path)
        cursor = conn.cursor()
        
        cursor.execute('SELECT * FROM experiences ORDER BY timestamp DESC')
        rows = cursor.fetchall()
        conn.close()
        
        return [self._row_to_record(row) for row in rows]
    
    def get_experiences_by_method(self, method: str) -> List[ExperienceRecord]:
        """按方法筛选经验"""
        conn = sqlite3.connect(self.db_path)
        cursor = conn.cursor()
        
        cursor.execute('SELECT * FROM experiences WHERE method = ?', (method,))
        rows = cursor.fetchall()
        conn.close()
        
        return [self._row_to_record(row) for row in rows]
    
    def get_experiences_by_dataset(self, dataset_name: str) -> List[ExperienceRecord]:
        """按数据集筛选经验"""
        conn = sqlite3.connect(self.db_path)
        cursor = conn.cursor()
        
        cursor.execute('SELECT * FROM experiences WHERE dataset_name = ?', (dataset_name,))
        rows = cursor.fetchall()
        conn.close()
        
        return [self._row_to_record(row) for row in rows]
    
    def _row_to_record(self, row: Tuple) -> ExperienceRecord:
        """数据库行转 ExperienceRecord"""
        return ExperienceRecord(
            id=row[0],
            dataset_name=row[1],
            features=json.loads(row[2]),
            method=row[3],
            performance=json.loads(row[4]),
            runtime_seconds=row[5],
            timestamp=row[6],
            version=row[7],
            notes=row[8]
        )
    
    def get_statistics(self) -> Dict[str, Any]:
        """获取数据库统计信息"""
        conn = sqlite3.connect(self.db_path)
        cursor = conn.cursor()
        
        # 总记录数
        cursor.execute('SELECT COUNT(*) FROM experiences')
        total = cursor.fetchone()[0]
        
        # 各方法记录数
        cursor.execute('SELECT method, COUNT(*) FROM experiences GROUP BY method')
        method_counts = dict(cursor.fetchall())
        
        # 数据集数量
        cursor.execute('SELECT COUNT(DISTINCT dataset_name) FROM experiences')
        dataset_count = cursor.fetchone()[0]
        
        conn.close()
        
        return {
            'total_records': total,
            'unique_datasets': dataset_count,
            'method_distribution': method_counts
        }
    
    def export_to_json(self, filepath: str):
        """导出为 JSON 备份"""
        experiences = self.get_all_experiences()
        data = [exp.to_dict() for exp in experiences]
        
        with open(filepath, 'w') as f:
            json.dump(data, f, indent=2)
    
    def import_from_json(self, filepath: str):
        """从 JSON 导入"""
        with open(filepath, 'r') as f:
            data = json.load(f)
        
        for item in data:
            record = ExperienceRecord(
                id=None,
                dataset_name=item['dataset_name'],
                features=item['features'],
                method=item['method'],
                performance=item['performance'],
                runtime_seconds=item['runtime_seconds'],
                timestamp=item['timestamp'],
                version=item['version'],
                notes=item['notes']
            )
            self.add_experience(record)


class SimilarityEngine:
    """相似度计算引擎"""
    
    def __init__(self, db: ExperienceDB):
        self.db = db
    
    def calculate_similarity(self, features1: DatasetFeatures, 
                            features2: DatasetFeatures) -> float:
        """计算两个数据集特征的相似度 (0-1)"""
        vec1 = features1.to_vector()
        vec2 = features2.to_vector()
        
        # 归一化
        vec1_norm = vec1 / (np.linalg.norm(vec1) + 1e-10)
        vec2_norm = vec2 / (np.linalg.norm(vec2) + 1e-10)
        
        # 余弦相似度
        cosine_sim = np.dot(vec1_norm, vec2_norm)
        
        # 映射到 0-1
        similarity = (cosine_sim + 1) / 2
        
        return float(similarity)
    
    def find_similar_datasets(self, query_features: DatasetFeatures, 
                             top_k: int = 5) -> List[Tuple[ExperienceRecord, float]]:
        """找到最相似的历史数据集"""
        all_experiences = self.db.get_all_experiences()
        
        if not all_experiences:
            return []
        
        # 计算相似度
        similarities = []
        for exp in all_experiences:
            # 从字典重建 DatasetFeatures
            f = DatasetFeatures(**exp.features)
            sim = self.calculate_similarity(query_features, f)
            similarities.append((exp, sim))
        
        # 排序并返回 top_k
        similarities.sort(key=lambda x: x[1], reverse=True)
        return similarities[:top_k]


def print_db_stats(db: ExperienceDB):
    """打印数据库统计"""
    stats = db.get_statistics()
    
    print("\n" + "="*60)
    print("📚 经验数据库统计")
    print("="*60)
    print(f"总记录数: {stats['total_records']}")
    print(f"唯一数据集: {stats['unique_datasets']}")
    print("\n方法分布:")
    for method, count in stats['method_distribution'].items():
        print(f"   {method}: {count}")
    print("="*60)


# 测试
if __name__ == "__main__":
    # 创建测试数据库
    db = ExperienceDB("test_experiences.db")
    
    # 添加测试记录
    test_record = ExperienceRecord(
        id=None,
        dataset_name="paul15_with_batch",
        features={
            'n_cells': 2730, 'n_genes': 3451, 'n_batches': 3, 'n_cell_types': 19,
            'batch_entropy': 1.098, 'batch_balance_score': 0.99,
            'cells_per_batch_mean': 910, 'cells_per_batch_std': 10,
            'cell_type_entropy': 2.89, 'cell_type_per_batch_mean': 15.3,
            'pcr_batch_r2': 0.45, 'batch_cell_type_overlap': 0.78,
            'sparsity': 0.92, 'mean_counts_per_cell': 2500,
            'median_genes_per_cell': 1200, 'feature_complexity': 0.35
        },
        method="Harmony",
        performance={
            'batch_correction': 0.903,
            'bio_conservation': 0.578,
            'total': 0.708
        },
        runtime_seconds=45.2,
        timestamp=datetime.now().isoformat(),
        notes="测试记录"
    )
    
    record_id = db.add_experience(test_record)
    print(f"✅ 添加记录 ID: {record_id}")
    
    # 打印统计
    print_db_stats(db)
    
    # 测试相似度引擎
    from dataset_profiler import DatasetProfiler
    import scanpy as sc
    
    adata = sc.read_h5ad('/home/cxsy2/.openclaw/workspace/data/scib_benchmark/paul15_with_batch.h5ad')
    profiler = DatasetProfiler(adata, batch_key='batch', label_key='paul15_clusters')
    features = profiler.profile()
    
    engine = SimilarityEngine(db)
    similar = engine.find_similar_datasets(features, top_k=3)
    
    print("\n🔍 最相似的数据集:")
    for exp, sim in similar:
        print(f"   {exp.dataset_name} ({exp.method}): 相似度 {sim:.3f}")
