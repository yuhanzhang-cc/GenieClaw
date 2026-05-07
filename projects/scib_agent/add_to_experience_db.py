#!/usr/bin/env python3
"""
将 Pancreas Benchmark 结果加入经验数据库
"""

import json
import sys
from pathlib import Path
from datetime import datetime

# 导入我们的模块
from dataset_profiler import DatasetProfiler, DatasetFeatures
from experience_db import ExperienceDB, ExperienceRecord
from self_updating_agent import TrainingResult

def load_benchmark_results():
    """加载 benchmark 结果"""
    results_file = Path('/home/cxsy2/.openclaw/workspace/projects/scib_agent/pancreas_benchmark/full_results.json')
    
    with open(results_file) as f:
        data = json.load(f)
    
    return data

def add_to_experience_db():
    """将结果加入经验数据库"""
    print("=" * 70)
    print("将 Pancreas Benchmark 结果加入经验数据库")
    print("=" * 70)
    
    # 加载结果
    data = load_benchmark_results()
    
    # 初始化数据库
    db = ExperienceDB('/home/cxsy2/.openclaw/workspace/projects/scib_agent/pancreas_experiences.db')
    
    dataset_name = data['dataset']
    features_dict = data['features']
    
    print(f"\n数据集: {dataset_name}")
    print(f"细胞数: {data['n_cells']:,}")
    print(f"批次数: {data['n_batches']}")
    print(f"细胞类型数: {data['n_cell_types']}")
    
    added_count = 0
    
    print(f"\n添加经验记录...")
    print("-" * 70)
    
    for result in data['results']:
        method = result['method']
        success = result['success']
        performance = result['performance']
        runtime = result['runtime']
        error = result['error']
        
        if not success:
            print(f"  ⚠️  {method}: 跳过 (失败: {error[:50] if error else 'Unknown'}...)")
            continue
        
        # 创建经验记录
        record = ExperienceRecord(
            id=None,  # 数据库自动生成
            dataset_name=dataset_name,
            features=features_dict,
            method=method,
            performance=performance,
            runtime_seconds=runtime,
            timestamp=datetime.now().isoformat(),
            version="1.0",
            notes=f"Pancreas benchmark - {method}"
        )
        
        # 添加到数据库
        record_id = db.add_experience(record)
        added_count += 1
        
        print(f"  ✅ {method}: Total={performance.get('total', 0):.3f}, ID={record_id}")
    
    print("-" * 70)
    print(f"\n成功添加 {added_count} 条经验记录")
    
    # 显示数据库统计
    stats = db.get_statistics()
    print(f"\n数据库统计:")
    print(f"  总记录数: {stats['total_experiences']}")
    print(f"  数据集数: {stats['unique_datasets']}")
    print(f"  方法数: {stats['unique_methods']}")
    print(f"  方法分布: {stats['method_distribution']}")
    
    # 导出为 JSON 备份
    export_file = Path('/home/cxsy2/.openclaw/workspace/projects/scib_agent/pancreas_experiences_export.json')
    db.export_to_json(str(export_file))
    print(f"\n已导出备份: {export_file}")
    
    return added_count

if __name__ == '__main__':
    add_to_experience_db()
