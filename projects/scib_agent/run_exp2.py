#!/usr/bin/env python3
"""
执行实验2: 在数据集上运行整合方法收集训练数据

这是一个长时间运行的任务，会实时汇报进展
"""

import sys
import json
import scanpy as sc
from pathlib import Path
from datetime import datetime
from self_updating_agent import IntegrationRunner
from dataset_profiler import DatasetProfiler
from integrability_theory import ParetoAnalyzer

def log(message, level="INFO"):
    timestamp = datetime.now().strftime("%H:%M:%S")
    print(f"[{timestamp}] [{level}] {message}")
    sys.stdout.flush()

def main():
    work_dir = Path("/home/cxsy2/.openclaw/workspace/projects/scib_agent/autonomous_run")
    dataset_dir = work_dir / "datasets"
    
    log("="*70)
    log("开始执行实验2: 收集训练数据")
    log("="*70)
    
    # 检查数据集
    if not dataset_dir.exists():
        log("数据集目录不存在！", "ERROR")
        return
    
    dataset_files = list(dataset_dir.glob("*.h5ad"))
    log(f"发现 {len(dataset_files)} 个数据集")
    
    methods = ['No Integration', 'Harmony', 'scVI']
    runner = IntegrationRunner()
    
    all_results = []
    
    # 处理每个数据集
    for i, data_file in enumerate(dataset_files, 1):
        log(f"\n处理数据集 {i}/{len(dataset_files)}: {data_file.stem}")
        
        try:
            adata = sc.read_h5ad(data_file)
            
            # 提取特征
            try:
                profiler = DatasetProfiler(adata, batch_key='batch', label_key='cell_type')
                features = profiler.profile()
                log(f"  特征: n_cells={features.n_cells}, "
                    f"batch_r2={features.pcr_batch_r2:.3f}, "
                    f"overlap={features.batch_cell_type_overlap:.2f}")
            except Exception as e:
                log(f"  特征提取失败: {e}", "WARNING")
                features = None
            
            # 运行每种方法
            method_results = []
            for method in methods:
                log(f"  运行 {method}...", "PROGRESS")
                try:
                    perf, runtime = runner.run_method(adata, method, 'batch', 'cell_type')
                    
                    if not perf.get('failed') and not perf.get('skipped'):
                        result = {
                            "dataset": data_file.stem,
                            "method": method,
                            "batch_correction": perf.get('batch_correction', 0),
                            "bio_conservation": perf.get('bio_conservation', 0),
                            "total": perf.get('total', 0),
                            "runtime": runtime
                        }
                        method_results.append(result)
                        all_results.append(result)
                        log(f"    ✅ Batch={perf.get('batch_correction', 0):.3f}, "
                            f"Bio={perf.get('bio_conservation', 0):.3f}, "
                            f"Total={perf.get('total', 0):.3f} ({runtime:.1f}s)")
                    else:
                        log(f"    ⚠️ 跳过/失败", "WARNING")
                
                except Exception as e:
                    log(f"    ❌ 错误: {e}", "ERROR")
            
            # 计算该数据集的Pareto前沿
            if method_results:
                pareto = ParetoAnalyzer.compute_pareto_frontier(method_results)
                log(f"  Pareto前沿: {len(pareto)} 个点")
                for p in pareto:
                    log(f"    - {p.method}: Batch={p.batch_correction:.3f}, Bio={p.bio_conservation:.3f}")
        
        except Exception as e:
            log(f"处理 {data_file.stem} 失败: {e}", "ERROR")
    
    # 保存结果
    results_file = work_dir / "training_data.json"
    with open(results_file, "w") as f:
        json.dump(all_results, f, indent=2)
    
    log(f"\n{'='*70}")
    log(f"实验2完成！收集到 {len(all_results)} 条训练记录")
    log(f"结果保存到: {results_file}")
    log(f"{'='*70}")
    
    # 生成摘要
    if all_results:
        by_method = {}
        for r in all_results:
            m = r['method']
            if m not in by_method:
                by_method[m] = []
            by_method[m].append(r['total'])
        
        log("\n方法性能摘要:")
        for method, scores in by_method.items():
            avg_score = sum(scores) / len(scores)
            log(f"  {method}: 平均={avg_score:.3f}, 样本数={len(scores)}")

if __name__ == "__main__":
    main()
