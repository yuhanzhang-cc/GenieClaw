#!/usr/bin/env python3
"""
训练监控器 - 实时跟踪训练进度和结果
"""

import sqlite3
import json
import time
from pathlib import Path
from datetime import datetime
import pandas as pd


class TrainingMonitor:
    """训练监控器"""
    
    def __init__(self, db_path: Path):
        self.db_path = db_path
    
    def get_stats(self) -> dict:
        """获取训练统计"""
        if not self.db_path.exists():
            return {"error": "Database not found"}
        
        conn = sqlite3.connect(self.db_path)
        
        try:
            # 总记录数
            df = pd.read_sql_query("SELECT * FROM experiences", conn)
            
            if len(df) == 0:
                return {"total_records": 0}
            
            # 解析performance JSON
            def parse_perf(p):
                try:
                    d = json.loads(p)
                    # Handle both 'total' and 'total_score' keys
                    total = d.get('total_score') or d.get('total', 0)
                    return total, d.get('batch_correction', 0), d.get('bio_conservation', 0)
                except:
                    return 0, 0, 0
            
            df[['total_score', 'batch_correction', 'bio_conservation']] = df['performance'].apply(
                lambda x: pd.Series(parse_perf(x))
            )
            
            stats = {
                "total_records": len(df),
                "unique_datasets": df['dataset_name'].nunique(),
                "methods": df['method'].value_counts().to_dict(),
                "avg_total_score": df['total_score'].mean(),
                "avg_batch_correction": df['batch_correction'].mean(),
                "avg_bio_conservation": df['bio_conservation'].mean(),
                "successful_runs": len(df[df['total_score'] > 0]),
                "failed_runs": len(df[df['total_score'] == 0]),
                "by_method": df.groupby('method')[['total_score', 'batch_correction', 'bio_conservation']].mean().to_dict()
            }
            
            return stats
        
        finally:
            conn.close()
    
    def print_report(self):
        """打印监控报告"""
        stats = self.get_stats()
        
        if "error" in stats:
            print(f"Error: {stats['error']}")
            return
        
        print(f"\n{'='*60}")
        print(f"Training Monitor Report - {datetime.now().strftime('%H:%M:%S')}")
        print(f"{'='*60}")
        print(f"Database: {self.db_path}")
        print(f"Total records: {stats['total_records']}")
        print(f"Unique datasets: {stats['unique_datasets']}")
        print(f"Successful runs: {stats['successful_runs']}")
        print(f"Failed runs: {stats['failed_runs']}")
        
        if stats['total_records'] > 0:
            print(f"\nScore Averages:")
            print(f"  Total Score: {stats['avg_total_score']:.3f}")
            print(f"  Batch Correction: {stats['avg_batch_correction']:.3f}")
            print(f"  Bio Conservation: {stats['avg_bio_conservation']:.3f}")
            
            print(f"\nBy Method:")
            for method, data in stats['by_method'].items():
                print(f"  {method}:")
                if isinstance(data, dict):
                    for metric, value in data.items():
                        print(f"    {metric}: {value:.3f}")
        
        print(f"{'='*60}\n")


def watch_training(db_path: Path, interval: int = 30):
    """持续监控训练"""
    monitor = TrainingMonitor(db_path)
    
    print(f"Watching {db_path}")
    print(f"Press Ctrl+C to stop\n")
    
    try:
        while True:
            monitor.print_report()
            time.sleep(interval)
    except KeyboardInterrupt:
        print("\nMonitoring stopped")


if __name__ == "__main__":
    import argparse
    
    parser = argparse.ArgumentParser(description="Monitor training progress")
    parser.add_argument("--db", type=Path, 
                       default=Path("data/scib_benchmark/smart_training.db"),
                       help="Path to training database")
    parser.add_argument("--watch", action="store_true",
                       help="Continuously watch training")
    parser.add_argument("--interval", type=int, default=30,
                       help="Watch interval in seconds")
    
    args = parser.parse_args()
    
    if args.watch:
        watch_training(args.db, args.interval)
    else:
        monitor = TrainingMonitor(args.db)
        monitor.print_report()
