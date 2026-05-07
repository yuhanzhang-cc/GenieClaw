#!/usr/bin/env python3
"""
自动汇报器 - 定时检查并汇报训练进度
"""

import time
import json
import sqlite3
from pathlib import Path
from datetime import datetime
import subprocess


class AutoReporter:
    """自动汇报器"""
    
    def __init__(self, 
                 db_path: Path = Path("data/scib_benchmark/augmented_training_20260429.db"),
                 report_interval: int = 1800):  # 30分钟
        self.db_path = db_path
        self.report_interval = report_interval
        self.last_count = 0
        self.start_time = datetime.now()
    
    def get_training_stats(self) -> dict:
        """获取训练统计"""
        if not self.db_path.exists():
            return {"error": "Database not found"}
        
        conn = sqlite3.connect(self.db_path)
        cursor = conn.cursor()
        
        try:
            # 总记录数
            cursor.execute("SELECT COUNT(*) FROM experiences")
            total = cursor.fetchone()[0]
            
            # 按方法统计
            cursor.execute("SELECT method, COUNT(*) FROM experiences GROUP BY method")
            by_method = dict(cursor.fetchall())
            
            # 数据集数量
            cursor.execute("SELECT COUNT(DISTINCT dataset_name) FROM experiences")
            n_datasets = cursor.fetchone()[0]
            
            # 计算速度
            elapsed = (datetime.now() - self.start_time).total_seconds()
            speed = total / elapsed * 3600 if elapsed > 0 else 0  # 每小时
            
            # 预计剩余时间
            remaining_runs = 1296 - total  # 估计总运行数
            eta_hours = remaining_runs / speed if speed > 0 else 999
            
            return {
                "total_records": total,
                "datasets_covered": n_datasets,
                "by_method": by_method,
                "elapsed_hours": elapsed / 3600,
                "speed_per_hour": speed,
                "eta_hours": eta_hours,
                "progress_pct": total / 1296 * 100
            }
        
        finally:
            conn.close()
    
    def generate_report(self) -> str:
        """生成汇报文本"""
        stats = self.get_training_stats()
        
        if "error" in stats:
            return f"Error: {stats['error']}"
        
        report = f"""
🔄 **训练进度汇报** ({datetime.now().strftime('%H:%M')})

**总体进度**: {stats['progress_pct']:.1f}% ({stats['total_records']}/~1296)
**数据集覆盖**: {stats['datasets_covered']}/648
**运行时间**: {stats['elapsed_hours']:.1f}小时
**处理速度**: {stats['speed_per_hour']:.0f}次/小时
**预计剩余**: {stats['eta_hours']:.1f}小时

**方法分布**:
"""
        for method, count in stats['by_method'].items():
            report += f"  - {method}: {count}\n"
        
        # 检查是否有新进展
        new_records = stats['total_records'] - self.last_count
        if new_records > 0:
            report += f"\n📈 新增记录: {new_records} (上次汇报后)"
        
        self.last_count = stats['total_records']
        
        return report
    
    def run(self):
        """运行自动汇报循环"""
        print(f"AutoReporter started at {self.start_time.strftime('%H:%M:%S')}")
        print(f"Report interval: {self.report_interval/60:.0f} minutes")
        print(f"Database: {self.db_path}\n")
        
        while True:
            report = self.generate_report()
            print(report)
            
            # 保存到文件
            report_file = Path("/tmp/training_report.txt")
            with open(report_file, 'w') as f:
                f.write(report)
            
            # 检查是否完成
            stats = self.get_training_stats()
            if stats.get('progress_pct', 0) >= 99:
                print("\n✅ Training complete!")
                break
            
            time.sleep(self.report_interval)


def main():
    import argparse
    
    parser = argparse.ArgumentParser(description="Auto training reporter")
    parser.add_argument("--db", type=Path,
                       default=Path("data/scib_benchmark/augmented_training_20260429.db"))
    parser.add_argument("--interval", type=int, default=1800,
                       help="Report interval in seconds (default: 1800 = 30min)")
    
    args = parser.parse_args()
    
    reporter = AutoReporter(args.db, args.interval)
    reporter.run()


if __name__ == "__main__":
    main()
