#!/usr/bin/env python3
"""
实时监控面板 - 追踪自主科研进展
"""

import time
import json
from pathlib import Path
from datetime import datetime

def check_status():
    """检查当前研究状态"""
    work_dir = Path("autonomous_run")
    
    status = {
        "timestamp": datetime.now().strftime("%H:%M:%S"),
        "running": False,
        "current_task": None,
        "datasets_generated": 0,
        "experiments_completed": 0,
        "discoveries": 0,
        "last_log": None
    }
    
    # 检查进程
    pid_file = work_dir / "pid.txt"
    if pid_file.exists():
        with open(pid_file) as f:
            pid = f.read().strip()
        # 检查进程是否存在
        import subprocess
        result = subprocess.run(["ps", "-p", pid], capture_output=True)
        status["running"] = result.returncode == 0
        status["pid"] = pid
    
    # 检查数据集
    dataset_dir = work_dir / "datasets"
    if dataset_dir.exists():
        status["datasets_generated"] = len(list(dataset_dir.glob("*.h5ad")))
    
    # 检查实验结果
    result_files = list(work_dir.glob("exp_*_result.json"))
    status["experiments_completed"] = len(result_files)
    
    # 检查发现
    state_file = work_dir / "research_state.json"
    if state_file.exists():
        with open(state_file) as f:
            state = json.load(f)
            status["discoveries"] = len(state.get("discoveries", []))
            status["current_phase"] = state.get("phase", "unknown")
    
    # 读取最新日志
    log_files = list(work_dir.glob("session_log_*.log"))
    if log_files:
        latest_log = max(log_files, key=lambda p: p.stat().st_mtime)
        with open(latest_log) as f:
            lines = f.readlines()
            # 获取最后5行非空行
            status["last_log"] = [l.strip() for l in lines[-5:] if l.strip()]
    
    return status

def print_dashboard(status):
    """打印监控面板"""
    print("\n" + "="*70)
    print(f"🧬 自主科研监控面板 - {status['timestamp']}")
    print("="*70)
    
    print(f"\n📊 状态概览:")
    print(f"  进程运行: {'✅ 是' if status['running'] else '❌ 否'}")
    if status.get('pid'):
        print(f"  PID: {status['pid']}")
    print(f"  当前阶段: {status.get('current_phase', 'unknown')}")
    
    print(f"\n📈 进展统计:")
    print(f"  数据集生成: {status['datasets_generated']}")
    print(f"  实验完成: {status['experiments_completed']}")
    print(f"  重要发现: {status['discoveries']}")
    
    if status.get('last_log'):
        print(f"\n📝 最新日志:")
        for line in status['last_log']:
            print(f"  {line}")
    
    print("\n" + "="*70)

if __name__ == "__main__":
    import sys
    
    if len(sys.argv) > 1 and sys.argv[1] == "--watch":
        # 持续监控模式
        print("🔍 启动持续监控（每30秒刷新）...")
        print("按 Ctrl+C 停止\n")
        try:
            while True:
                status = check_status()
                print_dashboard(status)
                time.sleep(30)
        except KeyboardInterrupt:
            print("\n监控已停止")
    else:
        # 单次检查
        status = check_status()
        print_dashboard(status)
