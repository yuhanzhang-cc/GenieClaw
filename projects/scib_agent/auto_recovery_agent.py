#!/usr/bin/env python3
"""
Auto Recovery Agent - 自动恢复Agent

职责：
1. 监控主进程状态
2. 检测到故障时自动重启
3. 记录故障原因和恢复动作
4. 调整策略避免重复失败

这是一个守护进程，应该持续运行
"""

import os
import sys
import time
import json
import subprocess
import signal
from pathlib import Path
from datetime import datetime

class AutoRecoveryAgent:
    """自动恢复Agent"""
    
    def __init__(self, work_dir="/home/cxsy2/.openclaw/workspace/projects/scib_agent/autonomous_run"):
        self.work_dir = Path(work_dir)
        self.work_dir.mkdir(exist_ok=True)
        
        self.status_file = self.work_dir / "recovery_status.json"
        self.log_file = self.work_dir / "recovery_log.md"
        
        self.current_task = None
        self.failure_count = 0
        self.max_retries = 3
        
        self._load_status()
    
    def _load_status(self):
        """加载恢复状态"""
        if self.status_file.exists():
            with open(self.status_file) as f:
                status = json.load(f)
                self.failure_count = status.get("failure_count", 0)
                self.current_task = status.get("current_task")
    
    def _save_status(self):
        """保存恢复状态"""
        status = {
            "failure_count": self.failure_count,
            "current_task": self.current_task,
            "last_update": datetime.now().isoformat()
        }
        with open(self.status_file, "w") as f:
            json.dump(status, f, indent=2)
    
    def _log(self, message, level="INFO"):
        """记录日志"""
        timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        log_line = f"[{timestamp}] [{level}] {message}\n"
        
        print(log_line.strip())
        with open(self.log_file, "a") as f:
            f.write(log_line)
    
    def check_process(self, pid=None):
        """检查进程是否运行"""
        if pid is None:
            # 尝试从pid文件读取
            pid_file = self.work_dir / "current_pid.txt"
            if pid_file.exists():
                with open(pid_file) as f:
                    pid = int(f.read().strip())
            else:
                return False
        
        try:
            os.kill(pid, 0)
            return True
        except (OSError, ProcessLookupError):
            return False
    
    def detect_failure_reason(self):
        """检测失败原因"""
        # 检查日志文件
        log_files = list(self.work_dir.glob("*.log"))
        if not log_files:
            return "unknown", "无日志文件"
        
        latest_log = max(log_files, key=lambda p: p.stat().st_mtime)
        with open(latest_log) as f:
            content = f.read()
        
        # 检测常见错误模式
        if "MemoryError" in content or "Killed" in content:
            return "memory", "内存不足"
        elif "timeout" in content.lower():
            return "timeout", "运行超时"
        elif "SIGKILL" in content:
            return "sigkill", "被系统终止（可能是资源限制）"
        elif "Error" in content or "Exception" in content:
            return "error", "程序错误"
        else:
            return "unknown", "原因不明"
    
    def adjust_strategy(self, failure_reason):
        """根据失败原因调整策略"""
        strategies = {
            "memory": {
                "action": "reduce_batch",
                "description": "减少同时处理的数据集数量",
                "modification": "一次只处理1个数据集，而不是全部"
            },
            "timeout": {
                "action": "reduce_scope",
                "description": "减少方法数量",
                "modification": "只运行No Integration和Harmony，跳过scVI"
            },
            "sigkill": {
                "action": "reduce_scope",
                "description": "减少计算量",
                "modification": "减少数据集数量，只选关键变体"
            },
            "error": {
                "action": "fix_bug",
                "description": "修复程序错误",
                "modification": "检查代码并修复"
            },
            "unknown": {
                "action": "retry",
                "description": "简单重试",
                "modification": "不做修改，直接重试"
            }
        }
        
        return strategies.get(failure_reason, strategies["unknown"])
    
    def restart_task(self, strategy):
        """根据策略重启任务"""
        self._log(f"使用策略: {strategy['action']} - {strategy['description']}")
        
        # 根据策略选择不同的执行方式
        if strategy["action"] == "reduce_batch":
            # 分批处理
            return self._run_batch_mode()
        elif strategy["action"] == "reduce_scope":
            # 减少方法数
            return self._run_reduced_mode()
        else:
            # 标准重试
            return self._run_standard_mode()
    
    def _run_batch_mode(self):
        """分批处理模式"""
        self._log("启动分批处理模式")
        
        # 只处理剩余的数据集
        dataset_dir = self.work_dir / "datasets"
        datasets = list(dataset_dir.glob("*.h5ad"))
        
        # 检查哪些已经处理过
        training_file = self.work_dir / "training_data.json"
        processed = set()
        if training_file.exists():
            with open(training_file) as f:
                data = json.load(f)
                for record in data:
                    processed.add(record["dataset"])
        
        remaining = [d for d in datasets if d.stem not in processed]
        
        if not remaining:
            self._log("所有数据集已处理完成！", "SUCCESS")
            return True
        
        # 只处理下一个数据集
        next_dataset = remaining[0]
        self._log(f"处理下一个数据集: {next_dataset.stem}")
        
        # 启动单数据集处理
        cmd = [
            "python3", 
            "/home/cxsy2/.openclaw/workspace/projects/scib_agent/run_single_dataset.py",
            str(next_dataset),
            str(self.work_dir / "training_data.json")
        ]
        
        return self._start_process(cmd)
    
    def _run_reduced_mode(self):
        """减少方法数模式"""
        self._log("启动减少方法数模式（跳过scVI）")
        
        # 修改环境变量或参数，只运行2种方法
        os.environ["QUICK_MODE"] = "1"
        return self._run_batch_mode()
    
    def _run_standard_mode(self):
        """标准模式"""
        self._log("启动标准模式")
        
        cmd = [
            "python3",
            "/home/cxsy2/.openclaw/workspace/projects/scib_agent/run_exp2.py"
        ]
        
        return self._start_process(cmd)
    
    def _start_process(self, cmd):
        """启动进程"""
        try:
            process = subprocess.Popen(
                cmd,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                cwd="/home/cxsy2/.openclaw/workspace/projects/scib_agent"
            )
            
            # 保存PID
            with open(self.work_dir / "current_pid.txt", "w") as f:
                f.write(str(process.pid))
            
            self._log(f"进程已启动，PID: {process.pid}")
            return process.pid
            
        except Exception as e:
            self._log(f"启动失败: {e}", "ERROR")
            return None
    
    def run(self, check_interval=60):
        """
        主监控循环
        
        Args:
            check_interval: 检查间隔（秒）
        """
        self._log("="*70)
        self._log("🤖 Auto Recovery Agent 启动")
        self._log("="*70)
        
        while True:
            # 检查当前进程状态
            if self.check_process():
                self._log("✅ 主进程运行正常")
            else:
                self._log("⚠️ 主进程未运行，检测失败原因...", "WARNING")
                
                # 检测失败原因
                reason, description = self.detect_failure_reason()
                self._log(f"检测到失败: {reason} - {description}")
                
                # 增加失败计数
                self.failure_count += 1
                self._save_status()
                
                if self.failure_count > self.max_retries:
                    self._log(f"❌ 失败次数超过{self.max_retries}次，停止自动恢复", "ERROR")
                    self._log("请人工检查并解决问题")
                    break
                
                # 调整策略并重启
                strategy = self.adjust_strategy(reason)
                pid = self.restart_task(strategy)
                
                if pid:
                    self._log(f"🔄 任务已重启 (尝试 {self.failure_count}/{self.max_retries})")
                else:
                    self._log("❌ 重启失败", "ERROR")
            
            # 等待下次检查
            time.sleep(check_interval)


if __name__ == "__main__":
    agent = AutoRecoveryAgent()
    agent.run(check_interval=30)  # 每30秒检查一次
