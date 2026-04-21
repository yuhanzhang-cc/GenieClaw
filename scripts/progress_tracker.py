#!/usr/bin/env python3
"""
进度追踪器
自动追踪工具调用并发送进度到飞书
"""

import json
import time
from datetime import datetime
from pathlib import Path
from typing import List, Callable
from functools import wraps

class ProgressTracker:
    """进度追踪器 - 自动发送进度更新"""
    
    def __init__(self):
        self.workspace = Path("/home/cxsy2/.openclaw/workspace")
        self.active_users_file = self.workspace / "memory" / "active_feishu_users.json"
        self.active_users = self._load_active_users()
        
        # 延迟导入，避免循环依赖
        self.messaging = None
    
    def _load_active_users(self) -> List[str]:
        """加载活跃用户列表"""
        if self.active_users_file.exists():
            with open(self.active_users_file, 'r', encoding='utf-8') as f:
                return json.load(f)
        return []
    
    def _save_active_users(self):
        """保存活跃用户列表"""
        with open(self.active_users_file, 'w', encoding='utf-8') as f:
            json.dump(self.active_users, f, ensure_ascii=False, indent=2)
    
    def _get_messaging(self):
        """延迟初始化 messaging"""
        if self.messaging is None:
            from feishu_enhanced_messaging import FeishuEnhancedMessaging
            self.messaging = FeishuEnhancedMessaging()
        return self.messaging
    
    def register_user(self, user_id: str):
        """注册用户接收进度"""
        if user_id not in self.active_users:
            self.active_users.append(user_id)
            self._save_active_users()
            print(f"[ProgressTracker] 用户已注册: {user_id}")
    
    def unregister_user(self, user_id: str):
        """取消用户注册"""
        if user_id in self.active_users:
            self.active_users.remove(user_id)
            self._save_active_users()
    
    def report_progress(self, task_name: str, progress: int, details: str = None):
        """报告进度到所有注册用户"""
        if not self.active_users:
            return
        
        try:
            messaging = self._get_messaging()
            for user_id in self.active_users:
                messaging.send_progress_card(user_id, task_name, progress, "running", details)
        except Exception as e:
            print(f"[ProgressTracker] 发送进度失败: {e}")
    
    def report_complete(self, task_name: str, summary: str, files: List[str] = None):
        """报告任务完成"""
        if not self.active_users:
            return
        
        try:
            messaging = self._get_messaging()
            for user_id in self.active_users:
                messaging.send_result_card(user_id, task_name, summary, files)
        except Exception as e:
            print(f"[ProgressTracker] 发送完成通知失败: {e}")
    
    def report_error(self, task_name: str, error: str, suggestion: str = None):
        """报告错误"""
        if not self.active_users:
            return
        
        try:
            messaging = self._get_messaging()
            details = f"**错误:** {error}"
            if suggestion:
                details += f"\n**建议:** {suggestion}"
            
            for user_id in self.active_users:
                messaging.send_progress_card(user_id, task_name, 0, "failed", details)
        except Exception as e:
            print(f"[ProgressTracker] 发送错误通知失败: {e}")


# 装饰器
def track_progress(task_name: str, steps: int = 1):
    """追踪函数进度的装饰器"""
    def decorator(func: Callable):
        @wraps(func)
        def wrapper(*args, **kwargs):
            tracker = ProgressTracker()
            
            # 开始
            tracker.report_progress(task_name, 0, "开始执行...")
            
            try:
                # 执行函数
                result = func(*args, **kwargs)
                
                # 完成
                tracker.report_complete(task_name, "执行成功")
                return result
                
            except Exception as e:
                # 错误
                tracker.report_error(task_name, str(e))
                raise
        
        return wrapper
    return decorator


# 全局追踪器实例
tracker = ProgressTracker()

def register_user(user_id: str):
    """注册用户"""
    tracker.register_user(user_id)

def report_progress(task_name: str, progress: int, details: str = None):
    """报告进度"""
    tracker.report_progress(task_name, progress, details)

def report_complete(task_name: str, summary: str, files: List[str] = None):
    """报告完成"""
    tracker.report_complete(task_name, summary, files)

def report_error(task_name: str, error: str, suggestion: str = None):
    """报告错误"""
    tracker.report_error(task_name, error, suggestion)


if __name__ == "__main__":
    print("进度追踪器已启动")
    print(f"当前注册用户: {tracker.active_users}")
    print("\n使用方法:")
    print("1. register_user('user_id') - 注册用户")
    print("2. report_progress('任务名', 50, '进行中...')")
    print("3. report_complete('任务名', '完成', ['file1.txt'])")
