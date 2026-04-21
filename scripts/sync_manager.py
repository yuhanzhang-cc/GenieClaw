#!/usr/bin/env python3
"""
双向同步管理器
管理 Control Panel 和 Feishu 之间的消息同步
"""

import json
import time
from datetime import datetime
from pathlib import Path
from typing import Optional, List, Dict

class SyncManager:
    """消息同步管理器"""
    
    def __init__(self):
        self.workspace = Path("/home/cxsy2/.openclaw/workspace")
        self.sync_dir = self.workspace / "memory" / "sync"
        self.sync_dir.mkdir(parents=True, exist_ok=True)
        
        self.sync_state_file = self.sync_dir / "sync_state.json"
        self.pending_file = self.sync_dir / "pending_messages.json"
        
        # 加载状态
        self.state = self._load_state()
    
    def _load_state(self) -> dict:
        """加载同步状态"""
        if self.sync_state_file.exists():
            with open(self.sync_state_file, 'r', encoding='utf-8') as f:
                return json.load(f)
        return {
            "last_sync_control_ui": None,
            "last_sync_feishu": None,
            "sync_enabled": True,
            "bidirectional": True
        }
    
    def _save_state(self):
        """保存同步状态"""
        with open(self.sync_state_file, 'w', encoding='utf-8') as f:
            json.dump(self.state, f, ensure_ascii=False, indent=2)
    
    def record_message(self, source: str, role: str, content: str, metadata: dict = None):
        """
        记录消息并标记需要同步
        
        Args:
            source: 'control-ui' 或 'feishu'
            role: 'user' 或 'assistant'
            content: 消息内容
            metadata: 元数据
        """
        message = {
            "id": f"{source}_{int(time.time() * 1000)}",
            "source": source,
            "role": role,
            "content": content,
            "timestamp": datetime.now().isoformat(),
            "synced_to_control_ui": source == "control-ui",
            "synced_to_feishu": source == "feishu",
            "metadata": metadata or {}
        }
        
        # 添加到待同步队列
        pending = self._load_pending()
        pending.append(message)
        self._save_pending(pending)
        
        return message
    
    def get_pending_messages(self, target: str) -> List[dict]:
        """
        获取需要同步到目标的消息
        
        Args:
            target: 'control-ui' 或 'feishu'
        """
        pending = self._load_pending()
        
        if target == "control-ui":
            return [m for m in pending if not m.get("synced_to_control_ui")]
        elif target == "feishu":
            return [m for m in pending if not m.get("synced_to_feishu")]
        
        return []
    
    def mark_synced(self, message_id: str, target: str):
        """标记消息已同步"""
        pending = self._load_pending()
        
        for msg in pending:
            if msg["id"] == message_id:
                if target == "control-ui":
                    msg["synced_to_control_ui"] = True
                elif target == "feishu":
                    msg["synced_to_feishu"] = True
        
        # 清理已完全同步的消息
        pending = [m for m in pending if not (m.get("synced_to_control_ui") and m.get("synced_to_feishu"))]
        
        self._save_pending(pending)
        
        # 更新状态
        self.state[f"last_sync_{target}"] = datetime.now().isoformat()
        self._save_state()
    
    def enable_sync(self, bidirectional: bool = True):
        """启用同步"""
        self.state["sync_enabled"] = True
        self.state["bidirectional"] = bidirectional
        self._save_state()
    
    def disable_sync(self):
        """禁用同步"""
        self.state["sync_enabled"] = False
        self._save_state()
    
    def is_sync_enabled(self) -> bool:
        """检查同步是否启用"""
        return self.state.get("sync_enabled", True)
    
    def get_sync_status(self) -> dict:
        """获取同步状态"""
        pending = self._load_pending()
        
        return {
            "enabled": self.state.get("sync_enabled", True),
            "bidirectional": self.state.get("bidirectional", True),
            "last_sync_control_ui": self.state.get("last_sync_control_ui"),
            "last_sync_feishu": self.state.get("last_sync_feishu"),
            "pending_count": len(pending),
            "pending_to_control_ui": len([m for m in pending if not m.get("synced_to_control_ui")]),
            "pending_to_feishu": len([m for m in pending if not m.get("synced_to_feishu")])
        }
    
    def _load_pending(self) -> List[dict]:
        """加载待同步消息"""
        if self.pending_file.exists():
            with open(self.pending_file, 'r', encoding='utf-8') as f:
                return json.load(f)
        return []
    
    def _save_pending(self, pending: List[dict]):
        """保存待同步消息"""
        with open(self.pending_file, 'w', encoding='utf-8') as f:
            json.dump(pending, f, ensure_ascii=False, indent=2)


# 便捷函数
sync_manager = SyncManager()

def record_control_ui_message(role: str, content: str, metadata: dict = None):
    """记录 Control UI 消息"""
    return sync_manager.record_message("control-ui", role, content, metadata)

def record_feishu_message(role: str, content: str, metadata: dict = None):
    """记录 Feishu 消息"""
    return sync_manager.record_message("feishu", role, content, metadata)

def get_sync_status():
    """获取同步状态"""
    return sync_manager.get_sync_status()


if __name__ == "__main__":
    print("双向同步管理器已启动")
    print(f"同步状态: {json.dumps(get_sync_status(), ensure_ascii=False, indent=2)}")
