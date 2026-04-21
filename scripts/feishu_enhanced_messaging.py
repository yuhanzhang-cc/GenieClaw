#!/usr/bin/env python3
"""
飞书增强消息系统
支持文本 + 卡片消息，用于实时进度追踪
"""

import json
import requests
from datetime import datetime
from pathlib import Path
from typing import Optional, Dict, List

class FeishuEnhancedMessaging:
    """飞书增强消息发送器"""
    
    def __init__(self, app_id: str = None, app_secret: str = None):
        self.workspace = Path("/home/cxsy2/.openclaw/workspace")
        self.config = self._load_config()
        
        # 使用默认账户配置
        default_account = self.config.get("accounts", {}).get("main", {})
        self.app_id = app_id or default_account.get("appId")
        self.app_secret = app_secret or default_account.get("appSecret")
        
        self.access_token = None
        self.token_expires = None
    
    def _load_config(self) -> dict:
        """加载飞书配置"""
        import subprocess
        try:
            result = subprocess.run(
                ["openclaw", "config", "get", "channels.feishu", "--json"],
                capture_output=True, text=True, timeout=10
            )
            return json.loads(result.stdout)
        except:
            return {}
    
    def _get_access_token(self) -> str:
        """获取飞书访问令牌"""
        if self.access_token and self.token_expires and datetime.now().timestamp() < self.token_expires:
            return self.access_token
        
        url = "https://open.feishu.cn/open-apis/auth/v3/tenant_access_token/internal"
        payload = {
            "app_id": self.app_id,
            "app_secret": self.app_secret
        }
        
        try:
            response = requests.post(url, json=payload, timeout=10)
            data = response.json()
            if data.get("code") == 0:
                self.access_token = data["tenant_access_token"]
                self.token_expires = datetime.now().timestamp() + data["expire"] - 60
                return self.access_token
        except Exception as e:
            print(f"[FeishuMessaging] 获取token失败: {e}")
        
        return None
    
    def send_text_card(self, user_id: str, text: str, title: str = "消息") -> bool:
        """发送文本卡片"""
        token = self._get_access_token()
        if not token:
            return False
        
        url = "https://open.feishu.cn/open-apis/im/v1/messages"
        headers = {"Authorization": f"Bearer {token}"}
        
        card = {
            "config": {"wide_screen_mode": True},
            "header": {
                "template": "blue",
                "title": {"tag": "plain_text", "content": title}
            },
            "elements": [
                {"tag": "div", "text": {"tag": "lark_md", "content": text}}
            ]
        }
        
        payload = {
            "receive_id": user_id,
            "msg_type": "interactive",
            "content": json.dumps(card)
        }
        
        try:
            response = requests.post(url, headers=headers, json=payload, timeout=10)
            return response.json().get("code") == 0
        except Exception as e:
            print(f"[FeishuMessaging] 发送失败: {e}")
            return False
    
    def send_progress_card(self, user_id: str, task_name: str, progress: int, 
                          status: str = "running", details: str = None) -> bool:
        """发送进度卡片"""
        token = self._get_access_token()
        if not token:
            return False
        
        url = "https://open.feishu.cn/open-apis/im/v1/messages"
        headers = {"Authorization": f"Bearer {token}"}
        
        # 状态颜色
        colors = {"running": "blue", "completed": "green", "failed": "red", "waiting": "grey"}
        emojis = {"running": "🔄", "completed": "✅", "failed": "❌", "waiting": "⏳"}
        
        # 进度条
        filled = int(progress / 10)
        bar = "█" * filled + "░" * (10 - filled)
        
        elements = [
            {"tag": "div", "text": {"tag": "lark_md", "content": f"**状态:** {emojis.get(status, '🔄')} {status.upper()}"}},
            {"tag": "div", "text": {"tag": "lark_md", "content": f"**进度:** {bar} {progress}%"}}
        ]
        
        if details:
            elements.append({"tag": "div", "text": {"tag": "lark_md", "content": f"**详情:**\n{details}"}})
        
        elements.append({
            "tag": "note",
            "elements": [{"tag": "plain_text", "content": f"更新时间: {datetime.now().strftime('%H:%M:%S')}"}]
        })
        
        card = {
            "config": {"wide_screen_mode": True},
            "header": {
                "template": colors.get(status, "blue"),
                "title": {"tag": "plain_text", "content": f"🔄 {task_name}"}
            },
            "elements": elements
        }
        
        payload = {
            "receive_id": user_id,
            "msg_type": "interactive",
            "content": json.dumps(card)
        }
        
        try:
            response = requests.post(url, headers=headers, json=payload, timeout=10)
            result = response.json()
            if result.get("code") != 0:
                print(f"[FeishuMessaging] 发送失败: {result}")
            return result.get("code") == 0
        except Exception as e:
            print(f"[FeishuMessaging] 发送失败: {e}")
            return False
    
    def send_result_card(self, user_id: str, task_name: str, summary: str, 
                        files: List[str] = None) -> bool:
        """发送结果卡片"""
        token = self._get_access_token()
        if not token:
            return False
        
        url = "https://open.feishu.cn/open-apis/im/v1/messages"
        headers = {"Authorization": f"Bearer {token}"}
        
        elements = [
            {"tag": "div", "text": {"tag": "lark_md", "content": f"**任务:** {task_name}"}},
            {"tag": "div", "text": {"tag": "lark_md", "content": f"**结果:**\n{summary}"}}
        ]
        
        if files:
            file_list = "\n".join([f"- `{f}`" for f in files])
            elements.append({"tag": "div", "text": {"tag": "lark_md", "content": f"**生成文件:**\n{file_list}"}})
        
        card = {
            "config": {"wide_screen_mode": True},
            "header": {
                "template": "green",
                "title": {"tag": "plain_text", "content": f"✅ {task_name} 完成"}
            },
            "elements": elements
        }
        
        payload = {
            "receive_id": user_id,
            "msg_type": "interactive",
            "content": json.dumps(card)
        }
        
        try:
            response = requests.post(url, headers=headers, json=payload, timeout=10)
            return response.json().get("code") == 0
        except Exception as e:
            print(f"[FeishuMessaging] 发送失败: {e}")
            return False
    
    def broadcast_progress(self, user_ids: List[str], task_name: str, progress: int,
                          status: str = "running", details: str = None) -> Dict[str, bool]:
        """广播进度到多个用户"""
        results = {}
        for user_id in user_ids:
            results[user_id] = self.send_progress_card(user_id, task_name, progress, status, details)
        return results


# 便捷函数
messaging = FeishuEnhancedMessaging()

def send_progress(user_id: str, task: str, progress: int, details: str = None):
    """发送进度"""
    return messaging.send_progress_card(user_id, task, progress, "running", details)

def send_complete(user_id: str, task: str, summary: str, files: List[str] = None):
    """发送完成"""
    return messaging.send_result_card(user_id, task, summary, files)

def broadcast_to_users(user_ids: List[str], task: str, progress: int, details: str = None):
    """广播到多个用户"""
    return messaging.broadcast_progress(user_ids, task, progress, "running", details)


if __name__ == "__main__":
    print("飞书增强消息系统已启动")
    print(f"App ID: {messaging.app_id}")
    print("\n可用功能:")
    print("- send_progress(user_id, task, progress, details)")
    print("- send_complete(user_id, task, summary, files)")
    print("- broadcast_to_users(user_ids, task, progress, details)")
