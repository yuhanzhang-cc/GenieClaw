#!/usr/bin/env python3
"""
Feishu 进度卡片系统
在飞书中显示任务进度、状态和结果
"""

import json
import requests
from datetime import datetime
from pathlib import Path

class FeishuProgressCard:
    """飞书进度卡片管理器"""
    
    def __init__(self, webhook_url=None):
        self.webhook_url = webhook_url
        self.workspace = Path("/home/cxsy2/.openclaw/workspace")
        self.cards_dir = self.workspace / "memory" / "feishu_cards"
        self.cards_dir.mkdir(parents=True, exist_ok=True)
    
    def create_progress_card(self, task_name, status="running", progress=0, details=None):
        """创建进度卡片"""
        card = {
            "config": {"wide_screen_mode": True},
            "header": {
                "template": self._get_status_color(status),
                "title": {
                    "tag": "plain_text",
                    "content": f"🔄 {task_name}"
                }
            },
            "elements": [
                {
                    "tag": "div",
                    "text": {
                        "tag": "lark_md",
                        "content": f"**状态:** {self._get_status_emoji(status)} {status.upper()}"
                    }
                },
                {
                    "tag": "div",
                    "text": {
                        "tag": "lark_md",
                        "content": f"**进度:** {self._render_progress_bar(progress)}"
                    }
                }
            ]
        }
        
        if details:
            card["elements"].append({
                "tag": "div",
                "text": {
                    "tag": "lark_md",
                    "content": f"**详情:**\n{details}"
                }
            })
        
        # 添加时间戳
        card["elements"].append({
            "tag": "note",
            "elements": [
                {
                    "tag": "plain_text",
                    "content": f"更新时间: {datetime.now().strftime('%H:%M:%S')}"
                }
            ]
        })
        
        return card
    
    def create_result_card(self, task_name, result_summary, files=None, logs=None):
        """创建结果展示卡片"""
        elements = [
            {
                "tag": "div",
                "text": {
                    "tag": "lark_md",
                    "content": f"**任务:** {task_name}\n**状态:** ✅ 完成"
                }
            },
            {
                "tag": "div",
                "text": {
                    "tag": "lark_md",
                    "content": f"**结果:**\n{result_summary}"
                }
            }
        ]
        
        if files:
            file_list = "\n".join([f"- {f}" for f in files])
            elements.append({
                "tag": "div",
                "text": {
                    "tag": "lark_md",
                    "content": f"**生成文件:**\n{file_list}"
                }
            })
        
        card = {
            "config": {"wide_screen_mode": True},
            "header": {
                "template": "green",
                "title": {
                    "tag": "plain_text",
                    "content": f"✅ {task_name} 完成"
                }
            },
            "elements": elements
        }
        
        return card
    
    def create_error_card(self, task_name, error_message, suggestion=None):
        """创建错误卡片"""
        elements = [
            {
                "tag": "div",
                "text": {
                    "tag": "lark_md",
                    "content": f"**任务:** {task_name}\n**状态:** ❌ 失败"
                }
            },
            {
                "tag": "div",
                "text": {
                    "tag": "lark_md",
                    "content": f"**错误:**\n```{error_message}```"
                }
            }
        ]
        
        if suggestion:
            elements.append({
                "tag": "div",
                "text": {
                    "tag": "lark_md",
                    "content": f"**建议:**\n{suggestion}"
                }
            })
        
        card = {
            "config": {"wide_screen_mode": True},
            "header": {
                "template": "red",
                "title": {
                    "tag": "plain_text",
                    "content": f"❌ {task_name} 失败"
                }
            },
            "elements": elements
        }
        
        return card
    
    def _get_status_color(self, status):
        """根据状态获取颜色模板"""
        colors = {
            "running": "blue",
            "completed": "green",
            "failed": "red",
            "waiting": "grey",
            "paused": "orange"
        }
        return colors.get(status, "blue")
    
    def _get_status_emoji(self, status):
        """根据状态获取表情"""
        emojis = {
            "running": "🔄",
            "completed": "✅",
            "failed": "❌",
            "waiting": "⏳",
            "paused": "⏸️"
        }
        return emojis.get(status, "🔄")
    
    def _render_progress_bar(self, progress):
        """渲染进度条"""
        filled = int(progress / 10)
        empty = 10 - filled
        bar = "█" * filled + "░" * empty
        return f"{bar} {progress}%"
    
    def save_card(self, card_id, card_data):
        """保存卡片到本地（用于更新）"""
        card_file = self.cards_dir / f"{card_id}.json"
        with open(card_file, 'w', encoding='utf-8') as f:
            json.dump(card_data, f, ensure_ascii=False, indent=2)
        return card_file
    
    def send_to_feishu(self, card_data, webhook_url=None):
        """发送卡片到飞书（需要配置 webhook）"""
        url = webhook_url or self.webhook_url
        if not url:
            print("[FeishuCard] 未配置 webhook，卡片已保存到本地")
            return False
        
        payload = {"msg_type": "interactive", "card": card_data}
        
        try:
            response = requests.post(url, json=payload, timeout=10)
            return response.status_code == 200
        except Exception as e:
            print(f"[FeishuCard] 发送失败: {e}")
            return False


# 便捷函数
def show_progress(task_name, progress, details=None):
    """显示进度"""
    card = FeishuProgressCard()
    data = card.create_progress_card(task_name, "running", progress, details)
    card.save_card(f"progress_{task_name}", data)
    return data

def show_result(task_name, summary, files=None):
    """显示结果"""
    card = FeishuProgressCard()
    data = card.create_result_card(task_name, summary, files)
    card.save_card(f"result_{task_name}", data)
    return data

def show_error(task_name, error, suggestion=None):
    """显示错误"""
    card = FeishuProgressCard()
    data = card.create_error_card(task_name, error, suggestion)
    card.save_card(f"error_{task_name}", data)
    return data


if __name__ == "__main__":
    # 测试
    print("Feishu 进度卡片系统已启动")
    
    # 测试进度卡片
    progress_card = show_progress("数据下载", 45, "正在下载 PBMC 数据集...")
    print("\n进度卡片示例:")
    print(json.dumps(progress_card, ensure_ascii=False, indent=2))
