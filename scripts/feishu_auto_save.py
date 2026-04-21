#!/usr/bin/env python3
"""
Feishu 对话自动保存系统
自动记录所有与小北的 Feishu 对话到本地文件
"""

import os
import json
import re
from datetime import datetime
from pathlib import Path

class FeishuAutoSave:
    def __init__(self):
        self.workspace = Path.home() / ".openclaw" / "workspace"
        self.memory_dir = self.workspace / "memory" / "feishu"
        self.session_file = self.memory_dir / "current_session.json"
        self.memory_dir.mkdir(parents=True, exist_ok=True)
        
    def get_today_file(self):
        """获取今天的记录文件路径"""
        today = datetime.now().strftime("%Y-%m-%d")
        return self.memory_dir / f"{today}.md"
    
    def save_message(self, role, content, metadata=None):
        """
        保存单条消息
        
        Args:
            role: 'user' 或 'assistant'
            content: 消息内容
            metadata: 可选的元数据（如 message_id, timestamp 等）
        """
        filepath = self.get_today_file()
        timestamp = datetime.now().strftime("%H:%M:%S")
        
        # 确定角色显示名称
        role_display = "**小北**" if role == "user" else "**Helix** 🧬"
        
        # 构建消息内容
        lines = [f"\n### {timestamp} {role_display}"]
        
        # 如果有元数据，添加注释
        if metadata:
            if metadata.get('message_id'):
                lines.append(f"<!-- msg_id: {metadata['message_id']} -->")
        
        lines.append("")
        lines.append(content)
        lines.append("")
        
        message_text = "\n".join(lines)
        
        # 写入文件
        if not filepath.exists():
            # 新文件，添加标题
            today_str = datetime.now().strftime("%Y年%m月%d日")
            header = f"# Feishu 对话记录 - {today_str}\n\n"
            header += f"_自动生成于 {datetime.now().strftime('%Y-%m-%d %H:%M')}_\n"
            filepath.write_text(header, encoding='utf-8')
        
        with open(filepath, 'a', encoding='utf-8') as f:
            f.write(message_text)
        
        return filepath
    
    def save_session_summary(self, topic=None, key_points=None):
        """保存会话摘要"""
        filepath = self.get_today_file()
        timestamp = datetime.now().strftime("%H:%M")
        
        lines = [f"\n---\n", f"### 📋 会话摘要 {timestamp}"]
        
        if topic:
            lines.append(f"**主题:** {topic}")
        
        if key_points:
            lines.append("\n**要点:**")
            for point in key_points:
                lines.append(f"- {point}")
        
        lines.append("\n")
        
        with open(filepath, 'a', encoding='utf-8') as f:
            f.write("\n".join(lines))
    
    def get_recent_context(self, n_messages=10):
        """获取最近的对话上下文，用于记忆"""
        filepath = self.get_today_file()
        if not filepath.exists():
            return []
        
        content = filepath.read_text(encoding='utf-8')
        # 简单解析最近的消息
        messages = []
        # TODO: 实现更复杂的上下文提取
        return messages
    
    def list_all_sessions(self):
        """列出所有保存的会话文件"""
        files = sorted(self.memory_dir.glob("*.md"))
        return files


# 便捷函数，供外部调用
def save_user_message(content, metadata=None):
    """保存用户消息"""
    saver = FeishuAutoSave()
    return saver.save_message("user", content, metadata)

def save_assistant_message(content, metadata=None):
    """保存助手消息"""
    saver = FeishuAutoSave()
    return saver.save_message("assistant", content, metadata)

def save_summary(topic=None, key_points=None):
    """保存会话摘要"""
    saver = FeishuAutoSave()
    return saver.save_session_summary(topic, key_points)


if __name__ == "__main__":
    # 测试
    saver = FeishuAutoSave()
    print(f"Feishu 自动保存系统已启动")
    print(f"保存目录: {saver.memory_dir}")
    print(f"今日文件: {saver.get_today_file()}")
