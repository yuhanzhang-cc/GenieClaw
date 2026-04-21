#!/usr/bin/env python3
"""
自动对话保存系统
保存所有 Control Panel 和 Feishu 的对话到 workspace
"""

import os
import json
import re
from datetime import datetime
from pathlib import Path

class ConversationAutoSave:
    def __init__(self):
        self.workspace = Path("/home/cxsy2/.openclaw/workspace")
        self.memory_dir = self.workspace / "memory" / "conversations"
        self.memory_dir.mkdir(parents=True, exist_ok=True)
        
    def get_today_file(self):
        """获取今天的记录文件路径"""
        today = datetime.now().strftime("%Y-%m-%d")
        return self.memory_dir / f"{today}.md"
    
    def save_message(self, source, role, content, metadata=None):
        """
        保存单条消息
        
        Args:
            source: 'control-ui' 或 'feishu'
            role: 'user' 或 'assistant'
            content: 消息内容
            metadata: 可选的元数据
        """
        filepath = self.get_today_file()
        timestamp = datetime.now().strftime("%H:%M:%S")
        
        # 确定角色显示名称
        if role == 'user':
            role_display = "**小北**"
        else:
            role_display = "**Helix** 🧬"
        
        # 来源标签
        source_tag = "💻" if source == "control-ui" else "📱"
        
        # 构建消息内容
        lines = [f"\n### {timestamp} {source_tag} {role_display}"]
        
        # 如果有元数据，添加注释
        if metadata:
            if metadata.get('message_id'):
                lines.append(f"<!-- msg_id: {metadata['message_id']} -->")
            if metadata.get('session_key'):
                lines.append(f"<!-- session: {metadata['session_key']} -->")
        
        lines.append("")
        lines.append(content)
        lines.append("")
        
        message_text = "\n".join(lines)
        
        # 写入文件
        if not filepath.exists():
            # 新文件，添加标题
            today_str = datetime.now().strftime("%Y年%m月%d日")
            header = f"# 对话记录 - {today_str}\n\n"
            header += f"_自动生成于 {datetime.now().strftime('%Y-%m-%d %H:%M')}_\n"
            header += "\n---\n"
            filepath.write_text(header, encoding='utf-8')
        
        with open(filepath, 'a', encoding='utf-8') as f:
            f.write(message_text)
        
        return filepath
    
    def save_summary(self, topic=None, key_points=None, decisions=None, todos=None):
        """保存会话摘要"""
        filepath = self.get_today_file()
        timestamp = datetime.now().strftime("%H:%M")
        
        lines = [f"\n---\n", f"### 📋 会话摘要 {timestamp}"]
        
        if topic:
            lines.append(f"\n**主题:** {topic}")
        
        if key_points:
            lines.append("\n**要点:**")
            for point in key_points:
                lines.append(f"- {point}")
        
        if decisions:
            lines.append("\n**决策:**")
            for decision in decisions:
                lines.append(f"- {decision}")
        
        if todos:
            lines.append("\n**待办:**")
            for todo in todos:
                lines.append(f"- [ ] {todo}")
        
        lines.append("\n")
        
        with open(filepath, 'a', encoding='utf-8') as f:
            f.write("\n".join(lines))
    
    def list_all_conversations(self):
        """列出所有保存的对话文件"""
        files = sorted(self.memory_dir.glob("*.md"))
        return files


# 便捷函数
def save_control_ui_message(role, content, metadata=None):
    """保存 Control UI 消息"""
    saver = ConversationAutoSave()
    return saver.save_message("control-ui", role, content, metadata)

def save_feishu_message(role, content, metadata=None):
    """保存 Feishu 消息"""
    saver = ConversationAutoSave()
    return saver.save_message("feishu", role, content, metadata)

def save_session_summary(**kwargs):
    """保存会话摘要"""
    saver = ConversationAutoSave()
    return saver.save_summary(**kwargs)


if __name__ == "__main__":
    saver = ConversationAutoSave()
    print(f"自动对话保存系统已启动")
    print(f"保存目录: {saver.memory_dir}")
    print(f"今日文件: {saver.get_today_file()}")
