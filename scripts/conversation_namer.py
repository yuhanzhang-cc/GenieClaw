#!/usr/bin/env python3
"""
AI 对话自动命名系统
根据对话内容生成简洁、有意义的标题
"""

import re
import json
from datetime import datetime
from pathlib import Path
from typing import List, Tuple

class ConversationNamer:
    """对话命名器 - AI 识别内容并生成标题"""
    
    # 关键词映射表
    TOPIC_KEYWORDS = {
        "代码": ["代码", "编程", "python", "script", "function", "class", "debug", "bug", "error"],
        "数据分析": ["数据", "分析", "plot", "图表", "可视化", "统计", "correlation", "可视化"],
        "单细胞": ["单细胞", "scRNA", "scATAC", "seurat", "scanpy", "cell", "cluster", "marker"],
        "CRISPR": ["CRISPR", "gRNA", "脱靶", "off-target", "编辑", "敲除", "knockout", "HDR"],
        "配置": ["配置", "设置", "config", "setup", "安装", "环境", "依赖"],
        "Git": ["git", "github", "提交", "commit", "push", "pull", "分支", "merge"],
        "文件": ["文件", "保存", "读取", "目录", "path", "file", "folder", "创建"],
        "飞书": ["飞书", "feishu", "消息", "通知", "卡片"],
        "项目": ["项目", "project", "进展", "计划", "roadmap", "里程碑"],
    }
    
    # 动作关键词
    ACTION_KEYWORDS = {
        "创建": ["创建", "建立", "新建", "初始化", "setup", "create"],
        "修复": ["修复", "解决", "fix", "debug", "排查", "错误"],
        "优化": ["优化", "改进", "提升", "加速", "refactor", "improve"],
        "查询": ["查询", "查看", "检查", "状态", "status", "check"],
        "讨论": ["讨论", "聊聊", "商量", "建议", "想法", "方案"],
    }
    
    def __init__(self):
        self.workspace = Path("/home/cxsy2/.openclaw/workspace")
        self.index_file = self.workspace / "memory" / "conversation_index.json"
        self.index_file.parent.mkdir(parents=True, exist_ok=True)
    
    def analyze_content(self, messages: List[Tuple[str, str]]) -> dict:
        """
        分析对话内容
        
        Args:
            messages: [(role, content), ...]
        
        Returns:
            分析结果字典
        """
        all_text = " ".join([content for _, content in messages])
        all_text_lower = all_text.lower()
        
        # 检测主题
        detected_topics = []
        for topic, keywords in self.TOPIC_KEYWORDS.items():
            if any(kw in all_text or kw in all_text_lower for kw in keywords):
                detected_topics.append(topic)
        
        # 检测动作
        detected_actions = []
        for action, keywords in self.ACTION_KEYWORDS.items():
            if any(kw in all_text or kw in all_text_lower for kw in keywords):
                detected_actions.append(action)
        
        # 检测代码片段
        has_code = "```" in all_text or "    " in all_text
        
        # 检测问题/疑问
        has_question = "?" in all_text or "？" in all_text or any(
            q in all_text for q in ["怎么", "如何", "为什么", "吗", "什么"]
        )
        
        return {
            "topics": detected_topics,
            "actions": detected_actions,
            "has_code": has_code,
            "has_question": has_question,
            "text_length": len(all_text)
        }
    
    def generate_title(self, messages: List[Tuple[str, str]], current_title: str = None) -> str:
        """
        根据对话内容生成标题
        
        Args:
            messages: 对话消息列表
            current_title: 当前标题（如果有）
        
        Returns:
            生成的标题
        """
        analysis = self.analyze_content(messages)
        
        # 构建标题
        title_parts = []
        
        # 如果有明确的动作，放在前面
        if analysis["actions"]:
            title_parts.append(analysis["actions"][0])
        
        # 添加主题
        if analysis["topics"]:
            # 最多取2个主题
            topics = analysis["topics"][:2]
            title_parts.extend(topics)
        
        # 如果没有识别到主题和动作，使用通用标题
        if not title_parts:
            if analysis["has_question"]:
                title_parts.append("问题讨论")
            elif analysis["has_code"]:
                title_parts.append("代码相关")
            else:
                title_parts.append("日常对话")
        
        # 组合标题
        title = " - ".join(title_parts)
        
        # 限制长度
        if len(title) > 30:
            title = title[:27] + "..."
        
        return title
    
    def should_rename(self, messages: List[Tuple[str, str]], current_title: str = None) -> Tuple[bool, str]:
        """
        判断是否需要重命名
        
        Returns:
            (是否需要重命名, 建议标题)
        """
        # 如果没有当前标题，或者当前标题是日期格式，建议重命名
        if not current_title or re.match(r'^\d{4}-\d{2}-\d{2}$', current_title):
            new_title = self.generate_title(messages)
            return True, new_title
        
        # 分析内容
        analysis = self.analyze_content(messages)
        
        # 如果有明确的主题，建议重命名
        if analysis["topics"] and len(messages) >= 3:
            new_title = self.generate_title(messages, current_title)
            # 如果生成的标题和当前标题差异较大，建议重命名
            if new_title != current_title:
                return True, new_title
        
        return False, current_title
    
    def save_conversation_meta(self, date: str, title: str, topics: List[str], summary: str = None):
        """保存对话元数据到索引"""
        index = self._load_index()
        
        index[date] = {
            "title": title,
            "topics": topics,
            "summary": summary,
            "updated_at": datetime.now().isoformat()
        }
        
        self._save_index(index)
    
    def get_conversation_title(self, date: str) -> str:
        """获取对话标题"""
        index = self._load_index()
        if date in index:
            return index[date].get("title", date)
        return date
    
    def list_conversations(self) -> List[dict]:
        """列出所有对话"""
        index = self._load_index()
        conversations = []
        for date, meta in sorted(index.items(), reverse=True):
            conversations.append({
                "date": date,
                "title": meta.get("title", date),
                "topics": meta.get("topics", []),
                "summary": meta.get("summary", "")
            })
        return conversations
    
    def _load_index(self) -> dict:
        """加载索引文件"""
        if self.index_file.exists():
            with open(self.index_file, 'r', encoding='utf-8') as f:
                return json.load(f)
        return {}
    
    def _save_index(self, index: dict):
        """保存索引文件"""
        with open(self.index_file, 'w', encoding='utf-8') as f:
            json.dump(index, f, ensure_ascii=False, indent=2)


# 便捷函数
def suggest_title(messages: List[Tuple[str, str]], current_title: str = None) -> str:
    """建议标题"""
    namer = ConversationNamer()
    return namer.generate_title(messages, current_title)

def analyze_and_rename(messages: List[Tuple[str, str]], date: str = None) -> str:
    """分析并重命名"""
    namer = ConversationNamer()
    date = date or datetime.now().strftime("%Y-%m-%d")
    
    should_rename, new_title = namer.should_rename(messages)
    
    if should_rename:
        analysis = namer.analyze_content(messages)
        namer.save_conversation_meta(date, new_title, analysis["topics"])
        return new_title
    
    return namer.get_conversation_title(date)


if __name__ == "__main__":
    # 测试
    namer = ConversationNamer()
    
    # 模拟对话
    test_messages = [
        ("user", "帮我创建一个单细胞分析脚本"),
        ("assistant", "好的，我来创建 scanpy 分析流程"),
        ("user", "需要包含 QC 和聚类"),
    ]
    
    title = namer.generate_title(test_messages)
    print(f"生成的标题: {title}")
    
    analysis = namer.analyze_content(test_messages)
    print(f"\n分析结果: {json.dumps(analysis, ensure_ascii=False, indent=2)}")
