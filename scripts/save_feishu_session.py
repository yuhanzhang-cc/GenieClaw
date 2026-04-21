#!/usr/bin/env python3
"""
Feishu 会话记录保存脚本
由于 Feishu 渠道的历史记录不会自动持久化，此脚本用于手动保存重要会话内容。

使用方法:
    1. 复制 Feishu 对话内容到剪贴板或文件
    2. 运行: python save_feishu_session.py --content "对话内容"
    3. 或者: python save_feishu_session.py --file conversation.txt
"""

import argparse
import os
import sys
from datetime import datetime


def get_memory_dir():
    """获取记忆文件目录"""
    home = os.path.expanduser("~")
    return os.path.join(home, ".openclaw", "workspace", "memory")


def save_session(content, topic=None):
    """保存会话内容到记忆文件"""
    memory_dir = get_memory_dir()
    
    # 确保目录存在
    feishu_dir = os.path.join(memory_dir, "feishu")
    os.makedirs(feishu_dir, exist_ok=True)
    
    # 生成文件名
    today = datetime.now().strftime("%Y-%m-%d")
    timestamp = datetime.now().strftime("%H:%M")
    
    filename = f"{today}.md"
    filepath = os.path.join(feishu_dir, filename)
    
    # 构建记录内容
    header = f"\n## Feishu 会话 - {timestamp}\n"
    if topic:
        header += f"**主题:** {topic}\n"
    header += "\n"
    
    # 追加到文件
    mode = 'a' if os.path.exists(filepath) else 'w'
    with open(filepath, mode, encoding='utf-8') as f:
        if mode == 'w':
            f.write(f"# Feishu 会话记录 - {today}\n\n")
        f.write(header)
        f.write(content)
        f.write("\n---\n")
    
    print(f"✅ 会话已保存到: {filepath}")
    return filepath


def main():
    parser = argparse.ArgumentParser(description='保存 Feishu 会话记录')
    parser.add_argument('--content', '-c', help='直接提供对话内容')
    parser.add_argument('--file', '-f', help='从文件读取对话内容')
    parser.add_argument('--topic', '-t', help='会话主题（可选）')
    
    args = parser.parse_args()
    
    if args.file:
        if not os.path.exists(args.file):
            print(f"❌ 文件不存在: {args.file}")
            sys.exit(1)
        with open(args.file, 'r', encoding='utf-8') as f:
            content = f.read()
    elif args.content:
        content = args.content
    else:
        # 交互式输入
        print("请输入对话内容 (输入空行结束):")
        lines = []
        while True:
            try:
                line = input()
                if line.strip() == "":
                    break
                lines.append(line)
            except EOFError:
                break
        content = '\n'.join(lines)
    
    if not content.strip():
        print("❌ 内容为空，未保存")
        sys.exit(1)
    
    save_session(content, args.topic)


if __name__ == "__main__":
    main()
