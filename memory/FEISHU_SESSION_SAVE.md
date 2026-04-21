# Feishu 会话自动保存机制

## 配置说明

由于 Feishu 渠道的会话记录不会自动保存到本地 workspace，需要手动实现持久化。

## 自动保存脚本

位置：`~/.openclaw/workspace/scripts/save_feishu_session.py`

## 使用方法

在每次 Feishu 对话结束时，运行：
```bash
python ~/.openclaw/workspace/scripts/save_feishu_session.py
```

或者设置定时任务自动保存最近的会话。

## 存储位置

Feishu 会话将保存在：`memory/feishu/YYYY-MM-DD.md`

## 注意事项

- 当前 OpenClaw 版本可能不支持自动获取 Feishu 历史消息
- 需要手动复制重要对话内容到记忆文件
- 建议每次会话后手动记录关键决策和待办事项
