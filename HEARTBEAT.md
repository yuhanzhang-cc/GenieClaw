# HEARTBEAT.md - 定期检查任务

## ✅ 自动保存系统已启用

**所有对话自动保存到:** `memory/conversations/YYYY-MM-DD.md`

**包含来源:**
- 💻 Control Panel (Web UI)
- 📱 Feishu (飞书)

---

## 心跳检查清单

### 每次心跳执行:
- [x] 确认自动保存系统运行正常
- [ ] 检查是否有待办事项需要跟进
- [ ] 回顾最近的决策和项目状态

### 每日一次 (随机时间):
- [ ] 生成今日对话摘要
- [ ] 更新团队知识库
- [ ] 检查项目进展

---

## 📁 保存系统结构

```
memory/
├── conversations/           # 所有对话记录
│   ├── 2026-04-21.md
│   └── ...
├── team/                    # 团队知识库
│   ├── decisions.md
│   ├── meetings/
│   └── projects/
└── feishu/                  # 历史 Feishu 记录 (保留)
```

---

## 🔧 系统信息

**自动保存脚本:** `scripts/auto_save_conversation.py`
**保存机制:** 每次对话后自动追加
**元数据:** 时间戳、来源、消息ID

## 🚀 高级功能

### 1. 飞书进度卡片 `scripts/feishu_progress_card.py`
- 实时显示任务进度条
- 完成/错误状态卡片
- 文件列表和日志展示

### 2. AI 对话命名 `scripts/conversation_namer.py`
- 自动识别主题（代码/数据分析/单细胞/CRISPR等）
- 检测动作（创建/修复/优化/查询/讨论）
- 生成简洁有意义的标题

### 3. 双向同步管理 `scripts/sync_manager.py`
- Control Panel ↔ Feishu 消息同步
- 待同步队列管理
- 支持双向/单向模式

