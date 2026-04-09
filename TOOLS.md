# TOOLS.md - Local Notes

## 服务器与计算资源

_(待小北补充)_
- HPC 集群地址：
- 账号：
- 常用队列：

## 数据库与参考数据

_(待小北补充)_
- 基因组版本：
- 参考数据路径：
- 常用数据库：

## 开发环境

_(待小北补充)_
- Python 环境：
- R 环境：
- Conda/Mamba：
- 常用包：

## 项目目录结构

```
workspace/
├── projects/           # 活跃项目
│   ├── crispr-offtarget/
│   └── single-cell-multiomics/
├── data/              # 共享数据
├── tools/             # 自研工具
├── notebooks/         # 分析笔记本
└── memory/            # 对话记忆
```

## 常用命令别名

### 会话记录查看
```bash
# 查看今天的会话
alias today='cat ~/.openclaw/workspace/memory/sessions/$(date +%Y-%m-%d)-*.md 2>/dev/null || echo "No sessions today"'

# 列出所有会话
alias sessions='ls -lt ~/.openclaw/workspace/memory/sessions/ | head -20'

# 搜索历史对话
alias search-chat='grep -r --include="*.md"'

# 查看会话索引
alias chat-index='cat ~/.openclaw/workspace/memory/index.json | jq .'

# 查看最新会话
alias last-chat='ls -t ~/.openclaw/workspace/memory/sessions/*.md | head -1 | xargs cat'
```

---

_这是小北的技术备忘，随用随记。_
