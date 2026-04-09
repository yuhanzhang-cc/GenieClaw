# Session Logger - 自动会话记录规范

## 目标
实现类似 GPT/Gemini 网页端的自动会话记录系统：
- 每次会话自动保存
- 结构化格式，便于检索
- 支持会话标签和搜索

## 目录结构

```
memory/
├── sessions/                    # 原始会话记录
│   ├── 2026-04-03-001.md       # 首次会话
│   ├── 2026-04-03-002.md       # 同一天的第二次会话
│   └── 2026-04-04-001.md
├── daily/                       # 每日汇总（原 YYYY-MM-DD.md）
│   ├── 2026-04-03.md
│   └── 2026-04-04.md
├── index.json                   # 会话索引，便于搜索
└── topics/                      # 按主题归档
    ├── crispr-offtarget.md
    ├── single-cell-multiomics.md
    └── tool-development.md
```

## 会话记录格式

每个会话文件包含：

```markdown
# Session: 2026-04-03-001

## 元数据
- **日期:** 2026-04-03
- **时间:** 15:39 - 15:49 (GMT+8)
- **参与者:** 小北, Helix
- **标签:** #setup #planning #crispr #single-cell
- **状态:** ✅ 已完成 / 🔄 进行中

## 会话摘要
一句话概括这次会话的核心内容。

## 详细记录

### 15:39 - Workspace 初始化
**小北:** 询问技能扩展建议...

**Helix:** 建议按优先级分层...

### 15:43 - 身份确立
**小北:** 介绍研究背景...

**Helix:** 配置 IDENTITY.md, USER.md...

## 关键决策
1. 身份配置完成
2. 研究方向确定
3. Skill 优先级规划

## 待办事项
- [ ] 安装 skills
- [ ] 启动项目

## 相关文件
- `IDENTITY.md`
- `USER.md`
- `memory/sessions/2026-04-03-001.md`
```

## 自动化规则

### 会话开始时
1. 创建新的会话文件（如果距离上次 >30分钟）
2. 读取 index.json 确定会话编号
3. 记录开始时间和上下文

### 会话进行中
- 每 5-10 轮对话，自动追加到当前会话文件
- 标记关键决策和行动项

### 会话结束时
1. 生成会话摘要
2. 更新 index.json
3. 更新每日汇总
4. 归档到相关主题文件

## 检索方式

### 按日期
```bash
ls memory/sessions/2026-04-*.md
```

### 按主题
查看 `memory/topics/crispr-offtarget.md` 中的相关会话链接

### 按关键词
搜索 index.json 中的标签

---

_让每一次对话都有迹可循。_
