# 飞书进度追踪系统配置指南

## 📋 系统概述

现在所有飞书用户都可以实时收到进度卡片，追踪 Helix 的工作状态。

## 🔧 已创建的文件

| 文件 | 功能 |
|------|------|
| `scripts/feishu_enhanced_messaging.py` | 飞书卡片消息发送器 |
| `scripts/progress_tracker.py` | 自动进度追踪器 |
| `memory/active_feishu_users.json` | 已注册用户列表 |

## 👤 用户注册

### 方法一：自动注册（推荐）

当用户在飞书中发送消息时，自动注册接收进度通知：

```python
from scripts.progress_tracker import register_user

# 用户发送消息时自动调用
register_user("ou_xxxxxxxx")  # 飞书用户ID
```

### 方法二：手动注册

```bash
# 在 Python 中
python3 -c "from scripts.progress_tracker import register_user; register_user('ou_xxxxxxxx')"
```

## 📤 发送进度

### 在代码中使用

```python
from scripts.progress_tracker import report_progress, report_complete, report_error

# 报告进度
report_progress("数据下载", 50, "正在下载数据集...")

# 报告完成
report_complete("数据分析", "成功完成", files=["results.csv", "plot.png"])

# 报告错误
report_error("任务失败", "网络超时", "请检查网络连接")
```

### 使用装饰器

```python
from scripts.progress_tracker import track_progress

@track_progress("数据分析任务", steps=3)
def analyze_data():
    # 你的代码
    pass
```

## 🎯 卡片类型

### 1. 进度卡片
- 显示任务名称
- 进度条 + 百分比
- 状态（运行中/完成/失败）
- 详细信息

### 2. 完成卡片
- 绿色标题
- 任务结果摘要
- 生成文件列表

### 3. 错误卡片
- 红色标题
- 错误信息
- 解决建议

## 📝 使用示例

```python
# 完整示例
from scripts.progress_tracker import tracker

# 注册用户（通常在收到消息时自动完成）
tracker.register_user("ou_xxxxxxxx")

# 开始任务
tracker.report_progress("单细胞分析", 0, "初始化...")

# 中间进度
tracker.report_progress("单细胞分析", 30, "正在质控...")
tracker.report_progress("单细胞分析", 60, "正在聚类...")
tracker.report_progress("单细胞分析", 90, "正在生成报告...")

# 完成
tracker.report_complete(
    "单细胞分析", 
    "成功分析 2700 个细胞，识别 8 个细胞群",
    files=["umap.png", "markers.csv", "report.html"]
)
```

## 🔍 查看已注册用户

```bash
cat /home/cxsy2/.openclaw/workspace/memory/active_feishu_users.json
```

## ⚙️ 系统要求

- 飞书应用机器人已配置（App ID + App Secret）
- 机器人有发送消息权限
- 用户已添加机器人为好友或在同一个群里

---

**配置时间:** 2026-04-21
**版本:** v1.0
