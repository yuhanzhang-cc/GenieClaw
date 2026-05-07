# Self-Updating Agent - 自我更新 Agent

一个能够**自我学习**和**持续改进**的单细胞数据整合方法推荐系统。

---

## 🎯 核心功能

### 1. 自动训练与评估
- 在多个数据集上自动运行不同的整合方法
- 使用 scIB metrics 评估每种方法的性能
- 记录数据特征 → 方法 → 性能的映射关系

### 2. 经验积累与学习
- 将训练结果存储在 SQLite 数据库中
- 基于历史经验推荐最适合新数据的方法
- 使用相似度匹配找到最相关的历史案例

### 3. 推荐准确性评估
- 计算 Top-1 和 Top-3 推荐准确率
- 评估预期分数与实际分数的误差
- 测量置信度校准度

### 4. 持续改进
- 每次训练后自动更新经验库
- 推荐策略随数据量增加而改进
- 支持导出/导入经验数据库

---

## 📁 文件结构

```
projects/scib_agent/
├── self_updating_agent.py      # 核心 Agent 类
├── batch_training.py            # 批量训练脚本
├── analyze_performance.py       # 性能分析工具
├── dataset_profiler.py          # 数据特征提取
├── experience_db.py             # 经验数据库
├── recommendation_engine.py     # 推荐引擎
├── meta_learner_design.md       # 设计文档
└── SELF_UPDATING_README.md      # 本文档
```

---

## 🚀 快速开始

### 1. 单次训练

```python
from self_updating_agent import SelfUpdatingAgent
import scanpy as sc

# 创建 Agent
agent = SelfUpdatingAgent("my_experiences.db")

# 加载数据
adata = sc.read_h5ad("my_data.h5ad")

# 训练 - 测试所有方法并记录结果
summary = agent.train_on_dataset(
    adata,
    dataset_name="my_dataset",
    batch_key="batch",
    label_key="cell_type",
    methods=["No Integration", "Harmony", "scVI"]
)

print(f"最佳方法: {summary['best_method']}")
print(f"最佳分数: {summary['best_score']:.3f}")
```

### 2. 批量训练

```bash
# 训练多个数据集
python batch_training.py \
    --datasets paul15 pbmc3k \
    --methods "No Integration" Harmony scVI \
    --db experiences.db \
    --evaluate

# 输出：
# - 每个数据集的最佳方法
# - 推荐系统 Top-1 / Top-3 准确率
# - 经验数据库统计
```

### 3. 获取推荐

```python
# 为新数据获取推荐
recommendations = agent.recommend(adata, batch_key="batch", label_key="cell_type")

# 打印推荐结果
for rec in recommendations:
    print(f"{rec.method}: 预期分数 {rec.expected_score:.3f}, "
          f"置信度 {rec.confidence:.1%}")
    print(f"  理由: {rec.reasoning}")
```

### 4. 性能分析

```bash
# 生成可视化报告
python analyze_performance.py \
    --db experiences.db \
    --output-dir analysis_output

# 输出：
# - method_performance.png: 各方法性能对比
# - feature_importance.png: 特征与性能关系
# - dataset_comparison.png: 数据集间对比
# - performance_report.txt: 详细报告
```

---

## 🧠 工作原理

### 训练阶段

```
输入数据集
    ↓
提取特征 (DatasetProfiler)
    - 基础统计: n_cells, n_genes, n_batches...
    - 批次效应: PCR R², 批次熵...
    - 数据质量: 稀疏度, 线粒体比例...
    - 复杂度: 细胞类型数, 特征复杂度...
    ↓
运行所有整合方法
    - No Integration (基线)
    - Harmony
    - scVI
    - Scanorama
    - BBKNN
    ↓
评估性能 (scIB metrics)
    - Batch Correction
    - Bio Conservation
    - Total Score
    ↓
存储经验 (ExperienceDB)
    特征向量 → 方法 → 性能
```

### 推荐阶段

```
新数据集
    ↓
提取特征
    ↓
相似度匹配 (SimilarityEngine)
    - 计算与历史数据的余弦相似度
    - 找出最相似的 K 个案例
    ↓
方法推荐 (RecommendationEngine)
    - 按方法分组历史案例
    - 加权平均性能（权重=相似度）
    - 计算置信度
    ↓
输出推荐排序
    - 方法名称
    - 预期分数
    - 置信度
    - 推荐理由
```

### 评估阶段

```
测试数据集
    ↓
获取推荐 (预测最佳方法)
    ↓
实际运行所有方法 (找到真实最佳)
    ↓
对比预测 vs 实际
    - Top-1 准确率
    - Top-3 准确率
    - 分数预测误差
    - 置信度校准度
    ↓
更新评估指标
```

---

## 📊 数据特征维度

| 维度类别 | 特征 | 说明 |
|---------|------|------|
| 基础统计 | n_cells, n_genes | 数据规模 |
| | n_batches, n_cell_types | 批次和类型数量 |
| 批次分布 | batch_entropy | 批次分布熵（高=不平衡） |
| | batch_balance_score | 批次平衡度 |
| | cells_per_batch_mean/std | 每批次细胞数 |
| 细胞类型 | cell_type_entropy | 类型分布均匀度 |
| | cell_type_per_batch_mean | 每批次平均类型数 |
| 批次效应 | pcr_batch_r2 | PCA 回归批次 R² |
| | batch_cell_type_overlap | 类型跨批次重叠度 |
| 数据质量 | sparsity | 零值比例 |
| | mean_counts_per_cell | 平均 counts |
| | median_genes_per_cell | 中位数基因数 |
| 复杂度 | feature_complexity | 特征空间复杂度 |

---

## 🎛️ 配置选项

### 批量训练配置

编辑 `DATASET_CONFIGS` 添加新数据集：

```python
DATASET_CONFIGS = {
    'my_dataset': {
        'path': 'path/to/data.h5ad',
        'batch_key': 'batch',  # 或 None 创建模拟批次
        'label_key': 'cell_type',
        'description': '数据集描述'
    },
}
```

### 方法配置

支持的方法：
- `No Integration` - 基线，不整合
- `Harmony` - 软聚类整合
- `scVI` - 深度学习整合
- `Scanorama` - MNN 整合
- `BBKNN` - 批次平衡 KNN

---

## 📈 评估指标

### 推荐系统指标

| 指标 | 说明 | 目标值 |
|------|------|--------|
| Top-1 准确率 | 推荐第一就是最优的比例 | > 60% |
| Top-3 准确率 | 最优方法在前三的比例 | > 80% |
| 平均分数误差 | 预期 vs 实际分数差异 | < 0.1 |
| 平均置信度 | 推荐置信度的平均值 | - |
| 校准误差 | 置信度与实际准确率差异 | < 0.2 |

### scIB 性能指标

| 指标 | 说明 | 范围 |
|------|------|------|
| Batch Correction | 批次校正效果 | 0-1 |
| Bio Conservation | 生物信号保留 | 0-1 |
| Total | 综合得分 | 0-1 |

---

## 💡 使用场景

### 场景 1: 建立初始经验库

```bash
# 在多个公开数据集上训练
python batch_training.py \
    --datasets paul15 pbmc3k pancreas immune \
    --methods "No Integration" Harmony scVI Scanorama BBKNN \
    --db experiences.db
```

### 场景 2: 评估推荐准确性

```python
from self_updating_agent import SelfUpdatingAgent

agent = SelfUpdatingAgent("experiences.db")

# 在测试集上评估
test_datasets = [...]  # (adata, name, batch_key, label_key) 列表
metrics = agent.evaluate_recommendation_accuracy(test_datasets)

print(f"Top-1 准确率: {metrics.top1_accuracy:.1%}")
print(f"Top-3 准确率: {metrics.top3_accuracy:.1%}")
```

### 场景 3: 日常推荐

```python
# 加载已有经验的 Agent
agent = SelfUpdatingAgent("experiences.db")

# 为新项目获取推荐
for new_data in new_datasets:
    recs = agent.recommend(new_data)
    best = recs[0]
    print(f"推荐: {best.method} (置信度 {best.confidence:.1%})")
    
    # 运行推荐的方法
    # ... 分析流程 ...
    
    # 记录结果（可选，用于持续学习）
    agent.train_on_dataset(new_data, dataset_name="new_project")
```

### 场景 4: 迁移学习

```python
# 在服务器 A 上训练
agent_a = SelfUpdatingAgent("server_a.db")
agent_a.train_on_multiple_datasets(datasets_a)
agent_a.export_experiences("experiences.json")

# 在服务器 B 上导入并继续训练
agent_b = SelfUpdatingAgent("server_b.db")
agent_b.import_experiences("experiences.json")
agent_b.train_on_multiple_datasets(datasets_b)
```

---

## 🔧 故障排除

### 方法运行失败

```
❌ Harmony 运行失败: ...
```

**解决**: 安装缺失的包
```bash
pip install harmonypy scvi-tools scanorama bbknn
```

### 数据库为空

```
⚠️  数据库为空，无法分析
```

**解决**: 先运行训练
```bash
python batch_training.py --datasets paul15 --db experiences.db
```

### 推荐置信度低

**原因**: 经验库中相似数据太少

**解决**: 
1. 在更多数据集上训练
2. 检查特征提取是否正常
3. 调整相似度计算权重

---

## 📝 待办事项

- [ ] 支持更多整合方法 (scANVI, LIGER, etc.)
- [ ] 自动超参数调优
- [ ] 集成学习（组合多个方法）
- [ ] 在线学习（流式更新）
- [ ] 不确定性量化
- [ ] A/B 测试框架

---

## 📚 相关文档

- `meta_learner_design.md` - 设计原理
- `dataset_profiler.py` - 特征提取实现
- `experience_db.py` - 数据库实现
- `recommendation_engine.py` - 推荐算法实现

---

*设计时间: 2026-04-25*
*版本: 1.0*