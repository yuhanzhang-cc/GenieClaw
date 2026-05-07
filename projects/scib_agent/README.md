# 🧬 scIB Agent - 智能单细胞批次整合推荐系统

[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)
[![scVI](https://img.shields.io/badge/scVI-1.3.3-green.svg)](https://scvi-tools.org/)
[![Scanpy](https://img.shields.io/badge/Scanpy-1.11.5-green.svg)](https://scanpy.readthedocs.io/)

> 一个基于机器学习的智能 Agent，用于自动推荐单细胞 RNA-seq 数据的最佳批次整合方法。

## 🎯 项目概述

### 问题背景
单细胞 RNA-seq 数据分析中，**批次效应 (Batch Effect)** 是主要挑战之一。不同实验条件、测序平台、实验室等因素会引入技术变异，掩盖真实的生物学信号。

目前有超过 **20 种** 批次整合方法（Harmony, scVI, Scanorama, BBKNN 等），但：
- ❌ 没有一种方法在所有数据集上都表现最佳
- ❌ 选择方法需要大量试错
- ❌ 缺乏系统性的方法选择指导

### 解决方案
**scIB Agent** 通过机器学习自动分析数据集特征，预测每种整合方法的效果，并推荐最优方法。

## 🏗️ 系统架构

```
┌─────────────────────────────────────────────────────────────┐
│  用户输入: 单细胞 AnnData 对象                                │
└─────────────────────────────────────────────────────────────┘
                              ↓
┌─────────────────────────────────────────────────────────────┐
│  Layer 1: 特征提取 (DatasetProfiler)                         │
│  - 16 维数据集特征向量                                        │
│  - 批次分布、细胞类型、数据质量、复杂度                        │
└─────────────────────────────────────────────────────────────┘
                              ↓
┌─────────────────────────────────────────────────────────────┐
│  Layer 2: 方法性能预测 (Random Forest Model)                  │
│  - 输入: 数据集特征 + 方法 one-hot                            │
│  - 输出: 每种方法的预测 Total Score                           │
└─────────────────────────────────────────────────────────────┘
                              ↓
┌─────────────────────────────────────────────────────────────┐
│  Layer 3: 智能推荐                                           │
│  - 排序所有方法                                               │
│  - 返回 Top-3 推荐 + 置信度                                   │
└─────────────────────────────────────────────────────────────┘
```

## 📊 支持的整合方法 (10种)

| 方法 | 类型 | 特点 |
|------|------|------|
| **Harmony** | 线性校正 | 快速、稳定，大多数情况下最佳 |
| **scVI** | 深度生成模型 | 复杂批次效应，需要 GPU |
| **Scanorama** | MNN-based | 细胞类型部分重叠时效果好 |
| **BBKNN** | 图-based | 快速，适合大规模数据 |
| **ComBat** | 经典统计 | 简单有效，线性批次效应 |
| **LIGER-simple** | NMF-based | 跨物种/组织整合 |
| **ICA** | 独立成分分析 | 信号分离 |
| **UMAP-embed** | 流形学习 | 特定数据上表现突出 |
| **PCA-batch** | 批次感知 PCA | 基线方法 |
| **No Integration** | 基线 | 无整合对照 |

## 🚀 快速开始

### 安装

```bash
# 克隆仓库
git clone https://github.com/yuhanzhang-cc/GenieClaw.git
cd GenieClaw/projects/scib_agent

# 创建 conda 环境
conda create -n scib-agent python=3.10
conda activate scib-agent

# 安装依赖
pip install scanpy scvi-tools harmonypy scanorama bbknn
pip install scikit-learn pandas numpy umap-learn
```

### 使用示例

```python
import scanpy as sc
from scib_agent import SCIBAgent

# 加载数据
adata = sc.read_h5ad('your_data.h5ad')

# 初始化 Agent
agent = SCIBAgent(model_path='models/agent_predictor_v3.pkl')

# 获取推荐
recommendations = agent.recommend(adata, batch_key='batch')

print(recommendations)
# 输出:
# {
#   'top_method': 'Harmony',
#   'confidence': 0.92,
#   'all_scores': {
#     'Harmony': 0.748,
#     'Scanorama': 0.671,
#     'scVI': 0.665,
#     ...
#   }
# }
```

## 📈 模型性能

### V3 版本 (当前)
- **训练数据**: 75 条 (3 原始数据集 × 10 方法 + 9 变体 × 5 方法)
- **测试集 R²**: 0.7884
- **推荐准确率**: **91.7%** (11/12)

### 版本对比

| 版本 | 训练样本 | 测试 R² | 推荐准确率 |
|------|---------|---------|-----------|
| V1 | 21 | 0.4655 | 66.7% |
| V2 | 30 | 0.7598 | 66.7% |
| **V3** | **75** | **0.7884** | **91.7%** |

## 🔬 训练过程

### 1. 数据收集
```python
# 从 scIB benchmark 下载标准数据集
- human_pancreas (16,382 cells, 9 batches)
- Lung_atlas (32,472 cells, 16 batches)  
- Immune_human (33,506 cells, 10 batches)
```

### 2. 特征提取 (16维)
```python
features = [
    n_cells, n_genes, n_batches, n_cell_types,      # 基础统计
    batch_entropy, batch_balance_score,              # 批次分布
    cells_per_batch_mean, cells_per_batch_std,       # 批次大小
    cell_type_entropy, cell_type_per_batch_mean,     # 细胞类型
    pcr_batch_r2, batch_cell_type_overlap,           # 批次效应
    sparsity, mean_counts_per_cell,                  # 数据质量
    median_genes_per_cell, feature_complexity        # 复杂度
]
```

### 3. Benchmark 运行
为每个数据集运行所有 10 种方法，记录：
- Total Score (综合得分)
- Batch Correction (批次校正)
- Bio Conservation (生物学信号保留)
- Runtime (运行时间)

### 4. 模型训练
```python
# Random Forest Regressor
model = RandomForestRegressor(
    n_estimators=200,
    max_depth=15,
    random_state=42
)

# 输入: [16 维数据集特征 + 10 维方法 one-hot]
# 输出: 预测的 Total Score
```

### 5. 特征重要性

| 排名 | 特征 | 重要性 | 说明 |
|------|------|--------|------|
| 1 | batch_balance | 0.2369 | 批次平衡度最关键 |
| 2 | n_cell_types | 0.1854 | 细胞类型数量重要 |
| 3 | cell_type_per_batch_mean | 0.1296 | 每批次细胞类型数 |
| 4 | batch_celltype_overlap | 0.1129 | 跨批次细胞类型重叠 |
| 5 | method_Harmony | 0.1085 | Harmony 方法本身 |

## 📁 项目结构

```
projects/scib_agent/
├── README.md                      # 本文件
├── requirements.txt               # 依赖列表
├── run_all_methods_extended.py   # 10 方法运行器
├── dataset_profiler.py           # 特征提取器
├── experience_db.py              # 经验数据库
├── train_agent_v3.py            # 模型训练脚本
├── benchmark_10methods.py       # 完整 benchmark
├── generate_more_variants.py    # 数据增强
│
├── models/                       # 预训练模型
│   ├── agent_predictor_v3.pkl   # V3 模型
│   └── agent_metadata_v3.json   # 模型元数据
│
├── benchmark_10methods_results/  # 原始 benchmark 结果
├── variants_benchmark_results/   # 变体 benchmark 结果
│
└── data/                        # 数据集目录
    └── scib_benchmark/
        ├── human_pancreas_norm_complexBatch.h5ad
        ├── Lung_atlas_public.h5ad
        └── Immune_ALL_human.h5ad
```

## 🔧 核心组件

### 1. DatasetProfiler
提取数据集的 16 维特征向量：

```python
from dataset_profiler import DatasetProfiler

profiler = DatasetProfiler(adata, batch_key='batch', label_key='cell_type')
features = profiler.profile()

print(features.to_dict())
```

### 2. Method Runner
运行 10 种整合方法并评估：

```python
from run_all_methods_extended import run_method_extended_v2

for method in ['Harmony', 'scVI', 'Scanorama', ...]:
    adata_result, metrics, runtime = run_method_extended_v2(
        adata, method, batch_key='batch', label_key='cell_type'
    )
    print(f"{method}: {metrics['total']:.3f}")
```

### 3. Recommendation Engine
基于训练好的模型进行推荐：

```python
# 加载模型
with open('models/agent_predictor_v3.pkl', 'rb') as f:
    model = pickle.load(f)

# 预测每种方法的得分
for method in method_list:
    X = dataset_features + method_onehot
    score = model.predict([X])[0]
    predictions[method] = score

# 推荐最佳方法
best_method = max(predictions, key=predictions.get)
```

## 📊 Benchmark 结果示例

### human_pancreas 数据集

| 方法 | Total Score | Batch Correction | Bio Conservation | 时间 |
|------|-------------|------------------|------------------|------|
| **Harmony** 🥇 | **0.748** | 1.153 | 0.343 | 1.4s |
| UMAP-embed 🥈 | 0.685 | 1.218 | 0.152 | 15.1s |
| scVI 🥉 | 0.672 | 1.070 | 0.274 | 35.3s |
| Scanorama | 0.671 | 1.106 | 0.235 | 1.8s |
| ComBat | 0.660 | 1.090 | 0.230 | 1.3s |

## 🛣️ 未来规划

### 短期 (1-2 周)
- [ ] 部署为 Web API 服务
- [ ] 添加更多数据集 (目标 100+ 训练样本)
- [ ] 实现主动学习 (在线更新模型)

### 中期 (1 个月)
- [ ] 添加更多方法 (Seurat CCA, LIGER, Conos, scGen)
- [ ] 多模态数据支持 (scRNA + scATAC)
- [ ] 不确定性量化 (置信区间)

### 长期 (3 个月)
- [ ] 自动化 pipeline (下载 → 分析 → 报告)
- [ ] 在线工具 (Web UI)
- [ ] 论文发表

## 🤝 贡献

欢迎贡献！请查看 [CONTRIBUTING.md](../../CONTRIBUTING.md) 了解如何参与。

## 📄 许可证

MIT License - 详见 [LICENSE](../../LICENSE)

## 🙏 致谢

- [scIB](https://github.com/theislab/scib) - 单细胞整合 benchmark
- [scVI-tools](https://scvi-tools.org/) - 深度生成模型
- [Scanpy](https://scanpy.readthedocs.io/) - 单细胞分析框架

## 📧 联系

如有问题或建议，请通过 GitHub Issues 联系我们。

---

**Made with ❤️ by Helix & 小北**
