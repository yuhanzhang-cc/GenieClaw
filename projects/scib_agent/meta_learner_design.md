# Meta-Learning 决策系统设计

## 核心思想
通过多维度特征分析数据集，积累跨数据集的经验，学习"什么样的数据适合什么方法"

---

## 1. 数据特征维度（输入）

### 1.1 基础统计
| 维度 | 描述 | 示例值 |
|------|------|--------|
| n_cells | 细胞总数 | 2730 |
| n_genes | 基因总数 | 3451 |
| n_batches | 批次数量 | 3 |
| n_cell_types | 细胞类型数 | 19 |
| cells_per_batch | 每批次细胞数 | [900, 920, 910] |
| genes_per_cell | 每细胞基因数 | 1500 |

### 1.2 批次效应强度
| 维度 | 计算方法 | 意义 |
|------|----------|------|
| batch_entropy | 批次间细胞分布熵 | 高=批次不平衡 |
| cell_type_batch_overlap | 细胞类型跨批次重叠度 | 低=批次效应强 |
| pcr_batch | PCA 回归批次 R² | 高=批次信号强 |

### 1.3 数据质量
| 维度 | 描述 |
|------|------|
| sparsity | 零值比例 |
| mitochondrial_pct | 线粒体基因比例 |
| doublet_score | 双细胞预测分数 |

### 1.4 生物学复杂度
| 维度 | 描述 |
|------|------|
| cell_type_entropy | 细胞类型分布均匀度 |
| trajectory_complexity | 轨迹分支数 |
| marker_gene_separation | 标记基因区分度 |

---

## 2. 方法性能维度（输出）

### 2.1 scIB Metrics
- Batch Correction: iLISI, kBET, PCR, Graph connectivity
- Bio Conservation: NMI, ARI, cLISI, Silhouette
- **Total Score**: 综合评分

### 2.2 效率维度
- Runtime: 运行时间
- Memory: 内存占用
- Convergence: 收敛稳定性

---

## 3. 学习机制

### 3.1 经验数据库
```python
experiences = [
    {
        "dataset_features": {...},  # 数据特征向量
        "method": "Harmony",
        "performance": {...},        # 性能指标
        "context": {...}             # 上下文（时间、版本等）
    },
    ...
]
```

### 3.2 相似度匹配
对新数据集，找历史最相似的案例：
```python
similarity(dataset_new, dataset_historical) -> 推荐方法
```

### 3.3 增量学习
- 每次 benchmark 后自动更新经验库
- 权重随时间衰减（新方法更可信）
- 支持人工反馈修正

---

## 4. 决策流程

```
新数据集输入
    ↓
[特征提取器] → 特征向量
    ↓
[相似度引擎] → 匹配历史案例
    ↓
[推荐器] → 方法排序 + 置信度
    ↓
[执行器] → 运行推荐方法
    ↓
[评估器] → 实际性能
    ↓
[学习器] → 更新经验库
```

---

## 5. 实现计划

### Phase 1: 基础框架
- [ ] 特征提取模块
- [ ] 经验数据库（JSON/SQLite）
- [ ] 简单相似度匹配

### Phase 2: 学习方法
- [ ] 多数据集 benchmark
- [ ] 相似度权重优化
- [ ] 置信度评估

### Phase 3: 高级功能
- [ ] 自动参数调优
- [ ] 组合方法推荐
- [ ] 可视化决策过程

---

*设计时间: 2026-04-24*
