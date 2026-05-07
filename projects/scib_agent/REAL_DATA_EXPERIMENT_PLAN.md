# 真实数据实验计划 - 方案A

## 目标
使用真实多批次数据，系统性地探索整合难度与数据特征的关系，发现普适规律。

---

## 现有真实数据集

### 1. paul15_with_batch (小鼠骨髓)
- **细胞**: 2,730 | **基因**: 3,451
- **批次**: 3个 (Batch1: 908, Batch2: 906, Batch3: 916) - 相对平衡
- **细胞类型**: 19种 (Mo, Ery, Baso, MEP, GMP, Neu, DC, Lymph, Eos)
- **特点**: 真实技术批次，细胞类型分布相对均匀

### 2. pbmc3k_scib_ready (人外周血)
- **细胞**: 2,638 | **基因**: 1,838
- **批次**: 3个 (Batch1: 1056, Batch2: 921, Batch3: 661) - 略不平衡
- **细胞类型**: 8种 (CD4 T, CD14+ Mono, B cells, CD8 T, NK, FCGR3A+ Mono, DC, Mega)
- **特点**: 真实技术批次，细胞类型分布有差异

---

## 实验设计

### 实验1: 批次子集效应 (Batch Subset Effect)
**问题**: 使用不同组合的批次，整合难度如何变化？

```
paul15 批次组合:
- [Batch1]                    → 单批次基线
- [Batch1, Batch2]            → 2批次
- [Batch1, Batch3]            → 2批次 (不同组合)
- [Batch2, Batch3]            → 2批次
- [Batch1, Batch2, Batch3]    → 3批次

pbmc3k 批次组合:
- [Batch1]                    → 单批次基线
- [Batch2]                    → 单批次基线
- [Batch3]                    → 单批次基线
- [Batch1, Batch2]            → 2批次
- [Batch1, Batch3]            → 2批次
- [Batch2, Batch3]            → 2批次
- [Batch1, Batch2, Batch3]    → 3批次
```

**预期发现**:
- 批次数量 vs 整合难度关系
- 不同批次组合的兼容性差异

---

### 实验2: 细胞类型重叠度效应
**问题**: 批次间细胞类型重叠度如何影响整合效果？

```
方法: 从完整数据中选择特定细胞类型子集

paul15 变体:
- 全类型 (19种)              → 100% 重叠
- 仅髓系 (Mo, Neu, Baso)     → 部分重叠测试
- 仅红系 (Ery, MEP)          → 部分重叠测试
- 随机移除某些类型           → 控制重叠度

pbmc3k 变体:
- 全类型 (8种)               → 100% 重叠
- 仅T细胞 (CD4, CD8)         → 部分重叠
- 仅髓系 (Mono, DC)          → 部分重叠
- 随机子集                   → 控制重叠度
```

**预期发现**:
- 细胞类型重叠度 vs 整合效果曲线
- 识别"临界点"：低于某重叠度，整合效果急剧下降

---

### 实验3: 批次不平衡度效应
**问题**: 批次间细胞数量不平衡如何影响整合？

```
方法: 对平衡数据进行子采样

paul15 (原本平衡: 908/906/916):
- 轻度不平衡: 60% / 30% / 10%
- 中度不平衡: 80% / 15% / 5%
- 重度不平衡: 90% / 8% / 2%

pbmc3k (原本略不平衡: 1056/921/661):
- 平衡化: 各1/3
- 加重不平衡: 70% / 20% / 10%
```

**预期发现**:
- 不平衡度 vs 整合效果关系
- 小批次细胞类型保留率

---

### 实验4: 方法对比矩阵
**问题**: 不同方法在不同数据特征下的表现如何？

```
方法列表:
1. No Integration (基线)
2. Harmony
3. scVI
4. Scanorama (待安装)
5. BBKNN (待安装)

测试矩阵:
- 每个数据集变体 × 每个方法
- 记录: batch_correction, bio_conservation, total_score
- 计算: Pareto前沿
```

---

## 数据生成代码

### 批次子集生成
```python
def create_batch_subsets(adata, base_name):
    """生成不同批次组合的数据集"""
    batches = adata.obs.batch.unique()
    datasets = []
    
    # 单批次
    for b in batches:
        subset = adata[adata.obs.batch == b].copy()
        datasets.append((subset, f"{base_name}_batch{b}", {"batches": [b]}))
    
    # 两批次组合
    for i, b1 in enumerate(batches):
        for b2 in batches[i+1:]:
            subset = adata[adata.obs.batch.isin([b1, b2])].copy()
            datasets.append((subset, f"{base_name}_{b1}{b2}", {"batches": [b1, b2]}))
    
    # 全批次
    datasets.append((adata.copy(), f"{base_name}_all", {"batches": list(batches)}))
    
    return datasets
```

### 细胞类型子集生成
```python
def create_celltype_subsets(adata, base_name, overlap_ratios=[0.3, 0.5, 0.7, 1.0]):
    """生成不同细胞类型重叠度的数据集"""
    datasets = []
    cell_types = adata.obs.cell_type.unique()
    
    for ratio in overlap_ratios:
        n_types = int(len(cell_types) * ratio)
        selected_types = np.random.choice(cell_types, n_types, replace=False)
        
        subset = adata[adata.obs.cell_type.isin(selected_types)].copy()
        datasets.append((subset, f"{base_name}_overlap{ratio}", 
                        {"overlap_ratio": ratio, "n_types": n_types}))
    
    return datasets
```

---

## 预期数据集规模

| 实验 | paul15 变体数 | pbmc3k 变体数 | 总计 |
|------|--------------|---------------|------|
| 批次子集 | 5 | 7 | 12 |
| 细胞类型重叠 | 4 | 4 | 8 |
| 批次不平衡 | 3 | 2 | 5 |
| **总计** | **12** | **13** | **25** |

× 5种方法 = **125次整合运行**

---

## 时间安排

### 第1天 (今天)
- [ ] 生成所有数据集变体
- [ ] 验证数据集质量
- [ ] 启动批量训练 (后台)

### 第2-3天
- [ ] 监控训练进度
- [ ] 收集结果
- [ ] 初步分析

### 第4-5天
- [ ] 深度分析
- [ ] 可视化
- [ ] 撰写发现报告

---

## 成功标准

1. **数据层面**: 生成25+个高质量数据集变体
2. **训练层面**: 完成100+次整合运行
3. **发现层面**: 识别至少1个普适规律
4. **模型层面**: 训练预测模型 (MAE < 0.1)

---

*计划制定: 2026-04-28*
