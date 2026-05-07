# scIB 整合方法系统性分析

> **目标**：深入理解每种整合方法的设计哲学、适用场景和局限性，而非仅作为黑箱工具使用。

---

## 方法概览

| 方法 | 类型 | 核心思想 | 发表时间 | 作者团队 |
|------|------|---------|---------|---------|
| **No Integration** | 基线 | 直接合并，保留原始差异 | - | - |
| **Harmony** | 线性校正 | 迭代软聚类 + 线性校正 | 2019 | Ilya Korsunsky (Broad Institute) |
| **scVI** | 深度生成模型 | VAE 学习低维潜在空间 | 2018 | Nir Yosef Lab (Berkeley) |
| **Scanorama** | 基于 MNN | 相互最近邻匹配 + 校正 | 2019 | Brian Hie (MIT/Stanford) |
| **BBKNN** | 图-based | 批次平衡 KNN 图构建 | 2019 | Krzysztof Polanski (Sanger) |

---

## 1. No Integration（不整合）

### 1.1 解决什么问题
作为**基线对照**，回答：如果不做任何批次校正，数据会是什么样？

### 1.2 核心原理
```
原始数据 → 标准化 → log1p → PCA → 聚类/可视化
```
直接合并多个批次，不做任何显式的批次效应校正。

### 1.3 适用场景
- 批次效应很弱的数据
- 需要保留批次间真实生物学差异时
- 作为其他方法的性能基准

### 1.4 优缺点
| 优点 | 缺点 |
|------|------|
| 最简单，无额外假设 | 批次效应强时完全失效 |
| 不会过度校正 | 技术噪音淹没生物学信号 |
| 计算最快 | 聚类按批次而非细胞类型 |

---

## 2. Harmony

### 2.1 解决什么问题
**线性批次校正** —— 假设批次效应是线性的，通过迭代软聚类找到共享的细胞类型，然后对每个聚类中心进行线性校正。

### 2.2 核心原理
```
1. PCA 降维 → 50维空间
2. 迭代软聚类（fuzzy clustering）
   - 每个细胞以概率属于多个聚类
   - 聚类中心按批次分别计算
3. 线性校正：将各批次的聚类中心对齐到全局中心
4. 重复 2-3 直到收敛
```

**关键假设**：批次效应在不同细胞类型中是相似的（可加性模型）。

### 2.3 作者与发表
- **论文**: Fast, sensitive and accurate integration of single-cell data with Harmony
- **期刊**: Nature Methods (2019)
- **第一作者**: Ilya Korsunsky
- **单位**: Broad Institute, Harvard Medical School
- **代码**: https://github.com/immunogenomics/harmony

### 2.4 适用场景
✅ **适合：**
- 批次效应相对简单（近似线性）
- 细胞类型在批次间有重叠
- 大规模数据集（计算效率高）
- 需要保留稀疏性的下游分析

❌ **不适合：**
- 批次效应与生物学信号耦合（如不同批次的细胞处于不同分化阶段）
- 极端批次不平衡（某个批次细胞极少）
- 非线性批次效应

### 2.5 优缺点
| 优点 | 缺点 |
|------|------|
| 计算极快（线性操作） | 假设批次效应是线性的 |
| 内存友好 | 可能过度校正（抹除真实差异）|
| 软聚类处理异质性 | 对批次不平衡敏感 |
| 广泛验证，社区成熟 | 需要细胞类型有一定重叠 |

---

## 3. scVI (Single-Cell Variational Inference)

### 3.1 解决什么问题
**深度生成模型整合** —— 用变分自编码器（VAE）学习一个批次无关的低维潜在空间，同时建模数据的随机性（dropout、测序深度）。

### 3.2 核心原理
```
1. 输入：原始 count 数据 + 批次标签
2. 编码器：学习细胞到潜在空间的映射 q(z|x,s)
   - s = 批次标签（categorical）
   - z = 潜在表示（批次无关）
3. 解码器：从潜在空间重建原始数据 p(x|z,s)
   - 使用零膨胀负二项分布（ZINB）建模 dropout
4. 训练目标：ELBO（证据下界）
   - 重建损失 + KL 散度正则化
5. 输出：潜在空间 z（用于聚类、可视化）
```

**关键创新**：
- 直接在原始 count 空间操作（不需要预先标准化）
- ZINB 损失函数建模单细胞数据的 dropout 特性
- 批次信息只在解码器使用，潜在空间 z 是批次无关的

### 3.3 作者与发表
- **论文**: Deep generative modeling for single-cell transcriptomics
- **期刊**: Nature Methods (2018)
- **第一作者**: Romain Lopez
- **通讯作者**: Nir Yosef
- **单位**: UC Berkeley, Rabadan Lab
- **代码**: https://github.com/scverse/scvi-tools
- **后续**: scVI 已发展为 scvi-tools 生态系统，包含多个模型变体

### 3.4 适用场景
✅ **适合：**
- 复杂非线性批次效应
- 不同测序深度/技术平台的数据
- 需要不确定性量化的场景
- 与深度学习下游任务结合

❌ **不适合：**
- 极小数据集（VAE 需要足够数据训练）
- 计算资源受限
- 需要可解释性强的场景（黑箱模型）
- 批次标签未知

### 3.5 优缺点
| 优点 | 缺点 |
|------|------|
| 建模复杂非线性关系 | 计算成本高（需要 GPU）|
| 处理 dropout 和测序深度差异 | 需要调参（学习率、网络结构）|
| 潜在空间可用于多种下游任务 | 小数据集可能过拟合 |
| 概率模型提供不确定性 | 黑箱，难解释 |
| 持续活跃开发（scvi-tools） | 版本更新快，API 可能变化 |

---

## 4. Scanorama

### 4.1 解决什么问题
**基于相互最近邻（MNN）的整合** —— 找到不同批次中相似的细胞对，基于这些"锚点"进行批次校正，保留仅在一个批次中出现的细胞类型。

### 4.2 核心原理
```
1. 对每个数据集独立进行 PCA
2. 寻找相互最近邻（MNN）对
   - 细胞 A 在批次 1 中，最近邻是批次 2 中的细胞 B
   - 细胞 B 在批次 2 中，最近邻也是细胞 A
   → 构成 MNN 对，认为是同一细胞类型
3. 基于 MNN 对计算批次间的变换（线性或非线性）
4. 应用变换校正批次效应
5. 保留未匹配的细胞（仅在一个批次中出现的细胞类型）
```

**关键创新**：
- MNN 对作为"锚点"，不需要预先知道细胞类型标签
- 不对称处理：只校正批次间的差异，保留批次内的结构
- 可以处理部分重叠的细胞类型

### 4.3 作者与发表
- **论文**: Efficient integration of heterogeneous single-cell transcriptomes using Scanorama
- **期刊**: Nature Biotechnology (2019)
- **第一作者**: Brian Hie
- **通讯作者**: Bryan Bryson, Bonnie Berger
- **单位**: MIT, Stanford
- **代码**: https://github.com/brianhie/scanorama

### 4.4 适用场景
✅ **适合：**
- 细胞类型部分重叠的数据集
- 需要保留批次特有细胞类型
- 不同技术平台的数据（如 10x vs Smart-seq2）
- 中等规模数据集

❌ **不适合：**
- 细胞类型完全不重叠（找不到 MNN）
- 批次效应极强（MNN 匹配困难）
- 极大规模数据集（MNN 计算成本高）

### 4.5 优缺点
| 优点 | 缺点 |
|------|------|
| 保留批次特有细胞类型 | 依赖 MNN 质量 |
| 不需要细胞类型标签 | 批次效应强时 MNN 难找 |
| 可解释性强（基于锚点） | 计算成本随样本数增长 |
| 适用于异质性高的数据 | 对参数敏感（k-NN 的 k 值）|

---

## 5. BBKNN (Batch Balanced KNN)

### 5.1 解决什么问题
**图-based 批次平衡** —— 不修改基因表达矩阵，而是在构建邻居图时强制批次平衡，使得每个细胞的邻居来自不同批次。

### 5.2 核心原理
```
1. PCA 降维
2. 对每个细胞，在每个批次内分别找 k 个最近邻
3. 合并各批次的邻居，形成批次平衡的邻居列表
4. 基于平衡邻居构建 KNN 图
5. 在图上进行聚类、UMAP 等分析
```

**关键创新**：
- 不修改表达数据，只修改邻居图
- 强制批次平衡，避免批次聚集
- 可以与任何基于图的下游分析结合

### 5.3 作者与发表
- **论文**: BBKNN: fast batch alignment of single cell transcriptomes
- **期刊**: Bioinformatics (2019)
- **第一作者**: Krzysztof Polanski
- **通讯作者**: Sarah Teichmann
- **单位**: Wellcome Sanger Institute
- **代码**: https://github.com/Teichlab/bbknn

### 5.4 适用场景
✅ **适合：**
- 需要保留原始表达数据的场景
- 与基于图的分析流程结合（如 Scanpy 默认流程）
- 批次数量多且相对平衡
- 快速探索性分析

❌ **不适合：**
- 批次极度不平衡
- 需要修改表达矩阵的下游分析
- 批次间细胞类型差异大（强制平衡可能引入错误邻居）

### 5.5 优缺点
| 优点 | 缺点 |
|------|------|
| 不修改表达数据 | 批次不平衡时效果差 |
| 计算快（只改邻居图） | 可能引入批次间的错误连接 |
| 与 Scanpy 无缝集成 | 不适用于需要校正后矩阵的分析 |
| 简单直观 | 对细胞类型差异敏感 |

---

## 方法选择决策树

```
数据特征分析
    │
    ├── 批次效应强度？
    │   ├── 弱 → No Integration
    │   └── 强 → 继续
    │
    ├── 细胞类型重叠度？
    │   ├── 部分重叠 → Scanorama (保留特有类型)
    │   └── 高度重叠 → 继续
    │
    ├── 批次效应类型？
    │   ├── 线性 → Harmony (快且稳)
    │   └── 非线性/复杂 → scVI
    │
    └── 需要保留原始矩阵？
        ├── 是 → BBKNN
        └── 否 → 上述选择
```

---

## 关键洞察

### 1. 方法设计哲学差异
| 方法 | 哲学 | 干预层面 |
|------|------|---------|
| Harmony | 线性校正 | 修改 PCA 空间 |
| scVI | 生成模型 | 学习新潜在空间 |
| Scanorama | 锚点匹配 | 基于 MNN 校正 |
| BBKNN | 图重构 | 修改邻居关系 |

### 2. 没有银弹
- **Harmony** 快但假设线性
- **scVI** 强但需要数据和算力
- **Scanorama** 灵活但依赖 MNN 质量
- **BBKNN** 轻量但不修改数据

### 3. scIB 评估框架的价值
scIB 论文的核心贡献不是提出新方法，而是建立了**统一的评估体系**：
- Batch correction metrics（批次校正程度）
- Bio conservation metrics（生物学信号保留）
- 两者的权衡（trade-off）

这使得不同方法可以在同一套标准下公平比较。

---

## 参考文献

1. Korsunsky et al. (2019). Fast, sensitive and accurate integration of single-cell data with Harmony. *Nature Methods*.
2. Lopez et al. (2018). Deep generative modeling for single-cell transcriptomics. *Nature Methods*.
3. Hie et al. (2019). Efficient integration of heterogeneous single-cell transcriptomes using Scanorama. *Nature Biotechnology*.
4. Polanski et al. (2019). BBKNN: fast batch alignment of single cell transcriptomes. *Bioinformatics*.
5. Luecken et al. (2022). Benchmarking atlas-level data integration in single-cell genomics. *Nature Methods* (scIB).

---

*分析完成时间: 2026-04-27*
*下一步: 针对具体数据集特征，设计方法推荐策略*
