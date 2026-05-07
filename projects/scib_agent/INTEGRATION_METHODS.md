# 单细胞批次整合方法大全

## 我们目前集成的 5 种

| 方法 | 类型 | 状态 | 安装命令 |
|------|------|------|---------|
| No Integration | 基线 | ✅ 可用 | 无需安装 |
| Harmony | 线性校正 | ❌ 未安装 | `pip install harmonypy` |
| scVI | 深度生成模型 | ✅ 可用 | 已安装 (scvi-tools) |
| Scanorama | MNN-based | ❌ 未安装 | `pip install scanorama` |
| BBKNN | 图-based | ❌ 未安装 | `pip install bbknn` |

---

## 其他值得考虑的方法

### 1. **Seurat CCA** (Canonical Correlation Analysis)
- **类型**: 线性子空间对齐
- **特点**: Seurat 包的经典方法，找跨批次共享的相关基因空间
- **适用**: 细胞类型高度重叠的数据集
- **安装**: `pip install seurat` (R) 或 `pip install scanpy-seurat`
- **论文**: Butler et al. 2018, Nature Biotechnology

### 2. **LIGER** (Linked Inference of Genomic Experimental Relationships)
- **类型**: 非负矩阵分解 (NMF)
- **特点**: 分解为共享因子和批次特异因子，适合异质性高的数据
- **适用**: 跨物种、跨组织、技术差异大的数据
- **安装**: `pip install liger`
- **论文**: Welch et al. 2019, Cell

### 3. **Conos** (Clustering On Network Of Samples)
- **类型**: 图-based 整合
- **特点**: 构建跨样本的邻居图，保留局部结构
- **适用**: 大规模数据集，样本数很多
- **安装**: `pip install conos`
- **论文**: Barkas et al. 2019, Nature Methods

### 4. **scGen** (Single Cell Generative Model)
- **类型**: 条件 VAE
- **特点**: 不仅能整合，还能预测扰动效应
- **适用**: 有扰动信息的数据（药物处理、基因敲除）
- **安装**: `pip install scgen`
- **论文**: Lotfollahi et al. 2019, Nature Methods

### 5. **DESC** (Deep Embedded Single Cell Clustering)
- **类型**: 深度学习聚类
- **特点**: 迭代聚类 + 批次校正联合优化
- **适用**: 批次效应与生物学信号耦合的情况
- **安装**: `pip install desc`
- **论文**: Li et al. 2020, Nature Communications

### 6. **FastMNN** (Fast Mutual Nearest Neighbors)
- **类型**: MNN 改进版
- **特点**: 比原始 MNN 快，内存友好
- **适用**: 大规模数据
- **安装**: `pip install mnnpy`
- **论文**: Haghverdi et al. 2018, Nature Biotechnology

### 7. **scMerge** (Single Cell Merge)
- **类型**: 基于控制基因集的整合
- **特点**: 利用 stably expressed genes (SEGs) 作为锚点
- **适用**: 有已知控制基因集的数据
- **安装**: `pip install scmerge`
- **论文**: Lin et al. 2019, PNAS

### 8. **ZINB-WaVE** (Zero-Inflated Negative Binomial)
- **类型**: 统计模型降维
- **特点**: 直接建模 count 数据的零膨胀特性
- **适用**: 需要保留不确定性估计的场景
- **安装**: `pip install zinbwave` (Bioconductor)
- **论文**: Risso et al. 2018, Nature Communications

---

## 方法选择建议

### 按数据规模
| 规模 | 推荐方法 |
|------|---------|
| < 5k 细胞 | Harmony, scVI |
| 5k-50k 细胞 | Scanorama, BBKNN, scVI |
| > 50k 细胞 | BBKNN, Conos, FastMNN |

### 按批次特性
| 特性 | 推荐方法 |
|------|---------|
| 批次效应线性 | Harmony |
| 批次效应非线性 | scVI, DESC |
| 细胞类型部分重叠 | Scanorama, LIGER |
| 跨物种/组织 | LIGER, Conos |
| 有扰动信息 | scGen |

### 按计算资源
| 资源 | 推荐方法 |
|------|---------|
| 有限 (CPU only) | Harmony, BBKNN, Scanorama |
| 有 GPU | scVI, DESC, scGen |
| 大规模集群 | Conos, FastMNN |

---

## 安装计划

### 第一阶段（立即安装）
```bash
pip install harmonypy scanorama bbknn
```

### 第二阶段（后续考虑）
```bash
pip install liger conos scgen
```

### 第三阶段（按需安装）
- DESC, scMerge, ZINB-WaVE 等

---

## 参考

- scIB benchmark: https://github.com/theislab/scib
- 方法综述: Luecken et al. 2022, Nature Methods
