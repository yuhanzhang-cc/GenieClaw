# 单细胞数据集收集计划

_目标：为 scIB Agent 训练收集至少10个高质量多批次单细胞数据集_

---

## 已确认可用数据集

### 1. paul15 (小鼠骨髓)
- **来源**: scIB benchmark / Scanpy内置
- **状态**: ✅ 已获取
- **细胞数**: 2,730 | **基因数**: 3,451 | **批次数**: 3
- **批次键**: `batch` | **标签键**: `paul15_clusters`
- **特点**: 真实技术批次，19种细胞类型，批次相对平衡
- **本地路径**: `data/scib_benchmark/paul15_with_batch.h5ad`

### 2. pbmc3k (人外周血)
- **来源**: 10x Genomics / Scanpy
- **状态**: ✅ 已获取
- **细胞数**: 2,638 | **基因数**: 1,838 | **批次数**: 3
- **批次键**: `batch` | **标签键**: `louvain`
- **特点**: 真实技术批次，8种细胞类型
- **本地路径**: `data/scib_benchmark/pbmc3k_scib_ready.h5ad`

---

## 高优先级获取数据集

### 3. Pancreas (人类胰腺)
- **来源**: scIB benchmark / Figshare
- **细胞数**: ~16,000 | **批次数**: 4 (CelSeq, CelSeq2, Fluidigm, SMART-Seq2)
- **批次键**: `batch` | **标签键**: `cell_type`
- **下载**: https://ndownloader.figshare.com/files/24539828
- **论文**: scIB benchmark (Luecken et al., 2022)
- **质量**: ⭐⭐⭐⭐⭐ 经典benchmark数据集

### 4. Lung (人类肺)
- **来源**: scIB benchmark
- **细胞数**: ~10,000 | **批次数**: 3
- **批次键**: `batch` | **标签键**: `cell_type`
- **特点**: 多种测序协议
- **质量**: ⭐⭐⭐⭐⭐ 真实批次效应

### 5. Immune (人类免疫)
- **来源**: scIB benchmark
- **细胞数**: ~15,000 | **批次数**: 5
- **批次键**: `batch` | **标签键**: `cell_type`
- **特点**: 跨捐赠者批次
- **质量**: ⭐⭐⭐⭐⭐ 强批次效应

---

## 中等优先级数据集

### 6. Mouse Brain (小鼠脑)
- **来源**: 10x Genomics / Mouse Brain Atlas
- **细胞数**: ~100,000+ | **批次数**: 多批次
- **获取方式**: CellXGene Census
- **特点**: 大规模 atlas 数据

### 7. Human Cortex (人类皮层)
- **来源**: Linnarsson Lab / Mouse Brain Atlas
- **细胞数**: ~50,000 | **批次数**: 多批次
- **获取方式**: https://mousebrain.org/

### 8. COVID-19 PBMC
- **来源**: COVID-19 Cell Atlas
- **细胞数**: ~100,000+ | **批次数**: 多患者
- **特点**: 疾病状态差异
- **获取**: https://www.covid19cellatlas.org/

---

## 大规模 Atlas 数据集 (CellXGene)

### 9. Human Cell Atlas (部分)
- **来源**: CellXGene Census
- **细胞数**: 百万级
- **获取方式**:
```python
import cellxgene_census as cx
census = cx.open_soma()
# 按组织/疾病筛选
```

### 10. Tabula Sapiens
- **来源**: Tabula Sapiens Consortium
- **细胞数**: ~500,000 | **批次数**: 多器官
- **获取**: https://tabula-sapiens-portal.ds.czbiohub.org/

---

## 数据获取策略

### 策略A: 直接下载 (推荐)
1. scIB benchmark 数据集 - 已验证质量
2. 10x Genomics 官方数据 - 格式标准

### 策略B: CellXGene Census
```python
import cellxgene_census as cx

# 获取多批次数据
census = cx.open_soma(census_version="stable")

# 示例：获取肺组织数据
adata = cx.get_anndata(
    census=census,
    organism="Homo sapiens",
    obs_value_filter="tissue_general == 'lung' and is_primary_data == True",
    column_names={"obs": ["dataset_id", "cell_type", "donor_id"]}
)
# dataset_id 或 donor_id 可作为 batch_key
```

### 策略C: 数据增强
从现有2个数据集生成更多变体：
- 批次子集 (已生成30个变体)
- 细胞类型子集
- 批次不平衡变体
- 伪批次变体

---

## 下一步行动

### 立即执行
- [ ] 下载 Pancreas 数据集
- [ ] 下载 Lung 数据集
- [ ] 下载 Immune 数据集

### 短期 (本周)
- [ ] 安装 cellxgene-census
- [ ] 从 CellXGene 获取 Mouse Brain 数据
- [ ] 数据增强生成100+变体

### 中期
- [ ] 整合所有数据到统一 pipeline
- [ ] 自动化数据验证
- [ ] 训练模型 v2

---

## 质量评估标准

| 指标 | 最低要求 | 理想值 |
|------|---------|--------|
| 细胞数 | >1000 | >5000 |
| 基因数 | >1000 | >3000 |
| 批次数 | >=2 | >=3 |
| 细胞类型数 | >=3 | >=5 |
| 批次平衡度 | >0.1 | >0.2 |

---

*计划制定: 2026-04-29*
