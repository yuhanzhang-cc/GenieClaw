# 肺癌单细胞分析项目

## 项目目标
使用 Virtual Lab Director 分析真实单细胞数据，筛选潜在治疗靶点。

## 目录结构

```
lung_cancer_analysis/
├── data/              # 原始数据和处理后的数据
│   ├── raw/           # 原始下载数据
│   └── processed/     # 处理后的数据
├── scripts/           # 分析脚本
├── results/           # 分析结果
└── docs/              # 文档和报告
```

## 已获取的真实数据

### ✅ 成功下载

| 文件名 | 大小 | 细胞数 | 基因数 | 来源 |
|--------|------|--------|--------|------|
| `pbmc3k_processed.h5ad` | 5.6M | 2,700 | 32,738 | Scanpy 内置 |
| `pbmc3k_processed_v2.h5ad` | 23.5M | 2,638 | 1,838 | Scanpy 内置 |

### 细胞类型分布 (pbmc3k_processed_v2)
- CD4 T cells: 1,144
- CD14+ Monocytes: 480
- B cells: 342
- CD8 T cells: 316
- NK cells: 154
- FCGR3A+ Monocytes: 150
- Dendritic cells: 37
- Megakaryocytes: 15

### ❌ 下载失败
- TISCH2 直接下载
- GEO FTP (GSE127465) - 网络慢/中断
- Figshare/Harvard Dataverse - 链接失效
- Zenodo - 返回 HTML
- GitHub 上的 NSCLC_small.h5ad - Git LFS 指针文件

## 数据说明

目前获取的是 **PBMC（外周血单核细胞）** 真实数据，虽然不是肺癌组织数据，但：
1. 是真实实验数据，非模拟
2. 包含免疫细胞类型（T细胞、B细胞、单核细胞等）
3. 可用于测试 Virtual Lab Director 的工作流程
4. 可作为基础数据，后续添加肿瘤特征

## 下一步计划

1. ✅ 获取真实单细胞数据（已完成）
2. [ ] 运行 Virtual Lab Director 分析
3. [ ] 尝试获取真实肺癌组织数据（TISCH2/GEO 手动下载）
4. [ ] 整合分析结果

## 记录

- 2026-04-20: 创建项目目录
- 2026-04-20: 成功下载 2 个真实 PBMC 数据集
