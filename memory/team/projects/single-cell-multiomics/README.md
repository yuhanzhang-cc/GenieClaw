# Single-Cell Multiomics Project

_肺癌单细胞多组学分析项目_

---

## 📊 项目状态

**当前阶段:** 数据准备 / 流程搭建

**最后更新:** 2026-04-21

---

## 🎯 目标

1. 建立完整的 scRNA-seq 分析流程
2. 筛选潜在治疗靶点
3. 整合多组学数据（scRNA + scATAC）

---

## 📁 数据现状

### 已有数据

| 文件 | 大小 | 细胞数 | 基因数 | 来源 | 状态 |
|------|------|--------|--------|------|------|
| `pbmc3k_processed.h5ad` | 5.6M | 2,700 | 32,738 | Scanpy | ✅ 可用 |
| `pbmc3k_processed_v2.h5ad` | 23.5M | 2,638 | 1,838 | Scanpy | ✅ 可用 |
| `NSCLC_small.h5ad` | 63B | - | - | GitHub | ❌ 损坏 |

**说明:** 当前为 PBMC（外周血）数据，非肺癌组织，但为真实实验数据

### 细胞类型分布 (pbmc3k_processed_v2)
- CD4 T cells: 1,144
- CD14+ Monocytes: 480
- B cells: 342
- CD8 T cells: 316
- NK cells: 154
- FCGR3A+ Monocytes: 150
- Dendritic cells: 37
- Megakaryocytes: 15

---

## ✅ 已完成

- [x] 创建项目目录结构
- [x] 获取真实单细胞数据（PBMC）
- [x] Virtual Lab Director 初步测试
- [x] 建立团队知识库系统

---

## 🔄 待办事项

### 高优先级
- [ ] 决定数据策略（用现有 PBMC / 继续找肺癌数据）
- [ ] 开始数据 QC 和预处理
- [ ] 建立标准分析流程

### 中优先级
- [ ] 获取真实肺癌组织数据（TISCH2/GEO）
- [ ] scATAC-seq 数据整合方案
- [ ] 靶点筛选算法优化

### 低优先级
- [ ] 自动化报告生成
- [ ] 交互式可视化界面

---

## 📂 相关文件

- 项目目录: `projects/lung_cancer_analysis/`
- 数据位置: `projects/lung_cancer_analysis/data/raw/`
- 历史记录: `memory/feishu/2026-04-21.md`

---

## 📝 决策记录

| 日期 | 决策 | 背景 |
|------|------|------|
| 2026-04-20 | 使用 PBMC 真实数据作为起点 | 外部肺癌数据下载失败 |
| 2026-04-21 | 建立团队知识库 | 统一信息管理和记忆 |

---

*下次更新: 确定数据策略后*
