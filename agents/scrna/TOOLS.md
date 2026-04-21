# scRNA Agent Tools - 单细胞分析工具集

## 核心工具

### 1. 数据读取与质控
- `scanpy.read_10x_h5()` - 读取 10X 数据
- `scanpy.pp.filter_cells()` - 细胞过滤
- `scanpy.pp.filter_genes()` - 基因过滤
- 质控可视化 (n_genes, n_counts, percent_mito)

### 2. 预处理
- 归一化: `scanpy.pp.normalize_total()` + `scanpy.pp.log1p()`
- 高变基因: `scanpy.pp.highly_variable_genes()`
- 缩放: `scanpy.pp.scale()`

### 3. 降维与聚类
- PCA: `scanpy.pp.pca()`
- 邻居图: `scanpy.pp.neighbors()`
- UMAP: `scanpy.tl.umap()`
- 聚类: `scanpy.tl.leiden()` / `scanpy.tl.louvain()`

### 4. 可视化
- UMAP: `scanpy.pl.umap()`
- 小提琴图: `scanpy.pl.violin()`
- 热图: `scanpy.pl.heatmap()`
- 点图: `scanpy.pl.dotplot()`

### 5. 差异表达
- `scanpy.tl.rank_genes_groups()`
- `scanpy.tl.filter_rank_genes_groups()`

### 6. 细胞类型注释
- 基于 marker 基因
- 自动注释工具 (scType, SingleR)

## 常用数据库
- CellMarker
- PanglaoDB
- CellTypist

## 输出规范
- 所有图表保存为 PDF/SVG
- 结果表格保存为 CSV
- 分析流程保存为 Jupyter Notebook
