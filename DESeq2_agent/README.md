# DESeq2 Agent - Differential Expression Analysis

A modular DESeq2-based differential expression analysis system with comprehensive reporting and enrichment analysis.

## Features

- **Complete DESeq2 pipeline**: Import → Filter → Normalize → Differential expression
- **Comprehensive outputs**: 
  - Volcano plot
  - Top 50 DEGs table
  - Full results table
  - Quality control plots (PCA, sample distances)
  - Natural language interpretation
- **GO/KEGG Enrichment Analysis** (clusterProfiler):
  - BP/CC/MF separate enrichment tables
  - Bar plots + dot plots for each ontology
  - KEGG pathway maps with gene highlighting
  - Significant gene lists
- **GSEA (Gene Set Enrichment Analysis)**:
  - KEGG pathways GSEA
  - GO terms GSEA (BP/CC/MF)
  - Enrichment score (ES) and normalized enrichment score (NES)
  - P-value and FDR (p.adjust) filtering
  - Classic enrichment curve plots
- **Dual interface**: CLI + Python API
- **Modular agents**: Similar architecture to CRISPR off-target agent

## Project Structure

```
DESeq2_agent/
├── README.md
├── requirements.txt
├── config/
│   └── default.yaml          # Analysis parameters
├── data/
│   ├── raw/                  # Input count matrix
│   └── processed/            # Intermediate outputs
├── src/
│   ├── main.py               # CLI entry point
│   ├── pipeline.py           # Pipeline orchestration
│   ├── models/
│   │   └── schema.py         # Data models
│   ├── agents/
│   │   ├── data_loader.py    # Agent 1: Load and validate data
│   │   ├── deseq2_analyzer.py # Agent 2: Run DESeq2 analysis
│   │   ├── result_processor.py # Agent 3: Process and filter results
│   │   ├── visualizer.py     # Agent 4: Generate plots
│   │   ├── llm_interpreter.py # Agent 5: Generate interpretation
│   │   ├── enrichment_analyzer.py # Agent 6: GO/KEGG enrichment
│   │   └── gsea_analyzer.py  # Agent 7: GSEA analysis
│   └── utils/
│       ├── io.py             # File I/O
│       └── r_interface.py    # R subprocess interface
├── output/                   # Analysis results
└── tests/                    # Unit tests
```

## Installation

### Prerequisites

- Python 3.10+
- R 4.3+ with DESeq2 and clusterProfiler installed

### R Dependencies

```r
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c(
    "DESeq2",
    "EnhancedVolcano",
    "pheatmap",
    "ggplot2",
    "dplyr",
    "clusterProfiler",
    "org.Hs.eg.db",
    "enrichplot",
    "pathview"
))
```

### Python Dependencies

```bash
pip install -r requirements.txt
```

## Usage

### CLI

```bash
python -m src.main \
    --counts data/raw/counts.csv \
    --metadata data/raw/sample_info.csv \
    --condition condition \
    --outdir output/analysis_run1
```

### Python API

```python
from src.pipeline import DESeq2Pipeline

pipeline = DESeq2Pipeline()
result = pipeline.run(
    counts_path="data/raw/counts.csv",
    metadata_path="data/raw/sample_info.csv",
    condition_col="condition",
    outdir="output/analysis_run1",
    run_enrichment=True,  # Enable GO/KEGG enrichment
    run_gsea=True,        # Enable GSEA
)
```

### Configuration

Create a `config.yaml` to customize analysis parameters:

```yaml
# DESeq2 parameters
deseq2:
  alpha: 0.05
  lfc_threshold: 0

# Results filtering
results:
  padj_threshold: 0.05
  lfc_threshold: 1
  top_n: 50

# Enrichment analysis
enrichment:
  enabled: true
  pvalue_cutoff: 0.05
  qvalue_cutoff: 0.2
  top_n: 15
  kegg_maps_n: 5

# GSEA parameters
gsea:
  enabled: true
  pvalue_cutoff: 0.05
  top_n: 10
```

## Input Format

Supports both CSV and TSV formats (auto-detected by file extension).

### Count Matrix (CSV or TSV)
- Rows: Genes (gene_id as first column)
- Columns: Samples
- Values: Raw counts (integers)

**CSV example:**
```
gene_id,sample_A1,sample_A2,sample_B1,sample_B2
ENSG00000000003,100,120,80,90
ENSG00000000005,50,45,60,55
...
```

**TSV example:**
```
gene_id	sample_A1	sample_A2	sample_B1	sample_B2
ENSG00000000003	100	120	80	90
ENSG00000000005	50	45	60	55
...
```

### Sample Metadata (CSV or TSV)
- Rows: Samples (must match count matrix column names)
- Columns: Sample attributes
- Must include condition column for comparison

**CSV example:**
```
sample,condition,batch
sample_A1,control,1
sample_A2,control,1
sample_B1,treatment,1
sample_B2,treatment,1
```

## Output

```
output/
├── deseq2_results.csv          # All genes with stats
├── top50_degs.csv              # Top 50 differentially expressed
├── volcano_plot.png            # Volcano plot
├── pca_plot.png                # PCA plot
├── sample_distances.png        # Sample distance heatmap
├── report.json                 # Structured results
├── summary.txt                 # Text summary
├── interpretation.txt          # LLM interpretation
├── enrichment/                 # GO/KEGG enrichment results
│   ├── GO_BP_enrichment.csv
│   ├── GO_CC_enrichment.csv
│   ├── GO_MF_enrichment.csv
│   ├── KEGG_enrichment.csv
│   ├── GO_BP_barplot.png
│   ├── GO_BP_dotplot.png
│   ├── GO_CC_barplot.png
│   ├── GO_CC_dotplot.png
│   ├── GO_MF_barplot.png
│   ├── GO_MF_dotplot.png
│   ├── KEGG_barplot.png
│   ├── KEGG_dotplot.png
│   ├── kegg_maps/              # KEGG pathway maps
│   │   ├── hsa04110.highlighted.png
│   │   └── ...
│   └── *_significant_genes.txt # Genes per enriched term
└── gsea/                       # GSEA results
    ├── GSEA_KEGG_results.csv
    ├── GSEA_GO_BP_results.csv
    ├── GSEA_GO_CC_results.csv
    ├── GSEA_GO_MF_results.csv
    ├── GSEA_summary_table.csv
    └── GSEA_*_plot_*.png       # Enrichment curve plots
```

## Enrichment Analysis Details

### GO Enrichment (clusterProfiler)

**Output columns:**
- `ID`: GO term ID
- `Description`: GO term description
- `GeneRatio`: Enriched genes / Total genes in term
- `BgRatio`: Background ratio
- `pvalue`: Raw p-value
- `p.adjust`: BH-adjusted p-value
- `qvalue`: Q-value
- `geneID`: Semicolon-separated gene symbols
- `Count`: Number of enriched genes

### KEGG Enrichment

**Output columns:**
- `ID`: KEGG pathway ID
- `Description`: Pathway description
- `GeneRatio`, `BgRatio`, `pvalue`, `p.adjust`, `qvalue`, `geneID`, `Count`

**Pathway Maps:**
- Generated using `pathview`
- Top N pathways colored by DEG presence

### GSEA Results

**Output columns:**
- `ID`: Pathway/term ID
- `Description`: Pathway/term name
- `setSize`: Gene set size
- `enrichmentScore` (ES): Raw enrichment score
- `NES`: Normalized enrichment score
- `pvalue`: Raw p-value
- `p.adjust`: BH-adjusted p-value (FDR)
- `rank`: Position in ranked list
- `leading_edge`: Leading edge metrics
- `core_enrichment`: Genes in leading edge

**Significance threshold:** p.adjust < 0.05

## Organism Support

Currently supported organisms for enrichment analysis:

| Organism | KEGG Code | GO Database |
|----------|-----------|-------------|
| Human | hsa | org.Hs.eg.db |
| Mouse | mmu | org.Mm.eg.db |
| Rat | rno | org.Rn.eg.db |

Specify organism when initializing pipeline:

```python
pipeline = DESeq2Pipeline(organism="mouse")
```

## License

MIT
