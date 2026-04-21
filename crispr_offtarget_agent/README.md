# CRISPR Off-Target Risk Assessment Agent

A minimal but extensible bioinformatics system for biologically informed CRISPR off-target risk assessment.

## Purpose

Given an sgRNA sequence and candidate off-target genomic coordinates, this system:
1. Annotates each off-target site with genomic context (exon/intron/promoter/intergenic)
2. Computes a transparent, biologically informed risk score
3. Generates an interpretable natural-language report

## Key Design Principles

- **Deterministic scoring**: All numerical risk calculations are performed by transparent Python code, not by LLM
- **CFD-based scoring**: Implements position-specific mismatch weights from Doench et al. 2016
- **LLM for interpretation only**: The language model generates human-readable summaries, never scores
- **Modular architecture**: Clear separation between annotation, scoring, and interpretation
- **CLI-first**: Designed for command-line usage and pipeline integration
- **Offline-capable**: No runtime internet access required

## Project Structure

```
crispr_offtarget_agent/
├── README.md                    # This file
├── requirements.txt             # Python dependencies
├── .env.example                 # Example environment variables
├── config/
│   └── default.yaml            # Scoring weights and parameters
├── data/
│   ├── raw/                    # Input data (off-target BED, annotations)
│   └── processed/              # Intermediate outputs
├── demo/                       # Synthetic demo data
├── src/
│   ├── main.py                 # CLI entry point
│   ├── pipeline.py             # Pipeline orchestration
│   ├── models/
│   │   └── schema.py          # Data models
│   ├── agents/
│   │   ├── genomic_context_annotator.py   # Agent 1: BED annotation
│   │   ├── biological_risk_scorer.py      # Agent 2: Risk scoring (CFD-based)
│   │   └── llm_interpreter.py             # Agent 3: Report generation
│   ├── scoring/
│   │   └── cfd_scorer.py      # CFD score calculator (Doench et al. 2016)
│   ├── utils/
│   │   ├── io.py              # File I/O utilities
│   │   ├── bedtools.py        # Bedtools wrapper
│   │   ├── genome.py          # Genome utilities
│   │   ├── scoring.py         # Scoring utilities
│   │   └── logging_utils.py   # Logging setup
│   └── db/
│       ├── gene_sets.py       # Gene importance database
│       └── pathway_lookup.py  # Pathway importance database
└── tests/
    ├── test_scoring.py        # Risk score tests
    └── test_pipeline.py       # End-to-end tests
```

## Dependencies

### System Requirements
- Python 3.10+
- bedtools (must be installed and in PATH)

### Python Packages
```bash
pip install -r requirements.txt
```

### Installing bedtools

**Ubuntu/Debian:**
```bash
sudo apt-get install bedtools
```

**macOS:**
```bash
brew install bedtools
```

**Conda:**
```bash
conda install -c bioconda bedtools
```

## Quick Start

### Run with Demo Data

```bash
python -m src.main \
    --sgRNA GAGTCCGAGCAGAAGAAGA \
    --offtargets demo/offtargets.bed \
    --annotation demo/genes.gtf \
    --outdir results/demo_run
```

### Outputs

The pipeline produces:
- `annotated_sites.csv` - Genomic context annotations
- `scored_sites.csv` - Risk scores with component breakdown
- `summary.txt` - Human-readable summary
- `report.json` - Structured report for downstream tools

## Scoring Methods

### CFD Scoring (Default, Recommended)

The default scoring method uses **CFD (Cutting Frequency Determination)** scores based on Doench et al. 2016:

```
Risk Score = w_cfd × (1 - CFD_score) + w_region × region_score + 
             w_gene × gene_importance + w_pathway × pathway_importance
```

**CFD Score Formula:**
```
CFD = product over all mismatches of (1 - position_weight × mismatch_type_weight)
```

- **Position weights**: Seed region (positions 10-20) weighted higher than PAM-distal region
- **Mismatch type weights**: Transitions (A↔G, C↔T) penalized less than transversions
- **Range**: 0.0 (no activity) to 1.0 (perfect match)

**Reference:** Doench, J.G. et al. (2016). Optimized sgRNA design to maximize activity and minimize off-target effects of CRISPR-Cas9. *Nature Biotechnology* 34, 184-191.

### Heuristic Scoring (Legacy)

Original simple scoring based on mismatch count:
```
Risk Score = w_region × region_score + w_gene × gene_importance + 
             w_pathway × pathway_importance + w_mismatch × (1 - mismatch_count/6)
```

### Usage

```python
from src.agents.biological_risk_scorer import BiologicalRiskScorer

# CFD mode (recommended)
scorer = BiologicalRiskScorer(scoring_mode="cfd")

# Heuristic mode
scorer = BiologicalRiskScorer(scoring_mode="heuristic")
```

## Configuration

Edit `config/default.yaml` to customize:
- Scoring weights (cfd, region, gene importance, pathway importance)
- Region priority multipliers
- LLM prompt templates

## Placeholders for Future Expansion

The codebase includes intentional extension points:

1. **External API Adapters**: `llm_interpreter.py` supports mock and real LLM clients
2. **Database Connectors**: `db/gene_sets.py` and `db/pathway_lookup.py` use local dictionaries but can be extended to query external databases (Ensembl, KEGG, etc.)
3. **Scoring Algorithms**: `biological_risk_scorer.py` is designed to support alternative scoring methods

## Testing

```bash
# Run all tests
python -m pytest tests/

# Run specific test
python -m pytest tests/test_scoring.py -v
```

## References

1. **CFD Score:** Doench, J.G., Fusi, N., Sullender, M. et al. Optimized sgRNA design to maximize activity and minimize off-target effects of CRISPR-Cas9. *Nature Biotechnology* 34, 184–191 (2016). https://doi.org/10.1038/nbt.3437

2. **MIT Score:** Hsu, P.D., Scott, D.A., Weinstein, J.A. et al. DNA targeting specificity of RNA-guided Cas9 nucleases. *Nature Biotechnology* 31, 827–832 (2013). https://doi.org/10.1038/nbt.2647

3. **GUIDE-seq:** Tsai, S.Q. et al. GUIDE-seq enables genome-wide profiling of off-target cleavage by CRISPR-Cas nucleases. *Nature Biotechnology* 33, 187–197 (2015).

## License

MIT
