# CRISPR Off-Target Risk Assessment Agent

A modular, extensible bioinformatics system for biologically informed CRISPR off-target risk assessment. Supports three scoring methods (CFD, MIT, SITE-seq) with a pluggable scanner → annotator → scorer pipeline.

## Purpose

Given an sgRNA sequence and a reference genome, this system:
1. Scans the genome for candidate off-target sites (Cas-OFFinder)
2. Annotates each site with genomic context (exon/intron/promoter/intergenic)
3. Scores each site using CFD (Doench 2016), MIT (Hsu 2013), or SITE-seq methods
4. Generates an interpretable Markdown report with RNA stability analysis

## Key Design Principles

- **Deterministic scoring**: All risk calculations are transparent Python — no LLM scoring
- **Three scoring methods**: CFD (product model), MIT (additive model), SITE-seq (chromatin-aware)
- **LLM for interpretation only**: Language models generate summaries, never scores
- **Modular architecture**: Scanner → Annotator → Scorer via Protocol interfaces
- **CLI-first**: Designed for pipeline integration
- **Offline-capable**: No runtime internet access (after genome download)

## Architecture — Two Pipelines

### New: `Orchestrator` (recommended)
```
┌──────────┐     ┌───────────┐     ┌──────────┐
│ Scanner  │ ──→ │ Annotator │ ──→ │  Scorer  │ ──→ scored CSV + summary JSON
│(Cas-OFF) │     │ (optional)│     │(CFD/MIT) │
└──────────┘     └───────────┘     └──────────┘
```
Uses `src/orchestrator.py` + Protocol interfaces in `src/interfaces/`. Each module can be independently replaced.

### Legacy: `Pipeline` (backward-compatible)
```
annotator → biological_risk_scorer → llm_interpreter → report
```
Uses `src/pipeline.py`. Still functional for quick annotation+risk runs. Prefer Orchestrator for new work.

## Project Structure

```
crispr_offtarget_agent/
├── README.md
├── requirements.txt
├── .gitignore
├── .env.example
├── config/default.yaml           # Scoring weights
├── data/
│   ├── raw/                      # Input BED, annotations
│   ├── processed/
│   └── genomes/                  # hg38.fa (run scripts/download_hg38.sh)
├── demo/                         # Synthetic demo data
├── scripts/
│   └── download_hg38.sh          # Download reference genome
├── src/
│   ├── main.py                   # CLI entry (legacy pipeline)
│   ├── pipeline.py               # Legacy pipeline
│   ├── orchestrator.py           # NEW: Scanner→Annotator→Scorer
│   ├── report_generator.py       # NEW: Markdown report (5 sections)
│   ├── rna_analyzer.py           # NEW: RNA secondary structure / G4
│   ├── interfaces/               # NEW: Protocol definitions
│   │   ├── scanner.py            #   ScannerProtocol
│   │   ├── scorer.py             #   ScorerProtocol
│   │   └── annotator.py          #   AnnotatorProtocol
│   ├── scanner/                  # NEW: Genome scanners
│   │   └── cas_offinder_scanner.py  # Cas-OFFinder wrapper
│   ├── scoring/
│   │   ├── cfd_scorer.py         # CFD (Doench 2016)
│   │   ├── mit_scorer.py         # NEW: MIT/Hsu-Zhang (2013)
│   │   └── site_seq_scorer.py    # NEW: SITE-seq chromatin-aware
│   ├── agents/
│   │   ├── genomic_context_annotator.py
│   │   ├── biological_risk_scorer.py
│   │   └── llm_interpreter.py
│   ├── models/schema.py
│   ├── utils/                    # I/O, bedtools, genome utilities
│   └── db/                       # Gene sets, pathway lookup
└── tests/
    ├── test_scoring.py
    └── test_pipeline.py
```

## Quick Start

### 1. Install dependencies

```bash
pip install -r requirements.txt

# System dependencies (for scanning):
# conda install -c bioconda cas-offinder bedtools samtools
# R + CRISPRseek: conda install -c bioconda r-crisprseek  (optional, for benchmark)
```

### 2. Download reference genome

```bash
bash scripts/download_hg38.sh
# Downloads hg38.fa (~3 GB) to data/genomes/
```

### 3. Run with demo data (legacy pipeline)

```bash
python -m src.main \
    --sgRNA GAGTCCGAGCAGAAGAAGA \
    --offtargets demo/offtargets.bed \
    --annotation demo/genes.gtf \
    --outdir results/demo_run
```

### 4. Run with Orchestrator (new pipeline)

```python
from src.scanner.cas_offinder_scanner import CasOffinderScanner
from src.scoring.cfd_scorer import CFDScorer
from src.orchestrator import OffTargetPipeline

scanner = CasOffinderScanner()
scanner.set_genome("data/genomes")

scorer = CFDScorer()

pipeline = OffTargetPipeline(scanner=scanner, scorer=scorer)
result = pipeline.run(sgRNA="GGGTGGGGGGAGTTTGCTCC")

print(f"Found {result['n_sites_raw']} sites, scored {result['n_sites_scored']}")
print(f"Results: {result['scored_csv']}")
```

## Scoring Methods

| Method | Algorithm | Reference | Best For |
|--------|-----------|-----------|----------|
| **CFD** | Product of position×mismatch weights | Doench et al. 2016 | High specificity, GUIDE-seq prediction |
| **MIT** | Sum of position-weighted penalties | Hsu et al. 2013 | High sensitivity, initial screening |
| **SITE-seq** | CFD × chromatin accessibility | Cameron et al. 2017 | Biochemical assay filtering |

### Usage

```python
# CFD
from src.scoring.cfd_scorer import CFDScorer
cfd = CFDScorer()
score = cfd.calculate_cfd_score_simple(guide_seq, off_target_seq)

# MIT (Hsu-Zhang)
from src.scoring.mit_scorer import MITScorer
mit = MITScorer()
score = mit.calculate_mit_score(guide_seq, off_target_seq)

# SITE-seq (chromatin-aware)
from src.scoring.site_seq_scorer import SITESeqScorer
siteseq = SITESeqScorer()
results = siteseq.score_sites(sites, guide_sequence)
```

### Method Comparison

From our benchmark (VEGFA_site1, 172 chr6 sites):
- MIT—CFD Spearman ρ = **-0.776** (methods rank sites very differently!)
- MIT—MITScorer ρ = **+0.924** (high agreement)
- Top-20 overlap between all three: only **1 site**
- GUIDE-seq validation: CFD ρ = **0.992** (near-perfect cellular cleavage prediction)

## RNA Stability Analysis

```python
from src.rna_analyzer import RNAStabilityAnalyzer
rna = RNAStabilityAnalyzer()
result = rna.analyze("GGGTGGGGGGAGTTTGCTCC")
# result['risk_level']  → "low"/"medium"/"high"
# result['risk_flags']  → ["High GC content...", "G4 detected..."]
# result['mfe']         → minimum free energy
```

## Report Generation

```python
from src.report_generator import ReportGenerator
rg = ReportGenerator(output_dir="output/final_report")
report_md = rg.generate_report(sgRNA, scoring_df, annotation_df, rna_result)
# → 5-section Markdown with tables, risk flags, gene impact analysis
```

## Configuration

Edit `config/default.yaml` to customize scoring weights, region priorities, etc.

## Extending

Add new scanners or scorers by implementing the Protocol interfaces:

```python
from src.interfaces.scorer import ScorerProtocol

class MyScorer:
    def score(self, bed_path: str) -> "pd.DataFrame":
        ...
    def get_name(self) -> str:
        return "MyScorer"
```

## Testing

```bash
python -m pytest tests/ -v
```

## References

1. **CFD:** Doench, J.G. et al. Optimized sgRNA design… *Nature Biotechnology* 34, 184–191 (2016).
2. **MIT:** Hsu, P.D. et al. DNA targeting specificity of RNA-guided Cas9 nucleases. *Nature Biotechnology* 31, 827–832 (2013).
3. **SITE-seq:** Cameron, P. et al. Mapping the genomic landscape of CRISPR-Cas9 cleavage. *Nature Methods* 14, 600–606 (2017).
4. **GUIDE-seq:** Tsai, S.Q. et al. GUIDE-seq enables genome-wide profiling… *Nature Biotechnology* 33, 187–197 (2015).
5. **CIRCLE-seq:** Tsai, S.Q. et al. CIRCLE-seq: a highly sensitive in vitro screen… *Nature Methods* 14, 607–614 (2017).

## License

MIT
