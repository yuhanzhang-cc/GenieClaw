# Demo data for DESeq2 Agent

This directory contains synthetic demo data for testing the DESeq2 pipeline.

## Files

- `counts.csv`: Synthetic count matrix (100 genes x 6 samples)
- `sample_info.csv`: Sample metadata with condition and batch information

## Usage

```bash
python -m src.main \
    --counts demo/counts.csv \
    --metadata demo/sample_info.csv \
    --condition condition \
    --outdir output/demo_run
```
