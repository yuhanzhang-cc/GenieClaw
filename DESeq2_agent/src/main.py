"""CLI entry point for DESeq2 analysis."""

import argparse
import sys
from pathlib import Path

from src.pipeline import DESeq2Pipeline


def main():
    """Main entry point."""
    parser = argparse.ArgumentParser(
        description="DESeq2 Differential Expression Analysis Agent",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Run with count matrix and metadata
  python -m src.main \\
      --counts data/counts.csv \\
      --metadata data/sample_info.csv \\
      --condition treatment \\
      --outdir results/analysis1

  # Run with custom config
  python -m src.main \\
      --counts data/counts.csv \\
      --metadata data/sample_info.csv \\
      --condition treatment \\
      --outdir results/analysis1 \\
      --config config/custom.yaml

  # Specify contrast explicitly
  python -m src.main \\
      --counts data/counts.csv \\
      --metadata data/sample_info.csv \\
      --condition treatment \\
      --contrast treatment control \\
      --outdir results/analysis1
        """,
    )
    
    parser.add_argument(
        "--counts",
        required=True,
        type=Path,
        help="Path to count matrix CSV (genes as rows, samples as columns)",
    )
    
    parser.add_argument(
        "--metadata",
        required=True,
        type=Path,
        help="Path to sample metadata CSV (samples as rows)",
    )
    
    parser.add_argument(
        "--condition",
        required=True,
        help="Column name in metadata for condition comparison",
    )
    
    parser.add_argument(
        "--contrast",
        nargs=2,
        metavar=("NUMERATOR", "DENOMINATOR"),
        default=None,
        help="Contrast conditions [treatment, control]. Auto-detected if not specified.",
    )
    
    parser.add_argument(
        "--outdir",
        required=True,
        type=Path,
        help="Output directory for results",
    )
    
    parser.add_argument(
        "--config",
        type=Path,
        default=None,
        help="Path to configuration YAML file (optional)",
    )
    
    parser.add_argument(
        "--conda-env",
        default="deseq2_env",
        help="Name of conda environment with DESeq2 (default: deseq2_env)",
    )
    
    args = parser.parse_args()
    
    # Validate inputs
    if not args.counts.exists():
        print(f"Error: Counts file not found: {args.counts}", file=sys.stderr)
        sys.exit(1)
    
    if not args.metadata.exists():
        print(f"Error: Metadata file not found: {args.metadata}", file=sys.stderr)
        sys.exit(1)
    
    # Run pipeline
    pipeline = DESeq2Pipeline(
        config_path=args.config,
        conda_env=args.conda_env,
    )
    
    result = pipeline.run(
        counts_path=args.counts,
        metadata_path=args.metadata,
        condition_col=args.condition,
        outdir=args.outdir,
        contrast=args.contrast,
    )
    
    # Print summary
    print("\n" + "=" * 60)
    print("Summary")
    print("=" * 60)
    print(f"Total genes analyzed: {result.summary.total_genes}")
    print(f"Significant DEGs: {result.summary.significant_degs}")
    print(f"  - Upregulated: {result.summary.upregulated}")
    print(f"  - Downregulated: {result.summary.downregulated}")
    print(f"\nResults saved to: {args.outdir}")
    print("=" * 60)


if __name__ == "__main__":
    main()
