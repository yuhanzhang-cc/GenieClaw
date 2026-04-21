#!/usr/bin/env python3
"""Run GO/KEGG enrichment and GSEA analysis on TCGA-LIHC DESeq2 results."""

import pandas as pd
import sys
from pathlib import Path

# Add src to path
sys.path.insert(0, str(Path(__file__).parent / "src"))

from agents.enrichment_analyzer import EnrichmentAnalyzer
from agents.gsea_analyzer import GSEAAnalyzer


def main():
    # Paths
    base_dir = Path(__file__).parent
    deseq2_results_path = base_dir / "output" / "TCGA-LIHC_analysis_v2_fixed" / "deseq2_results.csv"
    output_dir = base_dir / "output" / "go_gsea_analysis"
    output_dir.mkdir(parents=True, exist_ok=True)
    
    print("=" * 60)
    print("TCGA-LIHC Enrichment & GSEA Analysis")
    print("=" * 60)
    
    # Load DESeq2 results
    print(f"\nLoading DESeq2 results from: {deseq2_results_path}")
    results = pd.read_csv(deseq2_results_path)
    print(f"  Loaded {len(results)} genes")
    
    # Extract gene symbols (remove version numbers from ENSG IDs)
    results['gene'] = results['gene_id'].str.split('.').str[0]
    
    # Filter significant DEGs for enrichment analysis
    padj_threshold = 0.05
    lfc_threshold = 1
    
    sig_degs = results[
        (results['padj'] < padj_threshold) &
        (abs(results['log2FoldChange']) > lfc_threshold)
    ].copy()
    
    print(f"\nSignificant DEGs (padj < {padj_threshold}, |log2FC| > {lfc_threshold}): {len(sig_degs)}")
    print(f"  Up-regulated: {len(sig_degs[sig_degs['log2FoldChange'] > 0])}")
    print(f"  Down-regulated: {len(sig_degs[sig_degs['log2FoldChange'] < 0])}")
    
    # Initialize analyzers
    conda_env = "deseq2_env"
    organism = "human"
    
    # ============================================================
    # Step 1: GO/KEGG Enrichment Analysis
    # ============================================================
    print("\n" + "=" * 60)
    print("Step 1: GO/KEGG Enrichment Analysis")
    print("=" * 60)
    
    enrichment_outdir = output_dir / "enrichment"
    enrichment_outdir.mkdir(parents=True, exist_ok=True)
    
    if len(sig_degs) > 0:
        # Export gene list for enrichment
        gene_list_path = enrichment_outdir / "significant_degs.txt"
        
        # Convert ENSG to gene symbols using a mapping file or biomaRt
        # For now, we'll use the ENSG IDs directly
        # In a real scenario, you'd want to map these to gene symbols
        sig_degs['gene'].to_csv(gene_list_path, index=False, header=False)
        print(f"\nExported {len(sig_degs)} significant DEGs to: {gene_list_path}")
        
        # Initialize enrichment analyzer
        enrichment = EnrichmentAnalyzer(conda_env=conda_env, organism=organism)
        
        # Run GO enrichment
        print("\nRunning GO enrichment...")
        go_results = enrichment.run_go_enrichment(
            gene_list_path=gene_list_path,
            outdir=enrichment_outdir,
            pvalue_cutoff=0.05,
            qvalue_cutoff=0.2,
        )
        
        # Run KEGG enrichment
        print("\nRunning KEGG enrichment...")
        kegg_results = enrichment.run_kegg_enrichment(
            gene_list_path=gene_list_path,
            outdir=enrichment_outdir,
            pvalue_cutoff=0.05,
            qvalue_cutoff=0.2,
        )
        
        # Generate plots
        print("\nGenerating enrichment plots...")
        go_plots = enrichment.generate_go_plots(
            outdir=enrichment_outdir,
            top_n=15,
        )
        
        kegg_plots = enrichment.generate_kegg_plots(
            outdir=enrichment_outdir,
            top_n=15,
        )
        
        # Generate KEGG pathway maps
        print("\nGenerating KEGG pathway maps...")
        kegg_maps = enrichment.generate_kegg_pathway_maps(
            gene_list_path=gene_list_path,
            outdir=enrichment_outdir,
            top_n=5,
        )
        
        # Export significant genes
        gene_files = enrichment.export_significant_genes(
            outdir=enrichment_outdir
        )
        
        print(f"\n✓ Enrichment analysis complete!")
        print(f"  Results saved to: {enrichment_outdir}")
    else:
        print("\n⚠ No significant DEGs found for enrichment analysis")
    
    # ============================================================
    # Step 2: GSEA Analysis
    # ============================================================
    print("\n" + "=" * 60)
    print("Step 2: GSEA Analysis")
    print("=" * 60)
    
    gsea_outdir = output_dir / "gsea"
    gsea_outdir.mkdir(parents=True, exist_ok=True)
    
    # Prepare ranked gene list for GSEA (all genes sorted by log2FC)
    print("\nPreparing ranked gene list...")
    ranked_genes = results[['gene', 'log2FoldChange']].copy()
    ranked_genes = ranked_genes.dropna()
    ranked_genes = ranked_genes.sort_values('log2FoldChange', ascending=False)
    
    # Export ranked gene list
    ranked_genes_path = gsea_outdir / "ranked_genes.csv"
    ranked_genes.to_csv(ranked_genes_path, index=False)
    print(f"  Exported {len(ranked_genes)} ranked genes to: {ranked_genes_path}")
    
    # Initialize GSEA analyzer
    gsea = GSEAAnalyzer(conda_env=conda_env, organism=organism)
    
    # Run GSEA on KEGG pathways
    print("\nRunning GSEA (KEGG pathways)...")
    gsea_kegg = gsea.run_gsea_kegg(
        ranked_genes_path=ranked_genes_path,
        outdir=gsea_outdir,
        pvalue_cutoff=0.05,
    )
    
    # Run GSEA on GO terms
    print("\nRunning GSEA (GO terms)...")
    for ont in ["BP", "CC", "MF"]:
        gsea_go = gsea.run_gsea_go(
            ranked_genes_path=ranked_genes_path,
            outdir=gsea_outdir,
            ont=ont,
            pvalue_cutoff=0.05,
        )
    
    # Generate GSEA plots
    print("\nGenerating GSEA plots...")
    gsea_plots = gsea.generate_gsea_plots(
        outdir=gsea_outdir,
        top_n=10,
    )
    
    # Generate summary table
    print("\nGenerating GSEA summary table...")
    gsea_summary = gsea.generate_summary_table(
        outdir=gsea_outdir,
        pvalue_cutoff=0.05,
    )
    
    print(f"\n✓ GSEA analysis complete!")
    print(f"  Results saved to: {gsea_outdir}")
    
    # ============================================================
    # Summary
    # ============================================================
    print("\n" + "=" * 60)
    print("Analysis Complete!")
    print("=" * 60)
    print(f"\nOutput directory: {output_dir}")
    print(f"\nGenerated files:")
    
    # List enrichment files
    if enrichment_outdir.exists():
        print(f"\n  Enrichment Analysis ({enrichment_outdir}):")
        for f in sorted(enrichment_outdir.glob("*.csv")):
            print(f"    - {f.name}")
        for f in sorted(enrichment_outdir.glob("*.png")):
            print(f"    - {f.name}")
        kegg_maps_dir = enrichment_outdir / "kegg_maps"
        if kegg_maps_dir.exists():
            print(f"    - kegg_maps/ ({len(list(kegg_maps_dir.glob('*.png')))} pathway maps)")
    
    # List GSEA files
    if gsea_outdir.exists():
        print(f"\n  GSEA Analysis ({gsea_outdir}):")
        for f in sorted(gsea_outdir.glob("*.csv")):
            print(f"    - {f.name}")
        for f in sorted(gsea_outdir.glob("*.png")):
            print(f"    - {f.name}")
    
    print("=" * 60)


if __name__ == "__main__":
    main()
