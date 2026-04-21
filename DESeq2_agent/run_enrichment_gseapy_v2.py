#!/usr/bin/env python3
"""Run GO/KEGG enrichment and GSEA analysis on TCGA-LIHC DESeq2 results using gseapy."""

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')  # Use non-interactive backend
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
import gseapy as gp


def plot_enrichment_barplot(df, title, outfile, top_n=15):
    """Create barplot for enrichment results."""
    if len(df) == 0:
        return
    
    df = df.head(top_n).copy()
    df['-log10(Adjusted P-value)'] = -np.log10(df['Adjusted P-value'].astype(float))
    
    fig, ax = plt.subplots(figsize=(10, max(6, len(df) * 0.4)))
    
    colors = plt.cm.RdYlBu_r(np.linspace(0.2, 0.8, len(df)))
    bars = ax.barh(range(len(df)), df['-log10(Adjusted P-value)'], color=colors)
    
    ax.set_yticks(range(len(df)))
    ax.set_yticklabels(df['Term'], fontsize=9)
    ax.set_xlabel('-log10(Adjusted P-value)', fontsize=10)
    ax.set_title(title, fontsize=12, fontweight='bold')
    ax.invert_yaxis()
    
    # Add significance threshold line
    ax.axvline(x=-np.log10(0.05), color='red', linestyle='--', alpha=0.5, label='p=0.05')
    
    plt.tight_layout()
    fig.savefig(outfile, dpi=300, bbox_inches='tight')
    plt.close(fig)


def plot_enrichment_dotplot(df, title, outfile, top_n=15):
    """Create dotplot for enrichment results."""
    if len(df) == 0:
        return
    
    df = df.head(top_n).copy()
    
    # Parse Overlap column (e.g., "15/200")
    def parse_overlap(overlap_str):
        if '/' in str(overlap_str):
            num, denom = overlap_str.split('/')
            return int(num) / int(denom)
        return 0
    
    df['GeneRatio'] = df['Overlap'].apply(parse_overlap)
    df['-log10(Adjusted P-value)'] = -np.log10(df['Adjusted P-value'].astype(float))
    
    fig, ax = plt.subplots(figsize=(10, max(6, len(df) * 0.4)))
    
    scatter = ax.scatter(
        df['GeneRatio'],
        range(len(df)),
        s=df['Genes'].astype(int) * 3,  # Size based on gene count
        c=df['-log10(Adjusted P-value)'],
        cmap='RdYlBu_r',
        alpha=0.7,
        edgecolors='black',
        linewidth=0.5
    )
    
    ax.set_yticks(range(len(df)))
    ax.set_yticklabels(df['Term'], fontsize=9)
    ax.set_xlabel('Gene Ratio', fontsize=10)
    ax.set_title(title, fontsize=12, fontweight='bold')
    ax.invert_yaxis()
    
    cbar = plt.colorbar(scatter, ax=ax)
    cbar.set_label('-log10(Adjusted P-value)', fontsize=9)
    
    plt.tight_layout()
    fig.savefig(outfile, dpi=300, bbox_inches='tight')
    plt.close(fig)


def main():
    # Paths
    base_dir = Path(__file__).parent
    deseq2_results_path = base_dir / "output" / "TCGA-LIHC_analysis_v2_fixed" / "deseq2_results.csv"
    output_dir = base_dir / "output" / "go_gsea_analysis"
    output_dir.mkdir(parents=True, exist_ok=True)
    
    print("=" * 60)
    print("TCGA-LIHC Enrichment & GSEA Analysis (using gseapy)")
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
    
    # ============================================================
    # Step 1: GO/KEGG Enrichment Analysis
    # ============================================================
    print("\n" + "=" * 60)
    print("Step 1: GO/KEGG Enrichment Analysis")
    print("=" * 60)
    
    enrichment_outdir = output_dir / "enrichment"
    enrichment_outdir.mkdir(parents=True, exist_ok=True)
    
    if len(sig_degs) > 0:
        # Get gene list
        gene_list = sig_degs['gene'].tolist()
        print(f"\nUsing {len(gene_list)} significant DEGs for enrichment")
        
        # Gene set libraries to use
        libraries = {
            'GO_BP': 'GO_Biological_Process_2021',
            'GO_CC': 'GO_Cellular_Component_2021',
            'GO_MF': 'GO_Molecular_Function_2021',
            'KEGG': 'KEGG_2021_Human',
        }
        
        # Run enrichment for each library
        for lib_short, lib_name in libraries.items():
            print(f"\n  Running {lib_short} enrichment...", end=" ")
            try:
                enr = gp.enrichr(
                    gene_list=gene_list,
                    gene_sets=lib_name,
                    organism='human',
                    outdir=str(enrichment_outdir / lib_short),
                    cutoff=0.05,
                )
                
                if enr.results is not None and len(enr.results) > 0:
                    # Filter significant results
                    sig_results = enr.results[enr.results['Adjusted P-value'].astype(float) < 0.05]
                    print(f"{len(sig_results)} significant terms")
                    
                    # Save results
                    result_file = enrichment_outdir / f"{lib_short}_enrichment.csv"
                    enr.results.to_csv(result_file, index=False)
                    
                    # Generate barplot
                    if len(enr.results) > 0:
                        plot_enrichment_barplot(
                            enr.results,
                            title=f"{lib_short} Enrichment",
                            outfile=enrichment_outdir / f"{lib_short}_barplot.png",
                            top_n=15
                        )
                        
                        # Generate dotplot
                        plot_enrichment_dotplot(
                            enr.results,
                            title=f"{lib_short} Enrichment (Dotplot)",
                            outfile=enrichment_outdir / f"{lib_short}_dotplot.png",
                            top_n=15
                        )
                else:
                    print("No significant terms")
                    
            except Exception as e:
                print(f"Error: {e}")
        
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
    
    # Create gene ranking series
    gene_ranking = pd.Series(
        ranked_genes['log2FoldChange'].values,
        index=ranked_genes['gene'].values
    )
    
    print(f"  Using {len(gene_ranking)} genes for GSEA (ranked by log2FC)")
    
    # Run GSEA
    libraries = {
        'GSEA_KEGG': 'KEGG_2021_Human',
        'GSEA_GO_BP': 'GO_Biological_Process_2021',
        'GSEA_GO_CC': 'GO_Cellular_Component_2021',
        'GSEA_GO_MF': 'GO_Molecular_Function_2021',
    }
    
    all_gsea_results = []
    
    for lib_short, lib_name in libraries.items():
        print(f"\n  Running {lib_short}...", end=" ")
        try:
            gs = gp.gseaprnk(
                rnk=gene_ranking,
                gene_sets=lib_name,
                outdir=str(gsea_outdir / lib_short),
                permutation_num=100,
                seed=42,
            )
            
            if gs.res2d is not None and len(gs.res2d) > 0:
                # Save results
                result_file = gsea_outdir / f"{lib_short}_results.csv"
                gs.res2d.to_csv(result_file, index=False)
                
                # Filter significant results (FDR < 0.25 is default, use < 0.05 for strict)
                sig_results = gs.res2d[gs.res2d['FDR q-val'] < 0.25]
                print(f"{len(sig_results)} significant (FDR < 0.25)")
                
                # Add to summary
                for _, row in sig_results.iterrows():
                    all_gsea_results.append({
                        'Database': lib_short,
                        'Term': row['Term'],
                        'ES': row['ES'],
                        'NES': row['NES'],
                        'NOM_pval': row['NOM p-val'],
                        'FDR_qval': row['FDR q-val'],
                        'FWER_pval': row['FWER p-val'],
                        'Tag_pct': row['Tag %'],
                        'Gene_pct': row['Gene %'],
                        'Lead_genes': row['Lead_genes'],
                    })
                
                # Generate plots for top significant pathways
                top_sig = sig_results.head(5)
                for idx, row in top_sig.iterrows():
                    term = row['Term']
                    try:
                        gs.plot(terms=[term], show_ranking=True,
                               ofname=str(gsea_outdir / f"{lib_short}_plot_{idx}.png"))
                    except Exception as e:
                        pass  # Skip if plot fails
            else:
                print("No significant results")
                
        except Exception as e:
            print(f"Error: {e}")
    
    # Generate GSEA summary table
    if all_gsea_results:
        print("\n  Generating GSEA summary table...")
        summary_df = pd.DataFrame(all_gsea_results)
        summary_df = summary_df.sort_values('FDR_qval')
        summary_file = gsea_outdir / "GSEA_summary_table.csv"
        summary_df.to_csv(summary_file, index=False)
        print(f"    Saved: {summary_file}")
    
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
