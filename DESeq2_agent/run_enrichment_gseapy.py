#!/usr/bin/env python3
"""Run GO/KEGG enrichment and GSEA analysis on TCGA-LIHC DESeq2 results using gseapy."""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
import gseapy as gp
from gseapy.plot import barplot, dotplot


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
        
        # Run GO enrichment
        print("\nRunning GO enrichment...")
        for ont in ['BP', 'CC', 'MF']:
            print(f"  {ont}...", end=" ")
            try:
                enr = gp.enrichr(
                    gene_list=gene_list,
                    gene_sets=f'GO_{ont}_2021',
                    organism='human',
                    outdir=str(enrichment_outdir / f"GO_{ont}"),
                    cutoff=0.05,
                )
                
                if enr.results is not None and len(enr.results) > 0:
                    # Save results
                    result_file = enrichment_outdir / f"GO_{ont}_enrichment.csv"
                    enr.results.to_csv(result_file, index=False)
                    print(f"{len(enr.results)} terms")
                    
                    # Generate barplot
                    if len(enr.results) > 0:
                        fig = barplot(enr.results, title=f"GO {ont} Enrichment", cutoff=0.05, top_term=15)
                        fig.savefig(enrichment_outdir / f"GO_{ont}_barplot.png", dpi=300, bbox_inches='tight')
                        plt.close()
                        
                        # Generate dotplot
                        fig, ax = plt.subplots(figsize=(10, 8))
                        top_results = enr.results.head(15)
                        sns.scatterplot(
                            data=top_results,
                            x='Odds Ratio',
                            y='Term',
                            size='Overlap',
                            hue='Adjusted P-value',
                            palette='viridis_r',
                            ax=ax
                        )
                        ax.set_title(f"GO {ont} Enrichment (Dotplot)")
                        plt.tight_layout()
                        fig.savefig(enrichment_outdir / f"GO_{ont}_dotplot.png", dpi=300, bbox_inches='tight')
                        plt.close()
                else:
                    print("No significant terms")
                    
            except Exception as e:
                print(f"Error: {e}")
        
        # Run KEGG enrichment
        print("\nRunning KEGG enrichment...", end=" ")
        try:
            enr_kegg = gp.enrichr(
                gene_list=gene_list,
                gene_sets='KEGG_2021_Human',
                organism='human',
                outdir=str(enrichment_outdir / "KEGG"),
                cutoff=0.05,
            )
            
            if enr_kegg.results is not None and len(enr_kegg.results) > 0:
                # Save results
                result_file = enrichment_outdir / "KEGG_enrichment.csv"
                enr_kegg.results.to_csv(result_file, index=False)
                print(f"{len(enr_kegg.results)} pathways")
                
                # Generate barplot
                fig = barplot(enr_kegg.results, title="KEGG Pathway Enrichment", cutoff=0.05, top_term=15)
                fig.savefig(enrichment_outdir / "KEGG_barplot.png", dpi=300, bbox_inches='tight')
                plt.close()
                
                # Generate dotplot
                fig, ax = plt.subplots(figsize=(10, 8))
                top_results = enr_kegg.results.head(15)
                sns.scatterplot(
                    data=top_results,
                    x='Odds Ratio',
                    y='Term',
                    size='Overlap',
                    hue='Adjusted P-value',
                    palette='viridis_r',
                    ax=ax
                )
                ax.set_title("KEGG Pathway Enrichment (Dotplot)")
                plt.tight_layout()
                fig.savefig(enrichment_outdir / "KEGG_dotplot.png", dpi=300, bbox_inches='tight')
                plt.close()
            else:
                print("No significant pathways")
                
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
    
    # Run GSEA on KEGG pathways
    print("\nRunning GSEA (KEGG pathways)...")
    try:
        gs_kegg = gp.gseaprnk(
            rnk=gene_ranking,
            gene_sets='KEGG_2021_Human',
            outdir=str(gsea_outdir / "KEGG"),
            permutation_num=100,
            seed=42,
        )
        
        if gs_kegg.res2d is not None and len(gs_kegg.res2d) > 0:
            # Save results
            result_file = gsea_outdir / "GSEA_KEGG_results.csv"
            gs_kegg.res2d.to_csv(result_file, index=False)
            print(f"  {len(gs_kegg.res2d)} significant pathways (FDR < 0.25)")
            
            # Generate enrichment plots for top pathways
            significant = gs_kegg.res2d[gs_kegg.res2d['FDR q-val'] < 0.05]
            if len(significant) > 0:
                print(f"  {len(significant)} pathways with FDR < 0.05")
                for i, (idx, row) in enumerate(significant.head(10).iterrows()):
                    term = row['Term']
                    gs_kegg.plot(terms=[term], show_ranking=True, 
                                ofname=str(gsea_outdir / f"GSEA_KEGG_plot_{i+1:02d}.png"))
        else:
            print("  No significant pathways found")
            
    except Exception as e:
        print(f"  Error: {e}")
    
    # Run GSEA on GO terms
    print("\nRunning GSEA (GO terms)...")
    for ont in ['BP', 'CC', 'MF']:
        print(f"  {ont}...", end=" ")
        try:
            gs_go = gp.gseaprnk(
                rnk=gene_ranking,
                gene_sets=f'GO_{ont}_2021',
                outdir=str(gsea_outdir / f"GO_{ont}"),
                permutation_num=100,
                seed=42,
            )
            
            if gs_go.res2d is not None and len(gs_go.res2d) > 0:
                # Save results
                result_file = gsea_outdir / f"GSEA_GO_{ont}_results.csv"
                gs_go.res2d.to_csv(result_file, index=False)
                
                significant = gs_go.res2d[gs_go.res2d['FDR q-val'] < 0.05]
                print(f"{len(significant)} significant (FDR < 0.05)")
                
                # Generate plots for top terms
                if len(significant) > 0:
                    for i, (idx, row) in enumerate(significant.head(5).iterrows()):
                        term = row['Term']
                        gs_go.plot(terms=[term], show_ranking=True,
                                  ofname=str(gsea_outdir / f"GSEA_GO_{ont}_plot_{i+1:02d}.png"))
            else:
                print("No significant terms")
                
        except Exception as e:
            print(f"Error: {e}")
    
    # Generate GSEA summary table
    print("\nGenerating GSEA summary table...")
    summary_rows = []
    
    for db in ['KEGG'] + [f'GO_{ont}' for ont in ['BP', 'CC', 'MF']]:
        result_file = gsea_outdir / f"GSEA_{db}_results.csv"
        if result_file.exists():
            df = pd.read_csv(result_file)
            if len(df) > 0:
                sig_df = df[df['FDR q-val'] < 0.05] if 'FDR q-val' in df.columns else df
                for _, row in sig_df.iterrows():
                    summary_rows.append({
                        'Database': db,
                        'Term': row.get('Term', ''),
                        'ES': row.get('ES', 0),
                        'NES': row.get('NES', 0),
                        'NOM p-val': row.get('NOM p-val', 1),
                        'FDR q-val': row.get('FDR q-val', 1),
                        'FWER p-val': row.get('FWER p-val', 1),
                        'Tag %': row.get('Tag %', ''),
                        'Gene %': row.get('Gene %', ''),
                        'Lead_genes': row.get('Lead_genes', ''),
                    })
    
    if summary_rows:
        summary_df = pd.DataFrame(summary_rows)
        summary_df = summary_df.sort_values('FDR q-val')
        summary_file = gsea_outdir / "GSEA_summary_table.csv"
        summary_df.to_csv(summary_file, index=False)
        print(f"  Summary saved: {summary_file}")
    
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
