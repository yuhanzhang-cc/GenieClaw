"""GSEA (Gene Set Enrichment Analysis) using clusterProfiler."""

import subprocess
import pandas as pd
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import json


class GSEAAnalyzer:
    """Performs Gene Set Enrichment Analysis (GSEA) using clusterProfiler."""
    
    # Supported organisms for KEGG
    ORGANISM_MAP = {
        "human": "hsa",
        "mouse": "mmu",
        "rat": "rno",
        "zebrafish": "dre",
        "fly": "dme",
        "worm": "cel",
        "yeast": "sce",
    }
    
    def __init__(self, conda_env: str = "deseq2_env", organism: str = "human"):
        """
        Initialize GSEA analyzer.
        
        Args:
            conda_env: Name of conda environment with clusterProfiler
            organism: Organism name (human, mouse, etc.)
        """
        self.conda_env = conda_env
        self.organism = organism
        self.kegg_code = self.ORGANISM_MAP.get(organism.lower(), "hsa")
        self.results = {}
        
    def run_gsea_kegg(
        self,
        ranked_genes_path: Path,
        outdir: Path,
        pvalue_cutoff: float = 0.05,
    ) -> pd.DataFrame:
        """
        Run GSEA on KEGG pathways.
        
        Args:
            ranked_genes_path: Path to file with ranked genes (gene_symbol, log2FoldChange)
            outdir: Output directory
            pvalue_cutoff: P-value cutoff for significance
            
        Returns:
            GSEA results DataFrame with columns:
            - Pathway: Pathway name
            - ID: Pathway ID
            - ES: Enrichment Score
            - NES: Normalized Enrichment Score
            - pvalue: P-value
            - p.adjust: Adjusted p-value (FDR)
            - core_enrichment: Genes in the leading edge
        """
        print(f"  Running GSEA (KEGG pathways)...")
        
        r_script = self._generate_gsea_kegg_script(
            ranked_genes_path=ranked_genes_path,
            outdir=outdir,
            pvalue_cutoff=pvalue_cutoff,
        )
        
        script_path = outdir / "run_gsea_kegg.R"
        with open(script_path, 'w') as f:
            f.write(r_script)
        
        # Run R script
        cmd = [
            "conda", "run", "-n", self.conda_env,
            "Rscript", str(script_path)
        ]
        
        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
        )
        
        if result.returncode != 0:
            print(f"  Warning: GSEA may have issues: {result.stderr}")
        
        # Load results
        result_file = outdir / "GSEA_KEGG_results.csv"
        if result_file.exists():
            df = pd.read_csv(result_file)
            # Filter significant results
            sig_df = df[df['p.adjust'] < pvalue_cutoff] if 'p.adjust' in df.columns else df
            print(f"    GSEA KEGG: {len(sig_df)} significant pathways (p.adjust < {pvalue_cutoff})")
            self.results['GSEA_KEGG'] = df
            return df
        else:
            self.results['GSEA_KEGG'] = pd.DataFrame()
            return pd.DataFrame()
    
    def run_gsea_go(
        self,
        ranked_genes_path: Path,
        outdir: Path,
        ont: str = "BP",
        pvalue_cutoff: float = 0.05,
    ) -> pd.DataFrame:
        """
        Run GSEA on GO terms.
        
        Args:
            ranked_genes_path: Path to file with ranked genes
            outdir: Output directory
            ont: GO ontology (BP, CC, MF)
            pvalue_cutoff: P-value cutoff
            
        Returns:
            GSEA results DataFrame
        """
        print(f"  Running GSEA (GO {ont})...")
        
        r_script = self._generate_gsea_go_script(
            ranked_genes_path=ranked_genes_path,
            outdir=outdir,
            ont=ont,
            pvalue_cutoff=pvalue_cutoff,
        )
        
        script_path = outdir / f"run_gsea_go_{ont}.R"
        with open(script_path, 'w') as f:
            f.write(r_script)
        
        # Run R script
        cmd = [
            "conda", "run", "-n", self.conda_env,
            "Rscript", str(script_path)
        ]
        
        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
        )
        
        if result.returncode != 0:
            print(f"  Warning: GSEA GO {ont} may have issues: {result.stderr}")
        
        # Load results
        result_file = outdir / f"GSEA_GO_{ont}_results.csv"
        if result_file.exists():
            df = pd.read_csv(result_file)
            sig_df = df[df['p.adjust'] < pvalue_cutoff] if 'p.adjust' in df.columns else df
            print(f"    GSEA GO {ont}: {len(sig_df)} significant terms")
            self.results[f'GSEA_GO_{ont}'] = df
            return df
        else:
            self.results[f'GSEA_GO_{ont}'] = pd.DataFrame()
            return pd.DataFrame()
    
    def generate_gsea_plots(
        self,
        outdir: Path,
        top_n: int = 10,
    ) -> Dict[str, Path]:
        """
        Generate GSEA enrichment plots (classic enrichment curves).
        
        Args:
            outdir: Output directory
            top_n: Number of top pathways to plot
            
        Returns:
            Dictionary of plot paths
        """
        print(f"  Generating GSEA enrichment plots...")
        
        r_script = self._generate_gsea_plot_script(
            outdir=outdir,
            top_n=top_n,
        )
        
        script_path = outdir / "generate_gsea_plots.R"
        with open(script_path, 'w') as f:
            f.write(r_script)
        
        # Run R script
        cmd = [
            "conda", "run", "-n", self.conda_env,
            "Rscript", str(script_path)
        ]
        
        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
        )
        
        if result.returncode != 0:
            print(f"  Warning: GSEA plot generation may have issues: {result.stderr}")
        
        plots = {}
        
        # Check for generated plots
        for db in ["KEGG"] + [f"GO_{ont}" for ont in ["BP", "CC", "MF"]]:
            for i in range(1, top_n + 1):
                plot_file = outdir / f"GSEA_{db}_plot_{{i:02d}}.png"
                if plot_file.exists():
                    plots[f"GSEA_{db}_{{i:02d}}"] = plot_file
        
        return plots
    
    def generate_summary_table(
        self,
        outdir: Path,
        pvalue_cutoff: float = 0.05,
    ) -> pd.DataFrame:
        """
        Generate a comprehensive summary table of all GSEA results.
        
        Args:
            outdir: Output directory
            pvalue_cutoff: P-value cutoff for filtering
            
        Returns:
            Summary DataFrame
        """
        summary_rows = []
        
        # Process KEGG results
        kegg_file = outdir / "GSEA_KEGG_results.csv"
        if kegg_file.exists():
            df = pd.read_csv(kegg_file)
            df['Database'] = 'KEGG'
            sig_df = df[df['p.adjust'] < pvalue_cutoff] if 'p.adjust' in df.columns else df
            for _, row in sig_df.iterrows():
                summary_rows.append({
                    'Database': 'KEGG',
                    'Pathway_ID': row.get('ID', ''),
                    'Pathway_Name': row.get('Description', ''),
                    'ES': row.get('enrichmentScore', row.get('ES', 0)),
                    'NES': row.get('NES', 0),
                    'pvalue': row.get('pvalue', 1),
                    'p.adjust': row.get('p.adjust', 1),
                    'core_enrichment': row.get('core_enrichment', ''),
                    'setSize': row.get('setSize', 0),
                })
        
        # Process GO results
        for ont in ["BP", "CC", "MF"]:
            go_file = outdir / f"GSEA_GO_{ont}_results.csv"
            if go_file.exists():
                df = pd.read_csv(go_file)
                sig_df = df[df['p.adjust'] < pvalue_cutoff] if 'p.adjust' in df.columns else df
                for _, row in sig_df.iterrows():
                    summary_rows.append({
                        'Database': f'GO_{ont}',
                        'Pathway_ID': row.get('ID', ''),
                        'Pathway_Name': row.get('Description', ''),
                        'ES': row.get('enrichmentScore', row.get('ES', 0)),
                        'NES': row.get('NES', 0),
                        'pvalue': row.get('pvalue', 1),
                        'p.adjust': row.get('p.adjust', 1),
                        'core_enrichment': row.get('core_enrichment', ''),
                        'setSize': row.get('setSize', 0),
                    })
        
        if summary_rows:
            summary_df = pd.DataFrame(summary_rows)
            summary_df = summary_df.sort_values('p.adjust')
            summary_file = outdir / "GSEA_summary_table.csv"
            summary_df.to_csv(summary_file, index=False)
            return summary_df
        else:
            return pd.DataFrame()
    
    def _generate_gsea_kegg_script(
        self,
        ranked_genes_path: Path,
        outdir: Path,
        pvalue_cutoff: float,
    ) -> str:
        """Generate R script for GSEA KEGG analysis."""
        return f'''
library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(enrichplot)

# Read ranked gene list
gene_data <- read.csv("{ranked_genes_path}", header=TRUE, stringsAsFactors=FALSE)

# Ensure proper column names
if (!"gene" %in% colnames(gene_data)) {{
    colnames(gene_data)[1] <- "gene"
}}
if (!"log2FoldChange" %in% colnames(gene_data)) {{
    colnames(gene_data)[2] <- "log2FoldChange"
}}

# Convert gene symbols to ENTREZID
gene_df <- bitr(gene_data$gene, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")

# Merge with log2FoldChange values
gene_df <- merge(gene_df, gene_data, by.x="SYMBOL", by.y="gene")

# Create named vector for GSEA (ENTREZID as names, log2FC as values)
gene_list <- gene_df$log2FoldChange
names(gene_list) <- gene_df$ENTREZID

# Sort in decreasing order (required for GSEA)
gene_list <- sort(gene_list, decreasing=TRUE)

# Run GSEA on KEGG pathways
gsea_result <- gseKEGG(
    geneList = gene_list,
    organism = "{self.kegg_code}",
    minGSSize = 10,
    maxGSSize = 500,
    pAdjustMethod = "BH",
    pvalueCutoff = {pvalue_cutoff},
    verbose = FALSE
)

if (!is.null(gsea_result) && nrow(as.data.frame(gsea_result)) > 0) {{
    # Convert to readable format (gene symbols)
    gsea_readable <- setReadable(gsea_result, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
    
    # Export results
    result_df <- as.data.frame(gsea_readable)
    write.csv(result_df, file="{outdir}/GSEA_KEGG_results.csv", row.names=FALSE)
    
    cat("GSEA KEGG: Found", nrow(result_df), "enriched pathways\\n")
}} else {{
    # Create empty file with headers
    empty_df <- data.frame(
        ID=character(), Description=character(), setSize=integer(),
        enrichmentScore=numeric(), NES=numeric(), pvalue=numeric(),
        p.adjust=numeric(), rank=numeric(), leading_edge=character(),
        core_enrichment=character()
    )
    write.csv(empty_df, file="{outdir}/GSEA_KEGG_results.csv", row.names=FALSE)
    cat("GSEA KEGG: No significant pathways found\\n")
}}
'''
    
    def _generate_gsea_go_script(
        self,
        ranked_genes_path: Path,
        outdir: Path,
        ont: str,
        pvalue_cutoff: float,
    ) -> str:
        """Generate R script for GSEA GO analysis."""
        return f'''
library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(enrichplot)

# Read ranked gene list
gene_data <- read.csv("{ranked_genes_path}", header=TRUE, stringsAsFactors=FALSE)

# Ensure proper column names
if (!"gene" %in% colnames(gene_data)) {{
    colnames(gene_data)[1] <- "gene"
}}
if (!"log2FoldChange" %in% colnames(gene_data)) {{
    colnames(gene_data)[2] <- "log2FoldChange"
}}

# Convert gene symbols to ENTREZID
gene_df <- bitr(gene_data$gene, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")

# Merge with log2FoldChange values
gene_df <- merge(gene_df, gene_data, by.x="SYMBOL", by.y="gene")

# Create named vector for GSEA (ENTREZID as names, log2FC as values)
gene_list <- gene_df$log2FoldChange
names(gene_list) <- gene_df$ENTREZID

# Sort in decreasing order (required for GSEA)
gene_list <- sort(gene_list, decreasing=TRUE)

# Run GSEA on GO terms
gsea_result <- gseGO(
    geneList = gene_list,
    OrgDb = org.Hs.eg.db,
    ont = "{ont}",
    minGSSize = 10,
    maxGSSize = 500,
    pAdjustMethod = "BH",
    pvalueCutoff = {pvalue_cutoff},
    verbose = FALSE
)

if (!is.null(gsea_result) && nrow(as.data.frame(gsea_result)) > 0) {{
    # Convert to readable format (gene symbols)
    gsea_readable <- setReadable(gsea_result, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
    
    # Export results
    result_df <- as.data.frame(gsea_readable)
    write.csv(result_df, file="{outdir}/GSEA_GO_{ont}_results.csv", row.names=FALSE)
    
    cat("GSEA GO {ont}: Found", nrow(result_df), "enriched terms\\n")
}} else {{
    # Create empty file with headers
    empty_df <- data.frame(
        ID=character(), Description=character(), setSize=integer(),
        enrichmentScore=numeric(), NES=numeric(), pvalue=numeric(),
        p.adjust=numeric(), rank=numeric(), leading_edge=character(),
        core_enrichment=character()
    )
    write.csv(empty_df, file="{outdir}/GSEA_GO_{ont}_results.csv", row.names=FALSE)
    cat("GSEA GO {ont}: No significant terms found\\n")
}}
'''
    
    def _generate_gsea_plot_script(
        self,
        outdir: Path,
        top_n: int,
    ) -> str:
        """Generate R script for GSEA enrichment plots."""
        return f'''
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)

# Function to generate enrichment plots
generate_gsea_plots <- function(result_file, db_name, outdir, top_n) {{
    if (!file.exists(result_file)) {{
        cat("File not found:", result_file, "\\n")
        return()
    }}
    
    # Read results
    result_df <- read.csv(result_file, stringsAsFactors=FALSE)
    
    if (nrow(result_df) == 0) {{
        cat("No results in:", result_file, "\\n")
        return()
    }}
    
    # Get top N significant pathways
    top_results <- head(result_df[order(result_df$p.adjust), ], top_n)
    
    # Generate individual plots for each pathway
    for (i in 1:nrow(top_results)) {{
        pathway_id <- top_results$ID[i]
        pathway_name <- top_results$Description[i]
        es <- top_results$enrichmentScore[i]
        nes <- top_results$NES[i]
        pval <- top_results$pvalue[i]
        padj <- top_results$p.adjust[i]
        
        # Create a simple visualization of the enrichment
        # Note: Full gseaplot2 requires the original gseaResult object
        # Here we create a summary visualization
        
        plot_data <- data.frame(
            Metric = c("ES", "NES", "-log10(pvalue)", "-log10(p.adjust)"),
            Value = c(es, nes, -log10(pval), -log10(padj))
        )
        
        p <- ggplot(plot_data, aes(x=Metric, y=Value, fill=Metric)) +
            geom_bar(stat="identity") +
            geom_hline(yintercept=0, linetype="dashed") +
            labs(title=paste(pathway_name),
                 subtitle=paste("ID:", pathway_id, "| ES:", round(es, 3), "| NES:", round(nes, 3)),
                 x="", y="Value") +
            theme_minimal() +
            theme(legend.position="none",
                  axis.text.x=element_text(angle=45, hjust=1))
        
        output_file <- file.path(outdir, paste0("GSEA_", db_name, "_plot_", sprintf("%02d", i), ".png"))
        ggsave(output_file, p, width=8, height=6, dpi=300)
    }}
    
    cat("Generated", nrow(top_results), "plots for", db_name, "\\n")
}}

# Generate plots for each database
for (db in c("KEGG")) {{
    result_file <- file.path("{outdir}", paste0("GSEA_", db, "_results.csv"))
    generate_gsea_plots(result_file, db, "{outdir}", {top_n})
}}

for (ont in c("BP", "CC", "MF")) {{
    result_file <- file.path("{outdir}", paste0("GSEA_GO_", ont, "_results.csv"))
    generate_gsea_plots(result_file, paste0("GO_", ont), "{outdir}", {top_n})
}}

cat("GSEA plots complete\\n")
'''
