"""GO/KEGG enrichment analysis using clusterProfiler."""

import subprocess
import pandas as pd
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import json


class EnrichmentAnalyzer:
    """Performs GO and KEGG enrichment analysis using clusterProfiler."""
    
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
        Initialize enrichment analyzer.
        
        Args:
            conda_env: Name of conda environment with clusterProfiler
            organism: Organism name (human, mouse, etc.)
        """
        self.conda_env = conda_env
        self.organism = organism
        self.kegg_code = self.ORGANISM_MAP.get(organism.lower(), "hsa")
        self.results = {}
        
    def run_go_enrichment(
        self,
        gene_list_path: Path,
        outdir: Path,
        pvalue_cutoff: float = 0.05,
        qvalue_cutoff: float = 0.2,
    ) -> Dict[str, pd.DataFrame]:
        """
        Run GO enrichment analysis for BP, CC, MF.
        
        Args:
            gene_list_path: Path to file with gene IDs (one per line)
            outdir: Output directory
            pvalue_cutoff: P-value cutoff
            qvalue_cutoff: Q-value cutoff
            
        Returns:
            Dictionary with BP, CC, MF results DataFrames
        """
        print(f"  Running GO enrichment analysis...")
        
        r_script = self._generate_go_script(
            gene_list_path=gene_list_path,
            outdir=outdir,
            pvalue_cutoff=pvalue_cutoff,
            qvalue_cutoff=qvalue_cutoff,
        )
        
        script_path = outdir / "run_go_enrichment.R"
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
            print(f"  Warning: GO enrichment may have issues: {result.stderr}")
        
        # Load results
        go_results = {}
        for ont in ["BP", "CC", "MF"]:
            result_file = outdir / f"GO_{ont}_enrichment.csv"
            if result_file.exists():
                df = pd.read_csv(result_file)
                go_results[ont] = df
                print(f"    GO {ont}: {len(df)} enriched terms")
            else:
                go_results[ont] = pd.DataFrame()
                
        self.results['GO'] = go_results
        return go_results
    
    def run_kegg_enrichment(
        self,
        gene_list_path: Path,
        outdir: Path,
        pvalue_cutoff: float = 0.05,
        qvalue_cutoff: float = 0.2,
    ) -> pd.DataFrame:
        """
        Run KEGG pathway enrichment analysis.
        
        Args:
            gene_list_path: Path to file with gene IDs (one per line)
            outdir: Output directory
            pvalue_cutoff: P-value cutoff
            qvalue_cutoff: Q-value cutoff
            
        Returns:
            KEGG enrichment results DataFrame
        """
        print(f"  Running KEGG enrichment analysis...")
        
        r_script = self._generate_kegg_script(
            gene_list_path=gene_list_path,
            outdir=outdir,
            pvalue_cutoff=pvalue_cutoff,
            qvalue_cutoff=qvalue_cutoff,
        )
        
        script_path = outdir / "run_kegg_enrichment.R"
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
            print(f"  Warning: KEGG enrichment may have issues: {result.stderr}")
        
        # Load results
        result_file = outdir / "KEGG_enrichment.csv"
        if result_file.exists():
            df = pd.read_csv(result_file)
            print(f"    KEGG: {len(df)} enriched pathways")
            self.results['KEGG'] = df
            return df
        else:
            self.results['KEGG'] = pd.DataFrame()
            return pd.DataFrame()
    
    def generate_go_plots(
        self,
        outdir: Path,
        top_n: int = 15,
    ) -> Dict[str, Path]:
        """
        Generate GO enrichment plots (barplot and dotplot).
        
        Args:
            outdir: Output directory
            top_n: Number of top terms to plot
            
        Returns:
            Dictionary of plot paths
        """
        print(f"  Generating GO enrichment plots...")
        
        r_script = self._generate_go_plot_script(
            outdir=outdir,
            top_n=top_n,
        )
        
        script_path = outdir / "generate_go_plots.R"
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
            print(f"  Warning: GO plot generation may have issues: {result.stderr}")
        
        plots = {}
        for ont in ["BP", "CC", "MF"]:
            barplot = outdir / f"GO_{ont}_barplot.png"
            dotplot = outdir / f"GO_{ont}_dotplot.png"
            if barplot.exists():
                plots[f"GO_{ont}_barplot"] = barplot
            if dotplot.exists():
                plots[f"GO_{ont}_dotplot"] = dotplot
                
        return plots
    
    def generate_kegg_plots(
        self,
        outdir: Path,
        top_n: int = 15,
    ) -> Dict[str, Path]:
        """
        Generate KEGG enrichment plots.
        
        Args:
            outdir: Output directory
            top_n: Number of top pathways to plot
            
        Returns:
            Dictionary of plot paths
        """
        print(f"  Generating KEGG enrichment plots...")
        
        r_script = self._generate_kegg_plot_script(
            outdir=outdir,
            top_n=top_n,
        )
        
        script_path = outdir / "generate_kegg_plots.R"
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
            print(f"  Warning: KEGG plot generation may have issues: {result.stderr}")
        
        plots = {}
        barplot = outdir / "KEGG_barplot.png"
        dotplot = outdir / "KEGG_dotplot.png"
        if barplot.exists():
            plots["KEGG_barplot"] = barplot
        if dotplot.exists():
            plots["KEGG_dotplot"] = dotplot
                
        return plots
    
    def generate_kegg_pathway_maps(
        self,
        gene_list_path: Path,
        outdir: Path,
        top_n: int = 5,
    ) -> List[Path]:
        """
        Generate KEGG pathway maps with gene highlighting.
        
        Args:
            gene_list_path: Path to file with gene IDs
            outdir: Output directory
            top_n: Number of top pathways to map
            
        Returns:
            List of pathway map file paths
        """
        print(f"  Generating KEGG pathway maps (top {top_n})...")
        
        r_script = self._generate_kegg_map_script(
            gene_list_path=gene_list_path,
            outdir=outdir,
            top_n=top_n,
        )
        
        script_path = outdir / "generate_kegg_maps.R"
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
            print(f"  Warning: KEGG map generation may have issues: {result.stderr}")
        
        # Find generated pathway maps
        maps = []
        maps_dir = outdir / "kegg_maps"
        if maps_dir.exists():
            for png_file in sorted(maps_dir.glob("*.png")):
                maps.append(png_file)
                
        return maps
    
    def export_significant_genes(
        self,
        outdir: Path,
    ) -> Dict[str, Path]:
        """
        Export significant genes for each enriched term.
        
        Args:
            outdir: Output directory
            
        Returns:
            Dictionary of gene list file paths
        """
        gene_files = {}
        
        # Export GO genes
        for ont in ["BP", "CC", "MF"]:
            result_file = outdir / f"GO_{ont}_enrichment.csv"
            if result_file.exists():
                df = pd.read_csv(result_file)
                if 'geneID' in df.columns:
                    genes_file = outdir / f"GO_{ont}_significant_genes.txt"
                    with open(genes_file, 'w') as f:
                        for _, row in df.iterrows():
                            f.write(f"{row['ID']}\t{row['Description']}\t{row['geneID']}\n")
                    gene_files[f"GO_{ont}"] = genes_file
        
        # Export KEGG genes
        kegg_file = outdir / "KEGG_enrichment.csv"
        if kegg_file.exists():
            df = pd.read_csv(kegg_file)
            if 'geneID' in df.columns:
                genes_file = outdir / "KEGG_significant_genes.txt"
                with open(genes_file, 'w') as f:
                    for _, row in df.iterrows():
                        f.write(f"{row['ID']}\t{row['Description']}\t{row['geneID']}\n")
                gene_files["KEGG"] = genes_file
        
        return gene_files
    
    def _generate_go_script(
        self,
        gene_list_path: Path,
        outdir: Path,
        pvalue_cutoff: float,
        qvalue_cutoff: float,
    ) -> str:
        """Generate R script for GO enrichment."""
        outdir_str = str(outdir)
        gene_list_str = str(gene_list_path)
        return f'''
library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)

# Read gene list
genes <- read.table("{gene_list_str}", header=FALSE, stringsAsFactors=FALSE)[[1]]

# Convert gene symbols to ENTREZID
gene_df <- bitr(genes, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")
gene_entrez <- gene_df$ENTREZID

# Run GO enrichment for each ontology
for (ont in c("BP", "CC", "MF")) {{
    ego <- enrichGO(
        gene = gene_entrez,
        OrgDb = org.Hs.eg.db,
        ont = ont,
        pAdjustMethod = "BH",
        pvalueCutoff = {pvalue_cutoff},
        qvalueCutoff = {qvalue_cutoff},
        readable = TRUE
    )
    
    output_file <- file.path("{outdir_str}", paste0("GO_", ont, "_enrichment.csv"))
    
    if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {{
        write.csv(as.data.frame(ego), file=output_file, row.names=FALSE)
    }} else {{
        # Create empty file with headers
        empty_df <- data.frame(
            ID=character(), Description=character(), GeneRatio=character(),
            BgRatio=character(), pvalue=numeric(), p.adjust=numeric(),
            qvalue=numeric(), geneID=character(), Count=integer()
        )
        write.csv(empty_df, file=output_file, row.names=FALSE)
    }}
}}

cat("GO enrichment complete\\n")
'''
    
    def _generate_kegg_script(
        self,
        gene_list_path: Path,
        outdir: Path,
        pvalue_cutoff: float,
        qvalue_cutoff: float,
    ) -> str:
        """Generate R script for KEGG enrichment."""
        return f'''
library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)

# Read gene list
genes <- read.table("{gene_list_path}", header=FALSE, stringsAsFactors=FALSE)[[1]]

# Convert gene symbols to ENTREZID
gene_df <- bitr(genes, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")
gene_entrez <- gene_df$ENTREZID

# Run KEGG enrichment
kk <- enrichKEGG(
    gene = gene_entrez,
    organism = "{self.kegg_code}",
    pAdjustMethod = "BH",
    pvalueCutoff = {pvalue_cutoff},
    qvalueCutoff = {qvalue_cutoff}
)

if (!is.null(kk) && nrow(as.data.frame(kk)) > 0) {{
    # Convert to gene symbols
    kk_readable <- setReadable(kk, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
    write.csv(as.data.frame(kk_readable), 
              file="{outdir}/KEGG_enrichment.csv", 
              row.names=FALSE)
}} else {{
    # Create empty file with headers
    empty_df <- data.frame(
        ID=character(), Description=character(), GeneRatio=character(),
        BgRatio=character(), pvalue=numeric(), p.adjust=numeric(),
        qvalue=numeric(), geneID=character(), Count=integer()
    )
    write.csv(empty_df, file="{outdir}/KEGG_enrichment.csv", row.names=FALSE)
}}

cat("KEGG enrichment complete\\n")
'''
    
    def _generate_go_plot_script(
        self,
        outdir: Path,
        top_n: int,
    ) -> str:
        """Generate R script for GO plots."""
        return f'''
library(clusterProfiler)
library(ggplot2)
library(enrichplot)

# Generate plots for each ontology
for (ont in c("BP", "CC", "MF")) {{
    result_file <- "{outdir}/GO_{ont}_enrichment.csv"
    
    if (file.exists(result_file)) {{
        ego_df <- read.csv(result_file, stringsAsFactors=FALSE)
        
        if (nrow(ego_df) > 0) {{
            # Create barplot
            p <- ggplot(ego_df[1:min(nrow(ego_df), {top_n}),], 
                       aes(x=reorder(Description, -pvalue), y=Count, fill=pvalue)) +
                geom_bar(stat="identity") +
                coord_flip() +
                scale_fill_gradient(low="red", high="blue") +
                labs(x="", y="Gene Count", title=paste("GO", ont, "Enrichment")) +
                theme_minimal() +
                theme(axis.text.y=element_text(size=8))
            
            ggsave("{outdir}/GO_{ont}_barplot.png", p, width=10, height=8, dpi=300)
            
            # Create dotplot
            p2 <- ggplot(ego_df[1:min(nrow(ego_df), {top_n}),], 
                        aes(x=GeneRatio, y=reorder(Description, -pvalue), size=Count, color=pvalue)) +
                geom_point() +
                scale_color_gradient(low="red", high="blue") +
                labs(x="Gene Ratio", y="", size="Count", color="P-value",
                     title=paste("GO", ont, "Enrichment")) +
                theme_minimal()
            
            ggsave("{outdir}/GO_{ont}_dotplot.png", p2, width=10, height=8, dpi=300)
        }}
    }}
}}

cat("GO plots complete\\n")
'''
    
    def _generate_kegg_plot_script(
        self,
        outdir: Path,
        top_n: int,
    ) -> str:
        """Generate R script for KEGG plots."""
        return f'''
library(ggplot2)

result_file <- "{outdir}/KEGG_enrichment.csv"

if (file.exists(result_file)) {{
    kk_df <- read.csv(result_file, stringsAsFactors=FALSE)
    
    if (nrow(kk_df) > 0) {{
        # Create barplot
        p <- ggplot(kk_df[1:min(nrow(kk_df), {top_n}),], 
                   aes(x=reorder(Description, -pvalue), y=Count, fill=pvalue)) +
            geom_bar(stat="identity") +
            coord_flip() +
            scale_fill_gradient(low="red", high="blue") +
            labs(x="", y="Gene Count", title="KEGG Pathway Enrichment") +
            theme_minimal() +
            theme(axis.text.y=element_text(size=8))
        
        ggsave("{outdir}/KEGG_barplot.png", p, width=10, height=8, dpi=300)
        
        # Create dotplot
        p2 <- ggplot(kk_df[1:min(nrow(kk_df), {top_n}),], 
                    aes(x=GeneRatio, y=reorder(Description, -pvalue), size=Count, color=pvalue)) +
            geom_point() +
            scale_color_gradient(low="red", high="blue") +
            labs(x="Gene Ratio", y="", size="Count", color="P-value",
                 title="KEGG Pathway Enrichment") +
            theme_minimal()
        
        ggsave("{outdir}/KEGG_dotplot.png", p2, width=10, height=8, dpi=300)
    }}
}}

cat("KEGG plots complete\\n")
'''
    
    def _generate_kegg_map_script(
        self,
        gene_list_path: Path,
        outdir: Path,
        top_n: int,
    ) -> str:
        """Generate R script for KEGG pathway maps."""
        maps_dir = outdir / "kegg_maps"
        return f'''
library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(pathview)

# Create output directory
maps_dir <- "{maps_dir}"
dir.create(maps_dir, showWarnings=FALSE, recursive=TRUE)

# Read gene list
genes <- read.table("{gene_list_path}", header=FALSE, stringsAsFactors=FALSE)[[1]]

# Convert gene symbols to ENTREZID
gene_df <- bitr(genes, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")
gene_entrez <- gene_df$ENTREZID

# Create gene vector for pathview (all genes = 1)
gene_data <- rep(1, length(gene_entrez))
names(gene_data) <- gene_entrez

# Read KEGG enrichment results
result_file <- "{outdir}/KEGG_enrichment.csv"

if (file.exists(result_file)) {{
    kk_df <- read.csv(result_file, stringsAsFactors=FALSE)
    
    if (nrow(kk_df) > 0) {{
        # Get top N pathways
        top_pathways <- head(kk_df$ID, {top_n})
        
        for (pathway_id in top_pathways) {{
            tryCatch({{
                # Generate pathway map
                pathview(gene.data=gene_data, 
                        pathway.id=pathway_id, 
                        species="{self.kegg_code}",
                        limit=list(gene=c(0,1)),
                        kegg.native=TRUE,
                        same.layer=FALSE,
                        out.suffix="highlighted")
                
                # Move generated files to maps directory
                png_file <- paste0(pathway_id, ".highlighted.png")
                if (file.exists(png_file)) {{
                    file.rename(png_file, file.path(maps_dir, basename(png_file)))
                }}
                
                # Clean up other generated files
                xml_file <- paste0(pathway_id, ".xml")
                if (file.exists(xml_file)) file.remove(xml_file)
                
            }}, error=function(e) {{
                cat("Error generating map for", pathway_id, ":", conditionMessage(e), "\\n")
            }})
        }}
    }}
}}

cat("KEGG pathway maps complete\\n")
'''
