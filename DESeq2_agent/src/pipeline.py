"""Pipeline orchestration for DESeq2 analysis."""

from pathlib import Path
from typing import Optional, List
import yaml

from .models.schema import AnalysisResult, GeneResult, DESeq2Summary
from .agents.data_loader import DataLoader
from .agents.deseq2_analyzer import DESeq2Analyzer
from .agents.result_processor import ResultProcessor
from .agents.visualizer import Visualizer
from .agents.llm_interpreter import LLMInterpreter
from .agents.enrichment_analyzer import EnrichmentAnalyzer
from .agents.gsea_analyzer import GSEAAnalyzer
from .utils.io import save_json, save_text


class DESeq2Pipeline:
    """Orchestrates the complete DESeq2 analysis workflow."""
    
    def __init__(
        self,
        config_path: Optional[Path] = None,
        conda_env: str = "deseq2_env",
        organism: str = "human",
    ):
        """
        Initialize pipeline.
        
        Args:
            config_path: Path to YAML configuration
            conda_env: Name of conda environment with DESeq2
            organism: Organism name for enrichment analysis (human, mouse, etc.)
        """
        self.config = self._load_config(config_path)
        self.conda_env = conda_env
        self.organism = organism
        
        # Initialize agents
        self.data_loader = DataLoader()
        self.analyzer = DESeq2Analyzer(conda_env=conda_env)
        self.processor = ResultProcessor()
        self.visualizer = Visualizer(conda_env=conda_env)
        self.interpreter = LLMInterpreter(mock_mode=self.config.get("llm", {}).get("mock_mode", True))
        self.enrichment_analyzer = EnrichmentAnalyzer(conda_env=conda_env, organism=organism)
        self.gsea_analyzer = GSEAAnalyzer(conda_env=conda_env, organism=organism)
    
    def _load_config(self, config_path: Optional[Path]) -> dict:
        """Load configuration from YAML."""
        default_config = {
            "filtering": {
                "min_count": 10,
                "min_samples": 3,
            },
            "deseq2": {
                "alpha": 0.05,
                "lfc_threshold": 0,
            },
            "results": {
                "padj_threshold": 0.05,
                "lfc_threshold": 1,
                "top_n": 50,
            },
            "visualization": {
                "volcano": {
                    "fc_cutoff": 1,
                    "pval_cutoff": 0.05,
                },
                "pca": {
                    "ntop": 500,
                },
                "heatmap": {
                    "ntop": 50,
                },
            },
            "enrichment": {
                "enabled": True,
                "pvalue_cutoff": 0.05,
                "qvalue_cutoff": 0.2,
                "top_n": 15,
                "kegg_maps_n": 5,
            },
            "gsea": {
                "enabled": True,
                "pvalue_cutoff": 0.05,
                "top_n": 10,
            },
            "llm": {
                "mock_mode": True,
            },
        }
        
        if config_path and config_path.exists():
            with open(config_path) as f:
                user_config = yaml.safe_load(f)
                if user_config:
                    # Deep merge
                    for key, value in user_config.items():
                        if isinstance(value, dict) and key in default_config:
                            default_config[key].update(value)
                        else:
                            default_config[key] = value
        
        return default_config
    
    def run(
        self,
        counts_path: Path,
        metadata_path: Path,
        condition_col: str,
        outdir: Path,
        contrast: Optional[List[str]] = None,
        run_enrichment: bool = True,
        run_gsea: bool = True,
    ) -> AnalysisResult:
        """
        Run complete DESeq2 analysis pipeline.
        
        Args:
            counts_path: Path to count matrix CSV
            metadata_path: Path to sample metadata CSV
            condition_col: Column name for condition comparison
            outdir: Output directory
            contrast: Contrast conditions [numerator, denominator]. If None, auto-detected.
            run_enrichment: Whether to run GO/KEGG enrichment analysis
            run_gsea: Whether to run GSEA analysis
            
        Returns:
            AnalysisResult object
        """
        print("=" * 60)
        print("DESeq2 Analysis Pipeline")
        print("=" * 60)
        
        # Create output directory
        outdir.mkdir(parents=True, exist_ok=True)
        
        # Step 1: Load and validate data
        print("\n[Step 1/7] Loading and validating data...")
        counts, metadata = self.data_loader.load(
            counts_path=counts_path,
            metadata_path=metadata_path,
            condition_col=condition_col,
        )
        data_summary = self.data_loader.get_summary()
        print(f"  Loaded {data_summary['n_genes']} genes, {data_summary['n_samples']} samples")
        
        # Auto-detect contrast if not provided
        if contrast is None:
            conditions = metadata[condition_col].unique().tolist()
            if len(conditions) != 2:
                raise ValueError(f"Auto-detection requires exactly 2 conditions, found: {conditions}")
            contrast = conditions
            print(f"  Auto-detected contrast: {contrast[0]} vs {contrast[1]}")
        
        # Step 2: Run DESeq2 analysis
        print("\n[Step 2/7] Running DESeq2 analysis...")
        results, summary = self.analyzer.analyze(
            counts_path=counts_path,
            metadata_path=metadata_path,
            condition_col=condition_col,
            outdir=outdir,
            alpha=self.config["deseq2"]["alpha"],
            lfc_threshold=self.config["deseq2"]["lfc_threshold"],
            min_count=self.config["filtering"]["min_count"],
            min_samples=self.config["filtering"]["min_samples"],
        )
        
        # Step 3: Process results
        print("\n[Step 3/7] Processing results...")
        top_degs = self.analyzer.get_top_degs(
            n=self.config["results"]["top_n"],
            padj_threshold=self.config["results"]["padj_threshold"],
            lfc_threshold=self.config["results"]["lfc_threshold"],
        )
        
        # Export top DEGs table
        top_degs_path = outdir / "top50_degs.csv"
        self.processor.export_top_degs_table(
            results=results,
            output_path=top_degs_path,
            n=self.config["results"]["top_n"],
        )
        
        # Step 4: Generate visualizations
        print("\n[Step 4/7] Generating visualizations...")
        results_csv_path = outdir / "deseq2_results.csv"
        plots = self.visualizer.generate_all_plots(
            counts_path=counts_path,
            metadata_path=metadata_path,
            results_path=results_csv_path,
            condition_col=condition_col,
            outdir=outdir,
            fc_cutoff=self.config["visualization"]["volcano"]["fc_cutoff"],
            pval_cutoff=self.config["visualization"]["volcano"]["pval_cutoff"],
            ntop_pca=self.config["visualization"]["pca"]["ntop"],
            ntop_heatmap=self.config["visualization"]["heatmap"]["ntop"],
        )
        
        # Prepare gene lists for enrichment and GSEA
        enrichment_results = {}
        gsea_results = {}
        
        # Step 5: GO/KEGG Enrichment Analysis
        if run_enrichment and self.config["enrichment"]["enabled"]:
            print("\n[Step 5/7] Running GO/KEGG enrichment analysis...")
            enrichment_outdir = outdir / "enrichment"
            enrichment_outdir.mkdir(parents=True, exist_ok=True)
            
            # Get significant DEGs for enrichment
            sig_degs = results[
                (results['padj'] < self.config["results"]["padj_threshold"]) &
                (abs(results['log2FoldChange']) > self.config["results"]["lfc_threshold"])
            ]
            
            if len(sig_degs) > 0:
                # Export gene list for enrichment
                gene_list_path = enrichment_outdir / "significant_degs.txt"
                sig_degs['gene'].to_csv(gene_list_path, index=False, header=False)
                print(f"  Using {len(sig_degs)} significant DEGs for enrichment")
                
                # Run GO enrichment
                go_results = self.enrichment_analyzer.run_go_enrichment(
                    gene_list_path=gene_list_path,
                    outdir=enrichment_outdir,
                    pvalue_cutoff=self.config["enrichment"]["pvalue_cutoff"],
                    qvalue_cutoff=self.config["enrichment"]["qvalue_cutoff"],
                )
                enrichment_results['GO'] = go_results
                
                # Run KEGG enrichment
                kegg_results = self.enrichment_analyzer.run_kegg_enrichment(
                    gene_list_path=gene_list_path,
                    outdir=enrichment_outdir,
                    pvalue_cutoff=self.config["enrichment"]["pvalue_cutoff"],
                    qvalue_cutoff=self.config["enrichment"]["qvalue_cutoff"],
                )
                enrichment_results['KEGG'] = kegg_results
                
                # Generate GO plots
                go_plots = self.enrichment_analyzer.generate_go_plots(
                    outdir=enrichment_outdir,
                    top_n=self.config["enrichment"]["top_n"],
                )
                
                # Generate KEGG plots
                kegg_plots = self.enrichment_analyzer.generate_kegg_plots(
                    outdir=enrichment_outdir,
                    top_n=self.config["enrichment"]["top_n"],
                )
                
                # Generate KEGG pathway maps
                kegg_maps = self.enrichment_analyzer.generate_kegg_pathway_maps(
                    gene_list_path=gene_list_path,
                    outdir=enrichment_outdir,
                    top_n=self.config["enrichment"]["kegg_maps_n"],
                )
                
                # Export significant genes
                gene_files = self.enrichment_analyzer.export_significant_genes(
                    outdir=enrichment_outdir
                )
                
                enrichment_results['plots'] = {**go_plots, **kegg_plots}
                enrichment_results['kegg_maps'] = kegg_maps
                enrichment_results['gene_files'] = gene_files
                
                print(f"  Enrichment analysis complete. Results in: {enrichment_outdir}")
            else:
                print(f"  Warning: No significant DEGs found for enrichment analysis")
        else:
            print("\n[Step 5/7] Skipping enrichment analysis (disabled)")
        
        # Step 6: GSEA Analysis
        if run_gsea and self.config["gsea"]["enabled"]:
            print("\n[Step 6/7] Running GSEA analysis...")
            gsea_outdir = outdir / "gsea"
            gsea_outdir.mkdir(parents=True, exist_ok=True)
            
            # Prepare ranked gene list for GSEA (all genes sorted by log2FC)
            ranked_genes = results[['gene', 'log2FoldChange']].copy()
            ranked_genes = ranked_genes.dropna()
            ranked_genes = ranked_genes.sort_values('log2FoldChange', ascending=False)
            
            if len(ranked_genes) > 0:
                # Export ranked gene list
                ranked_genes_path = gsea_outdir / "ranked_genes.csv"
                ranked_genes.to_csv(ranked_genes_path, index=False)
                print(f"  Using {len(ranked_genes)} genes for GSEA (ranked by log2FC)")
                
                # Run GSEA on KEGG pathways
                gsea_kegg = self.gsea_analyzer.run_gsea_kegg(
                    ranked_genes_path=ranked_genes_path,
                    outdir=gsea_outdir,
                    pvalue_cutoff=self.config["gsea"]["pvalue_cutoff"],
                )
                gsea_results['KEGG'] = gsea_kegg
                
                # Run GSEA on GO terms
                for ont in ["BP", "CC", "MF"]:
                    gsea_go = self.gsea_analyzer.run_gsea_go(
                        ranked_genes_path=ranked_genes_path,
                        outdir=gsea_outdir,
                        ont=ont,
                        pvalue_cutoff=self.config["gsea"]["pvalue_cutoff"],
                    )
                    gsea_results[f'GO_{ont}'] = gsea_go
                
                # Generate GSEA plots
                gsea_plots = self.gsea_analyzer.generate_gsea_plots(
                    outdir=gsea_outdir,
                    top_n=self.config["gsea"]["top_n"],
                )
                gsea_results['plots'] = gsea_plots
                
                # Generate summary table
                gsea_summary = self.gsea_analyzer.generate_summary_table(
                    outdir=gsea_outdir,
                    pvalue_cutoff=self.config["gsea"]["pvalue_cutoff"],
                )
                gsea_results['summary'] = gsea_summary
                
                print(f"  GSEA analysis complete. Results in: {gsea_outdir}")
            else:
                print(f"  Warning: No genes available for GSEA")
        else:
            print("\n[Step 6/7] Skipping GSEA analysis (disabled)")
        
        # Step 7: Generate interpretation
        print("\n[Step 7/7] Generating interpretation...")
        interpretation = self.interpreter.interpret(
            summary=summary,
            top_degs=top_degs,
            condition_col=condition_col,
            contrast=contrast,
        )
        
        summary_text = self.interpreter.generate_summary_text(summary, contrast)
        
        # Save reports
        interpretation_path = outdir / "interpretation.txt"
        save_text(interpretation, interpretation_path)
        
        summary_path = outdir / "summary.txt"
        save_text(summary_text, summary_path)
        
        # Build result object
        output_files = {
            "results_csv": str(results_csv_path),
            "top_degs_csv": str(top_degs_path),
            "volcano_plot": str(plots["volcano"]),
            "pca_plot": str(plots["pca"]),
            "heatmap": str(plots["heatmap"]),
            "summary": str(summary_path),
            "interpretation": str(interpretation_path),
        }
        
        # Add enrichment output files if available
        if enrichment_results:
            enrichment_outdir = outdir / "enrichment"
            for ont in ["BP", "CC", "MF"]:
                go_file = enrichment_outdir / f"GO_{ont}_enrichment.csv"
                if go_file.exists():
                    output_files[f"GO_{ont}_enrichment"] = str(go_file)
            kegg_file = enrichment_outdir / "KEGG_enrichment.csv"
            if kegg_file.exists():
                output_files["KEGG_enrichment"] = str(kegg_file)
            if 'plots' in enrichment_results:
                for name, path in enrichment_results['plots'].items():
                    output_files[name] = str(path)
            if 'kegg_maps' in enrichment_results:
                for i, path in enumerate(enrichment_results['kegg_maps']):
                    output_files[f"KEGG_map_{i+1}"] = str(path)
        
        # Add GSEA output files if available
        if gsea_results:
            gsea_outdir = outdir / "gsea"
            gsea_summary_file = gsea_outdir / "GSEA_summary_table.csv"
            if gsea_summary_file.exists():
                output_files["GSEA_summary"] = str(gsea_summary_file)
            for db in ["KEGG"] + [f"GO_{ont}" for ont in ["BP", "CC", "MF"]]:
                gsea_file = gsea_outdir / f"GSEA_{db}_results.csv"
                if gsea_file.exists():
                    output_files[f"GSEA_{db}"] = str(gsea_file)
            if 'plots' in gsea_results:
                for name, path in gsea_results['plots'].items():
                    output_files[name] = str(path)
        
        result = AnalysisResult(
            condition_col=condition_col,
            contrast=contrast,
            summary=summary,
            all_results=results,
            top_degs=top_degs,
            output_files=output_files,
            interpretation=interpretation,
        )
        
        # Save JSON report
        report_path = outdir / "report.json"
        save_json(result.to_dict(), report_path)
        
        print("\n" + "=" * 60)
        print("Analysis Complete!")
        print("=" * 60)
        print(f"Output directory: {outdir}")
        print(f"\nGenerated files:")
        for name, path in result.output_files.items():
            print(f"  - {name}: {path}")
        print("=" * 60)
        
        return result
