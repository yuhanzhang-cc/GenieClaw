"""Modified DESeq2 pipeline for log2-transformed data using Python."""

from pathlib import Path
from typing import Optional, List
import yaml
import pandas as pd
import numpy as np
from scipy import stats

from .models.schema import AnalysisResult, GeneResult, DESeq2Summary, DEGStatus
from .agents.data_loader import DataLoader
from .agents.result_processor import ResultProcessor
from .agents.visualizer import Visualizer
from .agents.llm_interpreter import LLMInterpreter
from .utils.io import save_json, save_text


class DESeq2PipelineLog2Python:
    """
    DESeq2-like analysis pipeline for log2-transformed data using Python.
    
    Uses Welch's t-test with multiple testing correction (Benjamini-Hochberg).
    Suitable for log2 CPM/counts data.
    """
    
    def __init__(
        self,
        config_path: Optional[Path] = None,
    ):
        """
        Initialize pipeline.
        
        Args:
            config_path: Path to YAML configuration
        """
        self.config = self._load_config(config_path)
        
        # Initialize agents
        self.data_loader = DataLoader()
        self.processor = ResultProcessor()
        self.visualizer = Visualizer(conda_env="deseq2_env")
        self.interpreter = LLMInterpreter(mock_mode=self.config.get("llm", {}).get("mock_mode", True))
    
    def _load_config(self, config_path: Optional[Path]) -> dict:
        """Load configuration from YAML."""
        default_config = {
            "filtering": {
                "min_expression": 1,  # Min log2 expression
                "min_samples": 10,
            },
            "analysis": {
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
            "llm": {
                "mock_mode": True,
            },
        }
        
        if config_path and config_path.exists():
            import yaml
            with open(config_path) as f:
                user_config = yaml.safe_load(f)
                if user_config:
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
    ) -> AnalysisResult:
        """
        Run differential expression analysis for log2 data.
        
        Args:
            counts_path: Path to log2 count matrix TSV
            metadata_path: Path to sample metadata TSV
            condition_col: Column name for condition comparison
            outdir: Output directory
            contrast: Contrast conditions [numerator, denominator]. If None, auto-detected.
            
        Returns:
            AnalysisResult object
        """
        print("=" * 60)
        print("DESeq2-like Analysis Pipeline (for log2 data)")
        print("Using Welch's t-test with BH correction")
        print("=" * 60)
        
        # Create output directory
        outdir.mkdir(parents=True, exist_ok=True)
        
        # Step 1: Load and validate data
        print("\n[Step 1/5] Loading and validating data...")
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
            # Filter out 'unknown' if present
            conditions = [c for c in conditions if c != 'unknown']
            if len(conditions) != 2:
                raise ValueError(f"Auto-detection requires exactly 2 conditions, found: {conditions}")
            contrast = conditions
            print(f"  Auto-detected contrast: {contrast[0]} vs {contrast[1]}")
        
        # Step 2: Run differential expression analysis
        print("\n[Step 2/5] Running differential expression analysis...")
        results, summary = self._run_de_analysis(
            counts=counts,
            metadata=metadata,
            condition_col=condition_col,
            contrast=contrast,
            outdir=outdir,
        )
        
        # Step 3: Process results
        print("\n[Step 3/5] Processing results...")
        top_degs = self._get_top_degs(
            results=results,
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
        print("\n[Step 4/5] Generating visualizations...")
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
        
        # Step 5: Generate interpretation
        print("\n[Step 5/5] Generating interpretation...")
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
        result = AnalysisResult(
            condition_col=condition_col,
            contrast=contrast,
            summary=summary,
            all_results=results,
            top_degs=top_degs,
            output_files={
                "results_csv": str(results_csv_path),
                "top_degs_csv": str(top_degs_path),
                "volcano_plot": str(plots["volcano"]),
                "pca_plot": str(plots["pca"]),
                "heatmap": str(plots["heatmap"]),
                "summary": str(summary_path),
                "interpretation": str(interpretation_path),
            },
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
    
    def _run_de_analysis(
        self,
        counts: pd.DataFrame,
        metadata: pd.DataFrame,
        condition_col: str,
        contrast: List[str],
        outdir: Path,
    ) -> tuple:
        """
        Run differential expression analysis using Welch's t-test.
        
        Args:
            counts: Log2 count matrix
            metadata: Sample metadata
            condition_col: Condition column name
            contrast: Contrast conditions
            outdir: Output directory
            
        Returns:
            Tuple of (results list, summary)
        """
        # Filter samples for the two conditions
        mask = metadata[condition_col].isin(contrast)
        metadata_filtered = metadata[mask]
        counts_filtered = counts[metadata_filtered.index]
        
        # Get sample groups
        group1_samples = metadata_filtered[metadata_filtered[condition_col] == contrast[0]].index
        group2_samples = metadata_filtered[metadata_filtered[condition_col] == contrast[1]].index
        
        print(f"  Group 1 ({contrast[0]}): {len(group1_samples)} samples")
        print(f"  Group 2 ({contrast[1]}): {len(group2_samples)} samples")
        
        # Filter lowly expressed genes
        min_exp = self.config["filtering"]["min_expression"]
        min_samples = self.config["filtering"]["min_samples"]
        keep = (counts_filtered > min_exp).sum(axis=1) >= min_samples
        counts_filtered = counts_filtered[keep]
        
        print(f"  Genes after filtering: {len(counts_filtered)}")
        
        # Run t-test for each gene
        results = []
        for gene_id in counts_filtered.index:
            g1_values = counts_filtered.loc[gene_id, group1_samples].values
            g2_values = counts_filtered.loc[gene_id, group2_samples].values
            
            # Welch's t-test
            t_stat, pvalue = stats.ttest_ind(g1_values, g2_values, equal_var=False)
            
            # Calculate log2 fold change (mean difference for log2 data)
            log2fc = np.mean(g1_values) - np.mean(g2_values)
            
            # Calculate base mean (average expression)
            base_mean = np.mean(np.concatenate([g1_values, g2_values]))
            
            # Standard error
            se = np.sqrt(np.var(g1_values, ddof=1)/len(group1_samples) + np.var(g2_values, ddof=1)/len(group2_samples))
            
            results.append({
                'gene_id': gene_id,
                'baseMean': base_mean,
                'log2FoldChange': log2fc,
                'lfcSE': se,
                'stat': t_stat,
                'pvalue': pvalue,
            })
        
        # Convert to DataFrame
        res_df = pd.DataFrame(results)
        
        # Multiple testing correction (Benjamini-Hochberg)
        from statsmodels.stats.multitest import multipletests
        reject, padj, _, _ = multipletests(res_df['pvalue'].fillna(1), method='fdr_bh')
        res_df['padj'] = padj
        
        # Sort by p-value
        res_df = res_df.sort_values('pvalue')
        
        # Save results
        res_df.to_csv(outdir / "deseq2_results.csv", index=False)
        
        # Summary statistics
        padj_threshold = self.config["results"]["padj_threshold"]
        lfc_threshold = self.config["results"]["lfc_threshold"]
        
        sig_genes = res_df[(res_df['padj'] < padj_threshold) & (abs(res_df['log2FoldChange']) > lfc_threshold)]
        up_genes = sig_genes[sig_genes['log2FoldChange'] > 0]
        down_genes = sig_genes[sig_genes['log2FoldChange'] < 0]
        
        summary = DESeq2Summary(
            total_genes=len(counts),
            tested_genes=len(counts_filtered),
            significant_degs=len(sig_genes),
            upregulated=len(up_genes),
            downregulated=len(down_genes),
            padj_threshold=padj_threshold,
            lfc_threshold=lfc_threshold,
        )
        
        # Convert to GeneResult objects
        gene_results = [
            GeneResult(
                gene_id=row['gene_id'],
                base_mean=row['baseMean'],
                log2_fold_change=row['log2FoldChange'],
                lfc_se=row['lfcSE'],
                stat=row['stat'],
                pvalue=row['pvalue'],
                padj=row['padj'],
            )
            for _, row in res_df.iterrows()
        ]
        
        print(f"Analysis complete!")
        print(f"  Total genes: {summary.total_genes}")
        print(f"  Tested genes: {summary.tested_genes}")
        print(f"  Significant DEGs: {summary.significant_degs}")
        print(f"    - Upregulated: {summary.upregulated}")
        print(f"    - Downregulated: {summary.downregulated}")
        
        return gene_results, summary
    
    def _get_top_degs(
        self,
        results: List[GeneResult],
        n: int = 50,
        padj_threshold: float = 0.05,
        lfc_threshold: float = 1,
    ) -> List[GeneResult]:
        """Get top N differentially expressed genes."""
        # Filter significant genes
        sig_results = [
            r for r in results
            if r.padj is not None 
            and r.padj < padj_threshold 
            and abs(r.log2_fold_change) > lfc_threshold
        ]
        
        # Sort by padj
        sig_results.sort(key=lambda x: x.padj if x.padj is not None else 1)
        
        return sig_results[:n]
