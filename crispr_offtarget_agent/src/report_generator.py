"""
CRISPR Off-Target Report Generator

Generates deterministic, structured Markdown reports from pipeline results.
No LLM API dependency — all content is algorithmically generated.

Report Structure:
  1. sgRNA Basic Information
  2. RNA Structure Stability (from RNA analyzer)
  3. Off-Target Risk Overview
  4. Gene Functional Impact
  5. Conclusions & Recommendations
"""

from typing import List, Dict, Optional, Any
from datetime import datetime
import statistics


class ReportGenerator:
    """
    Deterministic Markdown report generator for CRISPR off-target analysis.
    
    Generates a 5-section report:
      1. sgRNA Basic Information
      2. RNA Structure Stability
      3. Off-Target Risk Overview
      4. Gene Functional Impact
      5. Conclusions & Recommendations
    """
    
    def __init__(
        self,
        include_rna_analysis: bool = True,
        top_n_hits: int = 10,
    ):
        """
        Initialize report generator.
        
        Args:
            include_rna_analysis: Include RNA stability section if data available.
            top_n_hits: Number of top hits to display in tables.
        """
        self.include_rna_analysis = include_rna_analysis
        self.top_n_hits = top_n_hits
    
    def generate_report(
        self,
        sgRNA: str,
        scoring_df: Optional[List[Dict[str, Any]]] = None,
        annotation_df: Optional[List] = None,
        rna_result: Optional[Dict[str, Any]] = None,
        pipeline_summary: Optional[Dict[str, Any]] = None,
    ) -> str:
        """
        Generate complete Markdown report.
        
        Args:
            sgRNA: Guide RNA spacer sequence (20 nt).
            scoring_df: List of scored site dicts.
            annotation_df: List of annotated site objects.
            rna_result: RNAStructureResult dict from RNAStabilityAnalyzer.
            pipeline_summary: Summary dict from pipeline run.
            
        Returns:
            Complete Markdown report as string.
        """
        sections = []
        
        # Header
        sections.append(self._make_header(sgRNA))
        
        # Section 1: sgRNA Basic Information
        sections.append(self._section1_basic_info(sgRNA, pipeline_summary))
        
        # Section 2: RNA Structure Stability
        if self.include_rna_analysis and rna_result:
            sections.append(self._section2_rna_stability(sgRNA, rna_result))
        
        # Section 3: Off-Target Risk Overview
        sections.append(self._section3_risk_overview(sgRNA, scoring_df, pipeline_summary))
        
        # Section 4: Gene Functional Impact
        sections.append(self._section4_gene_impact(scoring_df, annotation_df))
        
        # Section 5: Conclusions
        sections.append(self._section5_conclusions(sgRNA, scoring_df, pipeline_summary, rna_result))
        
        # Footer
        sections.append(self._make_footer())
        
        return "\n\n".join(sections)
    
    # ──────────────────────────────────────────────────────────────
    # Section 1: sgRNA Basic Information
    # ──────────────────────────────────────────────────────────────
    
    def _section1_basic_info(
        self,
        sgRNA: str,
        summary: Optional[Dict[str, Any]] = None,
    ) -> str:
        """Generate sgRNA basic information section."""
        gc_content = self._gc_content(sgRNA)
        base_counts = self._base_counts(sgRNA)
        
        lines = [
            "## 1. sgRNA Basic Information",
            "",
            "| Property | Value |",
            "|----------|-------|",
            f"| **sgRNA Sequence (5\'→3\')** | `{sgRNA}` |",
            f"| **Length** | {len(sgRNA)} nt |",
            f"| **PAM** | NGG (SpCas9) |",
            f"| **GC Content** | {gc_content:.1f}% |",
            f"| **A Count** | {base_counts['A']} |",
            f"| **C Count** | {base_counts['C']} |",
            f"| **G Count** | {base_counts['G']} |",
            f"| **T Count** | {base_counts['T']} |",
        ]
        
        if summary:
            lines.extend([
                "",
                "### Scan Summary",
                "",
                "| Metric | Value |",
                "|--------|-------|",
                f"| **Total Off-Target Sites** | {summary.get('total_sites', 'N/A')} |",
                f"| **High Risk Sites** | {summary.get('high_risk', 'N/A')} |",
                f"| **Medium Risk Sites** | {summary.get('medium_risk', 'N/A')} |",
                f"| **Low Risk Sites** | {summary.get('low_risk', 'N/A')} |",
                f"| **Maximum Score** | {summary.get('max_score', 'N/A')} |",
            ])
        
        # Base composition bar chart (ASCII art)
        lines.extend([
            "",
            "### Base Composition",
            "",
            "```",
            self._base_composition_bar(base_counts),
            "```",
        ])
        
        return "\n".join(lines)
    
    # ──────────────────────────────────────────────────────────────
    # Section 2: RNA Structure Stability
    # ──────────────────────────────────────────────────────────────
    
    def _section2_rna_stability(
        self,
        sgRNA: str,
        rna_result,
    ) -> str:
        """Generate RNA structure stability section."""
        # Handle both dict and dataclass (RNAStructureResult)
        if hasattr(rna_result, 'get'):
            mfe = rna_result.get("mfe", 0.0)
            gc = rna_result.get("gc_content", 0.5)
            structure = rna_result.get("structure", "")
            risk_level = rna_result.get("risk_level", "unknown")
            risk_flags = rna_result.get("risk_flags", [])
            recommendations = rna_result.get("recommendations", [])
        else:
            mfe = getattr(rna_result, 'mfe', 0.0)
            gc = getattr(rna_result, 'gc_content', 0.5)
            structure = getattr(rna_result, 'structure', '')
            risk_level = getattr(rna_result, 'risk_level', 'unknown')
            risk_flags = getattr(rna_result, 'risk_flags', [])
            recommendations = getattr(rna_result, 'recommendations', [])
        
        risk_emoji = {"low": "🟢", "medium": "🟡", "high": "🔴"}.get(risk_level, "⚪")
        
        lines = [
            "## 2. RNA Structure Stability",
            "",
            "| Property | Value |",
            "|----------|-------|",
            f"| **Minimum Free Energy (MFE)** | {mfe:.2f} kcal/mol |",
            f"| **GC Content** | {gc*100:.1f}% |",
            f"| **Predicted Structure** | `{structure}` |",
            f"| **Stability Risk Level** | {risk_emoji} **{risk_level.upper()}** |",
        ]
        
        if risk_flags:
            lines.append("")
            lines.append("### Risk Flags")
            for flag in risk_flags:
                lines.append(f"- ⚠ {flag}")
        
        if recommendations:
            lines.append("")
            lines.append("### Recommendations")
            for rec in recommendations:
                lines.append(f"- {rec}")
        
        return "\n".join(lines)
    
    # ──────────────────────────────────────────────────────────────
    # Section 3: Off-Target Risk Overview
    # ──────────────────────────────────────────────────────────────
    
    def _section3_risk_overview(
        self,
        sgRNA: str,
        scoring_df: Optional[List[Dict[str, Any]]],
        summary: Optional[Dict[str, Any]] = None,
    ) -> str:
        """Generate off-target risk overview section."""
        lines = [
            "## 3. Off-Target Risk Overview",
        ]
        
        if not scoring_df:
            lines.extend([
                "",
                "*No off-target sites were identified.*",
                "",
                "This sgRNA appears highly specific with no predicted off-target",
                "sites at the default mismatch threshold."
            ])
            return "\n".join(lines)
        
        # Risk distribution
        lines.extend(self._risk_distribution(scoring_df, summary))
        
        # Top hits table
        lines.extend(["", "### Top Off-Target Sites", ""])
        lines.extend(self._top_hits_table(scoring_df))
        
        return "\n".join(lines)
    
    def _risk_distribution(
        self,
        scoring_df: List[Dict[str, Any]],
        summary: Optional[Dict[str, Any]] = None,
    ) -> List[str]:
        """Generate risk distribution section."""
        lines = [
            "",
            "### Risk Distribution",
            "",
            "| Risk Level | Count | Percentage |",
            "|------------|-------|------------|",
        ]
        
        total = len(scoring_df) if scoring_df else 0
        
        if summary:
            high = summary.get("high_risk", 0)
            med = summary.get("medium_risk", 0)
            low = summary.get("low_risk", 0)
        else:
            high = sum(1 for s in scoring_df if s.get("risk") == "HIGH")
            med = sum(1 for s in scoring_df if s.get("risk") == "MEDIUM")
            low = sum(1 for s in scoring_df if s.get("risk") == "LOW")
        
        for level, count in [("🔴 HIGH", high), ("🟡 MEDIUM", med), ("🟢 LOW", low)]:
            pct = (count / total * 100) if total > 0 else 0
            lines.append(f"| {level} | {count} | {pct:.1f}% |")
        
        lines.append(f"| **Total** | **{total}** | **100.0%** |")
        
        # Score statistics
        if scoring_df:
            scores = [s["score"] for s in scoring_df]
            lines.extend([
                "",
                "### Score Statistics",
                "",
                "| Statistic | Value |",
                "|-----------|-------|",
                f"| **Mean** | {statistics.mean(scores):.6f} |",
                f"| **Median** | {statistics.median(scores):.6f} |",
                f"| **Std Dev** | {statistics.stdev(scores):.6f}" if len(scores) > 1 else f"| **Std Dev** | 0.000000 |",
                f"| **Max** | {max(scores):.6f} |",
                f"| **Min** | {min(scores):.6f} |",
            ])
        
        return lines
    
    def _top_hits_table(
        self,
        scoring_df: List[Dict[str, Any]],
    ) -> List[str]:
        """Generate top-N hits Markdown table."""
        lines = [
            "| # | Chromosome | Position | Mismatches | Score | Risk | Region | Gene |",
            "|---|------------|----------|------------|-------|------|--------|------|",
        ]
        
        for i, hit in enumerate(scoring_df[:self.top_n_hits], 1):
            chrom = hit.get("chrom", "?")
            pos = hit.get("start", "?")
            mm = hit.get("mismatch_count", "?")
            score = hit.get("score", 0)
            risk = hit.get("risk", "LOW")
            region = hit.get("region_type", "?")
            gene = hit.get("gene_name", "-") or "-"
            
            risk_icon = {"HIGH": "🔴", "MEDIUM": "🟡", "LOW": "🟢"}.get(risk, "")
            
            lines.append(
                f"| {i} | {chrom} | {pos} | {mm} | {score:.4f} | {risk_icon} {risk} | {region} | {gene} |"
            )
        
        return lines
    
    # ──────────────────────────────────────────────────────────────
    # Section 4: Gene Functional Impact
    # ──────────────────────────────────────────────────────────────
    
    def _section4_gene_impact(
        self,
        scoring_df: Optional[List[Dict[str, Any]]],
        annotation_df: Optional[List] = None,
    ) -> str:
        """Generate gene functional impact section."""
        lines = [
            "## 4. Gene Functional Impact",
        ]
        
        if not scoring_df:
            lines.extend([
                "",
                "*No off-target sites to analyze for gene impact.*"
            ])
            return "\n".join(lines)
        
        # Collect unique gene hits
        gene_hits: Dict[str, List[Dict]] = {}
        for site in scoring_df:
            gene = site.get("gene_name")
            if gene:
                if gene not in gene_hits:
                    gene_hits[gene] = []
                gene_hits[gene].append(site)
        
        if not gene_hits:
            lines.extend([
                "",
                "*No gene annotations available for off-target sites.*",
                "",
                "All identified off-target sites fall in intergenic regions",
                "without known gene associations."
            ])
            return "\n".join(lines)
        
        # Gene impact summary
        lines.extend([
            "",
            "### Gene Impact Summary",
            "",
            "| Gene | Sites | Max Score | Region Types |",
            "|------|-------|-----------|-------------|",
        ])
        
        # Sort by max score descending
        sorted_genes = sorted(
            gene_hits.items(),
            key=lambda x: max(s.get("score", 0) for s in x[1]),
            reverse=True,
        )
        
        for gene, hits in sorted_genes[:20]:
            n_sites = len(hits)
            max_score = max(h.get("score", 0) for h in hits)
            regions = set(h.get("region_type", "?") for h in hits)
            
            lines.append(
                f"| {gene} | {n_sites} | {max_score:.4f} | {', '.join(sorted(regions))} |"
            )
        
        # Tumor suppressor / essential gene warnings
        tsg_hits = self._check_tumor_suppressors(gene_hits)
        essential_hits = self._check_essential_genes(gene_hits)
        
        if tsg_hits or essential_hits:
            lines.append("")
            lines.append("### ⚠ Critical Gene Warnings")
            lines.append("")
        
        if tsg_hits:
            lines.append("**Tumor Suppressor Gene Hits:**")
            lines.append("")
            for gene, hits in tsg_hits.items():
                max_s = max(h.get("score", 0) for h in hits)
                lines.append(
                    f"- 🔴 **{gene}** — {len(hits)} off-target site(s), "
                    f"max score: {max_s:.4f}. "
                    f"Disruption of tumor suppressors may increase cancer risk."
                )
            lines.append("")
        
        if essential_hits:
            lines.append("**Essential Gene Hits:**")
            lines.append("")
            for gene, hits in essential_hits.items():
                max_s = max(h.get("score", 0) for h in hits)
                lines.append(
                    f"- 🟡 **{gene}** — {len(hits)} off-target site(s), "
                    f"max score: {max_s:.4f}. "
                    f"Disruption may affect cell viability."
                )
        
        return "\n".join(lines)
    
    def _check_tumor_suppressors(
        self,
        gene_hits: Dict[str, List[Dict]],
    ) -> Dict[str, List[Dict]]:
        """Check for known tumor suppressor genes among hits."""
        _TSG = {
            'TP53', 'BRCA1', 'BRCA2', 'PTEN', 'RB1', 'APC', 'VHL',
            'CDKN2A', 'CDKN2B', 'NF1', 'NF2', 'WT1', 'TSC1', 'TSC2',
            'MSH2', 'MLH1', 'MSH6', 'PMS2', 'STK11', 'SMAD4', 'BMPR1A',
            'ATM', 'ATR', 'CHEK2', 'PALB2', 'RAD51C', 'RAD51D', 'BRIP1',
            'MEN1', 'RET', 'CDH1', 'GATA2', 'RUNX1', 'CEBPA',
        }
        return {g: h for g, h in gene_hits.items() if g.upper() in _TSG}
    
    def _check_essential_genes(
        self,
        gene_hits: Dict[str, List[Dict]],
    ) -> Dict[str, List[Dict]]:
        """Check for known essential genes among hits."""
        _ESSENTIAL = {
            'GAPDH', 'ACTB', 'HSP90AA1', 'HSPA8', 'EEF1A1', 'RPLP0',
            'POLR2A', 'POLR2B', 'TBP', 'UBC', 'PPIA', 'RPS18', 'RPL13A',
            'RPL19', 'RPS9', 'B2M', 'HPRT1', 'PGK1', 'LDHA', 'PKM',
            'PCNA', 'MCM2', 'MCM3', 'MCM4', 'MCM5', 'TOP1', 'TOP2A',
        }
        return {g: h for g, h in gene_hits.items() if g.upper() in _ESSENTIAL}
    
    # ──────────────────────────────────────────────────────────────
    # Section 5: Conclusions & Recommendations
    # ──────────────────────────────────────────────────────────────
    
    def _section5_conclusions(
        self,
        sgRNA: str,
        scoring_df: Optional[List[Dict[str, Any]]],
        summary: Optional[Dict[str, Any]] = None,
        rna_result: Optional[Dict[str, Any]] = None,
    ) -> str:
        """Generate conclusions and recommendations."""
        lines = [
            "## 5. Conclusions & Recommendations",
            "",
        ]
        
        if not scoring_df:
            lines.append(
                f"The sgRNA **`{sgRNA}`** shows **no predicted off-target sites** "
                f"at the tested mismatch threshold. This guide is likely **highly specific**."
            )
            lines.append("")
            lines.append("**Recommendation:** Proceed with experimental validation to confirm specificity.")
            return "\n".join(lines)
        
        # Overall assessment
        total = len(scoring_df)
        high = summary.get("high_risk", 0) if summary else sum(1 for s in scoring_df if s.get("risk") == "HIGH")
        med = summary.get("medium_risk", 0) if summary else sum(1 for s in scoring_df if s.get("risk") == "MEDIUM")
        
        # Specificity assessment
        if high == 0 and med <= 5:
            specificity = "**HIGH SPECIFICITY** — This sgRNA is predicted to be highly specific with minimal off-target activity."
        elif high <= 2 and med <= 10:
            specificity = "**MODERATE SPECIFICITY** — This sgRNA shows some off-target activity. Consider alternative guides."
        else:
            specificity = "**LOW SPECIFICITY** — This sgRNA has significant predicted off-target activity. Strongly consider alternative guides."
        
        lines.extend([
            f"### Overall Assessment: {specificity}",
            "",
            f"- **Total off-target sites:** {total}",
            f"- **High-risk sites:** {high}",
            f"- **Medium-risk sites:** {med}",
        ])
        
        # RNA stability assessment
        if rna_result:
            rna_risk = rna_result.get("risk_level", "unknown")
            if rna_risk == "high":
                lines.append(
                    f"- **RNA stability risk:** 🔴 HIGH — structure may impair Cas9 binding"
                )
            elif rna_risk == "medium":
                lines.append(
                    f"- **RNA stability risk:** 🟡 MEDIUM — moderate structure concern"
                )
            else:
                lines.append(
                    f"- **RNA stability risk:** 🟢 LOW — favorable stability profile"
                )
        
        # Recommendations
        lines.extend([
            "",
            "### Recommendations",
            "",
        ])
        
        if high > 0:
            lines.append(
                "1. 🔴 **Validate top high-risk sites experimentally** "
                "(T7E1 assay, targeted amplicon sequencing, or GUIDE-seq)"
            )
        
        if med > 5:
            lines.append(
                "2. 🟡 **Consider alternative sgRNA designs** targeting the same "
                "genomic region but with fewer predicted off-targets"
            )
        
        lines.append(
            "3. 🔬 **Perform in vitro cleavage assay** to confirm on-target "
            "efficiency before cellular experiments"
        )
        
        lines.append(
            "4. 📊 **Use targeted deep sequencing** at predicted off-target loci "
            "in edited cells to measure indel frequencies"
        )
        
        lines.append(
            "5. 🧬 **Consider high-fidelity Cas9 variants** (eSpCas9, SpCas9-HF1, "
            "HypaCas9) if off-target activity is confirmed experimentally"
        )
        
        return "\n".join(lines)
    
    # ──────────────────────────────────────────────────────────────
    # Header & Footer
    # ──────────────────────────────────────────────────────────────
    
    def _make_header(self, sgRNA: str) -> str:
        """Generate report header."""
        timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        return (
            f"# CRISPR Off-Target Analysis Report\n\n"
            f"**sgRNA:** `{sgRNA}`  \n"
            f"**Generated:** {timestamp}  \n"
            f"**Pipeline:** CRISPR Off-Target Agent v2.0\n\n"
            f"---"
        )
    
    def _make_footer(self) -> str:
        """Generate report footer."""
        return (
            f"---\n\n"
            f"*Report generated by CRISPR Off-Target Agent. "
            f"All scores are computational predictions and should be "
            f"validated experimentally.*\n\n"
            f"**References:**\n"
            f"- Doench et al. (2016) *Nat Biotechnol* 34:184-191 — CFD scoring\n"
            f"- Hsu et al. (2013) *Nat Biotechnol* 31:827-832 — MIT scoring\n"
            f"- Cameron et al. (2017) *Nat Methods* 14:600-606 — SITE-seq\n"
            f"- Bae et al. (2014) *Bioinformatics* 30:1473-1475 — Cas-OFFinder"
        )
    
    # ──────────────────────────────────────────────────────────────
    # Utility helpers
    # ──────────────────────────────────────────────────────────────
    
    @staticmethod
    def _gc_content(seq: str) -> float:
        """Calculate GC content percentage."""
        seq_upper = seq.upper()
        gc = sum(1 for c in seq_upper if c in 'GC')
        return (gc / len(seq_upper) * 100) if seq_upper else 0.0
    
    @staticmethod
    def _base_counts(seq: str) -> Dict[str, int]:
        """Count each base."""
        seq_upper = seq.upper()
        return {
            'A': seq_upper.count('A'),
            'C': seq_upper.count('C'),
            'G': seq_upper.count('G'),
            'T': seq_upper.count('T'),
        }
    
    @staticmethod
    def _base_composition_bar(counts: Dict[str, int]) -> str:
        """Generate ASCII bar chart of base composition."""
        max_count = max(counts.values()) if counts else 1
        scale = 40 / max_count if max_count > 0 else 1
        
        lines = []
        for base, color in [('A', '█'), ('C', '▓'), ('G', '▒'), ('T', '░')]:
            bar_len = int(counts.get(base, 0) * scale)
            bar = color * bar_len
            lines.append(f"  {base}: {bar} {counts.get(base, 0)}")
        
        return "\n".join(lines)
