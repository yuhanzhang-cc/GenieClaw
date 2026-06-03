"""
Cas-OFFinder Off-Target Scanner

Implements ScannerProtocol using the Cas-OFFinder tool (Bae et al. 2014,
Bioinformatics) for genome-wide off-target site identification.

Cas-OFFinder is a widely-used, fast offline tool that searches a reference
genome for potential CRISPR-Cas9 off-target sites with up to N mismatches
and optional DNA/RNA bulge support.

If Cas-OFFinder is not installed, falls back to a Python-based
regular-expression scanner.
"""

import subprocess
import shutil
import tempfile
import os
import re
import hashlib
from pathlib import Path
from typing import List, Dict, Optional, Tuple
from dataclasses import dataclass

from src.interfaces.scanner import ScannerProtocol


# ──────────────────────────────────────────────────────────────────
# Data structures
# ──────────────────────────────────────────────────────────────────

@dataclass
class OffTargetHit:
    """A single off-target site returned by the scanner."""
    chrom: str
    start: int          # 0-based
    end: int            # 0-based (start + 23 for 20bp+PAM)
    sequence: str       # genomic sequence (protospacer + PAM)
    strand: str         # '+' or '-'
    mismatches: int     # number of mismatches
    bulge_type: str     # 'DNA', 'RNA', or 'X' (none)
    bulge_size: int     # bulge size in nucleotides
    name: str           # unique identifier


# ──────────────────────────────────────────────────────────────────
# Cas-OFFinder Scanner
# ──────────────────────────────────────────────────────────────────

class CasOffinderScanner:
    """
    Genome-wide off-target scanner using Cas-OFFinder.
    
    Falls back to a pure-Python regex scanner if cas-offinder
    binary is not found on PATH.
    """
    
    # Default output directory
    DEFAULT_OUTDIR = Path("output/scanner")
    
    def __init__(
        self,
        genome_path: Optional[Path] = None,
        cas_offinder_bin: Optional[str] = None,
        output_dir: Optional[Path] = None,
        n_threads: int = 1,
    ):
        """
        Initialize Cas-OFFinder scanner.
        
        Args:
            genome_path: Path to reference genome FASTA.
            cas_offinder_bin: Path to cas-offinder binary (auto-detect if None).
            output_dir: Directory for output BED files.
            n_threads: Number of threads for Cas-OFFinder.
        """
        self.genome_path = genome_path
        self.cas_offinder_bin = cas_offinder_bin
        self.output_dir = output_dir or self.DEFAULT_OUTDIR
        self.n_threads = n_threads
        
        self.output_dir.mkdir(parents=True, exist_ok=True)
        
        # Detect Cas-OFFinder
        self._has_cas_offinder: Optional[bool] = None
    
    # ── Protocol implementation ───────────────────────────────────
    
    def set_genome(self, genome_path: Path) -> None:
        """Set the reference genome FASTA path."""
        if not genome_path.exists():
            raise FileNotFoundError(f"Genome file not found: {genome_path}")
        self.genome_path = Path(genome_path).resolve()
    
    def scan(
        self,
        sgRNA: str,
        max_mismatches: int = 3,
        pam: str = "NGG",
    ) -> Path:
        """
        Scan genome for off-target sites for a single sgRNA.
        
        Args:
            sgRNA: 20-nt guide RNA spacer (5' → 3').
            max_mismatches: Maximum allowed mismatches (0-5).
            pam: PAM sequence (default "NGG").
            
        Returns:
            Path to BED file with results.
        """
        self._ensure_genome()
        
        sgRNA_clean = sgRNA.upper().strip()
        self._validate_sgRNA(sgRNA_clean)
        
        # Generate a stable output filename
        safe_name = self._safe_name(sgRNA_clean, max_mismatches, pam)
        bed_path = self.output_dir / f"{safe_name}.bed"
        
        # Skip if already computed
        if bed_path.exists():
            return bed_path
        
        if self._check_cas_offinder():
            bed_path = self._scan_cas_offinder(sgRNA_clean, max_mismatches, pam, bed_path)
        else:
            bed_path = self._scan_fallback(sgRNA_clean, max_mismatches, pam, bed_path)
        
        return bed_path
    
    def scan_multiple(
        self,
        sgRNAs: List[str],
        max_mismatches: int = 3,
        pam: str = "NGG",
    ) -> Dict[str, Path]:
        """
        Scan for multiple sgRNAs.
        
        Args:
            sgRNAs: List of 20-nt guide RNA spacer sequences.
            max_mismatches: Maximum allowed mismatches.
            pam: PAM sequence.
            
        Returns:
            Dict mapping sgRNA → BED file path.
        """
        self._ensure_genome()
        
        results = {}
        for sg in sgRNAs:
            bed_path = self.scan(sg, max_mismatches, pam)
            results[sg] = bed_path
        
        return results
    
    def get_name(self) -> str:
        """Return scanner implementation name."""
        if self._check_cas_offinder():
            return f"Cas-OFFinder {self._get_cas_offinder_version()}"
        return "Regex Fallback Scanner"
    
    # ── Internal: Cas-OFFinder binary detection ───────────────────
    
    def _check_cas_offinder(self) -> bool:
        """Check if Cas-OFFinder is available."""
        if self._has_cas_offinder is not None:
            return self._has_cas_offinder
        
        bin_path = self.cas_offinder_bin or "cas-offinder"
        
        try:
            result = subprocess.run(
                [bin_path, "--version"],
                capture_output=True,
                text=True,
                timeout=5,
            )
            self._has_cas_offinder = result.returncode == 0
            if self._has_cas_offinder:
                self.cas_offinder_bin = bin_path
        except (FileNotFoundError, subprocess.TimeoutExpired):
            self._has_cas_offinder = False
        
        return self._has_cas_offinder
    
    def _get_cas_offinder_version(self) -> str:
        """Get Cas-OFFinder version string."""
        try:
            result = subprocess.run(
                [self.cas_offinder_bin or "cas-offinder", "--version"],
                capture_output=True, text=True, timeout=5,
            )
            return result.stdout.strip().split('\n')[0]
        except Exception:
            return "unknown"
    
    # ── Internal: Cas-OFFinder scan ───────────────────────────────
    
    def _scan_cas_offinder(
        self,
        sgRNA: str,
        max_mismatches: int,
        pam: str,
        bed_path: Path,
    ) -> Path:
        """
        Run Cas-OFFinder and parse output to BED.
        """
        input_file = self._make_cas_offinder_input(sgRNA, max_mismatches, pam)
        
        try:
            # Run Cas-OFFinder
            output_file = input_file.with_suffix('.output.txt')
            
            cmd = [
                self.cas_offinder_bin or "cas-offinder",
                str(input_file),
                "G",  # output all results (not just summary)
                str(output_file),
            ]
            
            subprocess.run(cmd, check=True, timeout=3600)
            
            # Parse output to BED
            hits = self._parse_cas_offinder_output(output_file)
            self._hits_to_bed(hits, bed_path, sgRNA)
            
        finally:
            # Cleanup temp files
            for f in [input_file, output_file]:
                if f.exists():
                    f.unlink()
        
        return bed_path
    
    def _make_cas_offinder_input(
        self,
        sgRNA: str,
        max_mismatches: int,
        pam: str,
    ) -> Path:
        """
        Create Cas-OFFinder input file.
        
        Format:
          <genome_path>
          <target_seq_with_PAM> <mismatches>
        """
        input_path = self.output_dir / f"_casoffinder_input_{hashlib.md5(sgRNA.encode()).hexdigest()[:8]}.txt"
        
        # For Cas-OFFinder, provide the target with PAM
        target_with_pam = sgRNA + pam.replace('N', 'N')
        
        with open(input_path, 'w') as f:
            f.write(f"{self.genome_path}\n")
            f.write(f"{target_with_pam} {max_mismatches}\n")
        
        return input_path
    
    @staticmethod
    def _parse_cas_offinder_output(output_path: Path) -> List[OffTargetHit]:
        """
        Parse Cas-OFFinder output.
        
        Output format (tab-separated):
          target_seq  chrom  position  strand  mismatches  bulge_type  bulge_size  off_target_seq
        
        position is 0-based.
        """
        hits = []
        
        with open(output_path) as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                
                parts = line.split('\t')
                if len(parts) < 8:
                    continue
                
                target_seq = parts[0]
                chrom = parts[1]
                pos = int(parts[2])
                strand = parts[3]
                mismatches = int(parts[4])
                bulge_type = parts[5] if len(parts) > 5 else "X"
                bulge_size = int(parts[6]) if len(parts) > 6 else 0
                ot_seq = parts[7] if len(parts) > 7 else ""
                
                # Protospacer is 20bp, PAM is 3bp → total 23bp
                end = pos + 23
                
                name = f"OT_{chrom}_{pos}_{strand}_{mismatches}mm"
                
                hits.append(OffTargetHit(
                    chrom=chrom,
                    start=pos,
                    end=end,
                    sequence=ot_seq,
                    strand=strand,
                    mismatches=mismatches,
                    bulge_type=bulge_type,
                    bulge_size=bulge_size,
                    name=name,
                ))
        
        return hits
    
    # ── Internal: fallback regex scanner ──────────────────────────
    
    def _scan_fallback(
        self,
        sgRNA: str,
        max_mismatches: int,
        pam: str,
        bed_path: Path,
    ) -> Path:
        """
        Pure-Python regex-based off-target search.
        
        Strategy:
          1. Generate all possible off-target sequences with ≤N mismatches
             plus PAM variant (limited to keep search tractable for N≤3).
          2. Scan genome FASTA for each pattern.
          3. Collect hits into BED.
        
        Limitations:
          - Slower than Cas-OFFinder for large genomes.
          - Limited to ≤3 mismatches for performance.
        """
        if max_mismatches > 3:
            raise ValueError(
                f"Fallback scanner supports max_mismatches ≤ 3. "
                f"Install Cas-OFFinder for higher mismatch searches."
            )
        
        # Generate search patterns
        patterns = self._generate_mismatch_patterns(sgRNA, max_mismatches, pam)
        
        # Scan genome
        hits: List[OffTargetHit] = []
        genome_text = self._load_genome_text()
        
        for chrom, seq in genome_text.items():
            for pattern, mm_count in patterns:
                for match in re.finditer(pattern, seq, re.IGNORECASE):
                    start = match.start()
                    end = start + 23  # 20bp spacer + 3bp PAM
                    
                    name = f"OT_{chrom}_{start}_+_{mm_count}mm"
                    
                    hits.append(OffTargetHit(
                        chrom=chrom,
                        start=start,
                        end=end,
                        sequence=match.group(),
                        strand='+',
                        mismatches=mm_count,
                        bulge_type='X',
                        bulge_size=0,
                        name=name,
                    ))
        
        # Deduplicate
        seen = set()
        unique_hits = []
        for hit in hits:
            key = (hit.chrom, hit.start, hit.strand)
            if key not in seen:
                seen.add(key)
                unique_hits.append(hit)
        
        self._hits_to_bed(unique_hits, bed_path, sgRNA)
        return bed_path
    
    @staticmethod
    def _generate_mismatch_patterns(
        sgRNA: str,
        max_mismatches: int,
        pam: str,
    ) -> List[Tuple[str, int]]:
        """
        Generate all regex patterns for sequences with ≤N mismatches.
        
        For efficiency, generates patterns with IUPAC ambiguity codes
        where multiple bases are accepted at mismatched positions.
        
        Returns:
            List of (regex_pattern, mismatch_count) tuples.
        """
        patterns = []
        
        # IUPAC ambiguity codes for single-base substitutions
        IUPAC = {
            'A': '[CGT]',  # not-A
            'C': '[AGT]',  # not-C
            'G': '[ACT]',  # not-G
            'T': '[ACG]',  # not-T
        }
        
        # Expand PAM
        pam_patterns = CasOffinderScanner._expand_pam(pam)
        
        for mm in range(0, max_mismatches + 1):
            if mm == 0:
                # Perfect match
                for pam_re in pam_patterns:
                    patterns.append((sgRNA + pam_re, 0))
                continue
            
            # For 1-3 mismatches, generate patterns with ambiguity at mm positions
            # Limit: for mm=3 and positions=20 → C(20,3)=1140 patterns
            from itertools import combinations
            
            for pos_combo in combinations(range(20), mm):
                chars = list(sgRNA)
                for pos in pos_combo:
                    chars[pos] = IUPAC[sgRNA[pos]]
                spacer_pattern = ''.join(chars)
                
                for pam_re in pam_patterns:
                    patterns.append((spacer_pattern + pam_re, mm))
        
        return patterns
    
    @staticmethod
    def _expand_pam(pam: str) -> List[str]:
        """Expand PAM string with IUPAC codes into regex-friendly patterns."""
        IUPAC_PAM = {
            'N': '[ACGT]',
            'R': '[AG]',
            'Y': '[CT]',
            'S': '[GC]',
            'W': '[AT]',
            'K': '[GT]',
            'M': '[AC]',
            'B': '[CGT]',
            'D': '[AGT]',
            'H': '[ACT]',
            'V': '[ACG]',
        }
        
        chars = []
        for c in pam.upper():
            if c in IUPAC_PAM:
                chars.append(IUPAC_PAM[c])
            else:
                chars.append(c)
        
        return [''.join(chars)]
    
    def _load_genome_text(self) -> Dict[str, str]:
        """Load genome FASTA into dict of chrom → sequence."""
        genome: Dict[str, str] = {}
        current_chrom = None
        current_seq = []
        
        with open(self.genome_path) as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                if line.startswith('>'):
                    if current_chrom is not None:
                        genome[current_chrom] = ''.join(current_seq)
                    # Extract chromosome name (first word after '>')
                    current_chrom = line[1:].split()[0]
                    current_seq = []
                else:
                    current_seq.append(line.upper())
        
        if current_chrom is not None:
            genome[current_chrom] = ''.join(current_seq)
        
        return genome
    
    # ── Internal: BED output ─────────────────────────────────────
    
    def _hits_to_bed(
        self,
        hits: List[OffTargetHit],
        bed_path: Path,
        sgRNA: str,
    ) -> None:
        """
        Convert OffTargetHit list to BED format and save.
        
        BED6+ format:
          chrom  start  end  name  score  strand  [sequence]  [mismatches]  [bulge]
        """
        with open(bed_path, 'w') as f:
            for hit in hits:
                # BED is 0-based, half-open [start, end)
                # Score: inverted mismatch count (higher = better)
                score = max(0, 1000 - hit.mismatches * 200)
                
                line = (
                    f"{hit.chrom}\t{hit.start}\t{hit.end}\t"
                    f"{hit.name}\t{score}\t{hit.strand}\t"
                    f"{hit.sequence}\t{hit.mismatches}\t"
                    f"{hit.bulge_type}:{hit.bulge_size}\n"
                )
                f.write(line)
    
    # ── Helpers ───────────────────────────────────────────────────
    
    def _ensure_genome(self) -> None:
        """Validate that genome is set and exists."""
        if self.genome_path is None:
            raise ValueError(
                "Reference genome not set. Call set_genome() first."
            )
        if not self.genome_path.exists():
            raise FileNotFoundError(
                f"Genome file not found: {self.genome_path}"
            )
    
    @staticmethod
    def _validate_sgRNA(sgRNA: str) -> None:
        """Validate sgRNA sequence."""
        if len(sgRNA) != 20:
            raise ValueError(
                f"sgRNA must be 20 nt. Got {len(sgRNA)}: {sgRNA}"
            )
        if not all(c in 'ACGT' for c in sgRNA):
            raise ValueError(
                f"sgRNA contains invalid nucleotides: {sgRNA}"
            )
    
    @staticmethod
    def _safe_name(sgRNA: str, max_mm: int, pam: str) -> str:
        """Generate safe filename from parameters."""
        return f"offtargets_{sgRNA}_{max_mm}mm_{pam.replace('N', 'X')}"
