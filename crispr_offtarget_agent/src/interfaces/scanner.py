"""
Scanner Protocol

Defines the interface that all off-target scanners must implement.

A Scanner is responsible for identifying potential off-target sites
in a reference genome for a given sgRNA sequence, typically by
searching for sequences with ≤N mismatches to the guide + PAM.
"""

from typing import Protocol, List, Dict, Optional
from pathlib import Path


class ScannerProtocol(Protocol):
    """
    Protocol for off-target scanning engines.
    
    Implementations include:
      - CasOffinderScanner (local Cas-OFFinder)
      - BowtieScanner (bowtie/bowtie2 based)
      - CrisprRGENScanner (online API)
      - FlashFryScanner
    """
    
    def set_genome(self, genome_path: Path) -> None:
        """
        Set the reference genome path.
        
        Must be called before scan().
        
        Args:
            genome_path: Path to reference genome FASTA file.
        """
        ...
    
    def scan(
        self,
        sgRNA: str,
        max_mismatches: int = 3,
        pam: str = "NGG",
    ) -> Path:
        """
        Scan genome for off-target sites.
        
        Args:
            sgRNA: 20-nt guide RNA spacer sequence (5' → 3').
            max_mismatches: Maximum allowed mismatches (0-5).
            pam: PAM sequence (default "NGG" for SpCas9).
            
        Returns:
            Path to BED file with off-target sites.
            BED format: chrom  start  end  name  score  strand  [sequence]  [mismatches]
        """
        ...
    
    def scan_multiple(
        self,
        sgRNAs: List[str],
        max_mismatches: int = 3,
        pam: str = "NGG",
    ) -> Dict[str, Path]:
        """
        Scan for multiple sgRNAs in batch.
        
        Args:
            sgRNAs: List of 20-nt guide RNA spacer sequences.
            max_mismatches: Maximum allowed mismatches.
            pam: PAM sequence.
            
        Returns:
            Dict mapping sgRNA → path to results BED file.
        """
        ...
    
    def get_name(self) -> str:
        """
        Return the scanner implementation name.
        
        Returns:
            Human-readable scanner name (e.g., "Cas-OFFinder v2.4").
        """
        ...
