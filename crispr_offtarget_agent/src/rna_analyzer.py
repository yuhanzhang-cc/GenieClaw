"""
RNA Stability Analyzer for sgRNA Design

Analyzes sgRNA secondary structure, GC content, and stability
to predict potential issues with Cas9 binding and guide efficiency.

Uses ViennaRNA RNAfold when available; falls back to a Python-based
nearest-neighbor energy model for secondary structure prediction.

Also detects G-quadruplex (G4) motifs that may cause aggregation
or reduced guide availability.
"""

from typing import List, Dict, Optional, Tuple, Set
from dataclasses import dataclass, field
import subprocess
import math
import re
import shutil


@dataclass
class RNAStructureResult:
    """Complete RNA structure analysis results."""
    sequence: str
    mfe: float                    # Minimum free energy (kcal/mol)
    structure: str                # Dot-bracket notation
    ensemble_diversity: float     # 0-1, higher = more diverse structures
    gc_content: float             # 0-1
    risk_level: str               # 'low', 'medium', 'high'
    risk_flags: List[str]         # Specific warnings
    recommendations: List[str]    # Suggested improvements
    has_g4: bool                  # G-quadruplex detected
    g4_positions: List[Tuple[int, int]]  # G4 motif positions
    stability_score: float        # 0-1 normalized, higher = more stable


# ──────────────────────────────────────────────────────────────────
# Nearest-neighbor energy parameters (simplified Turner rules)
# ──────────────────────────────────────────────────────────────────

# Watson-Crick nearest-neighbor free energy (kcal/mol at 37°C)
# From: SantaLucia (1998) PNAS 95:1460-1465
NN_ENERGIES: Dict[str, float] = {
    'AA/TT': -1.00, 'AT/TA': -0.88, 'TA/AT': -0.58,
    'CA/GT': -1.45, 'GT/CA': -1.44, 'CT/GA': -1.28,
    'GA/CT': -1.30, 'CG/GC': -2.17, 'GC/CG': -2.24,
    'GG/CC': -1.84, 'CC/GG': -1.84,
}

# Initiation free energy (kcal/mol)
NN_INITIATION: float = 3.4

# Terminal AU penalty
AU_PENALTY: float = 0.5

# Symmetry correction for self-complementary duplexes
SYMMETRY_CORRECTION: float = -0.4


class RNAStabilityAnalyzer:
    """
    Analyzes sgRNA secondary structure and stability.
    
    Uses ViennaRNA RNAfold when available, otherwise employs a
    simplified Nussinov-style dynamic programming algorithm with
    nearest-neighbor energy parameters.
    """
    
    def __init__(
        self,
        vienna_rna_path: Optional[str] = None,
        temperature: float = 37.0,
    ):
        """
        Initialize RNA stability analyzer.
        
        Args:
            vienna_rna_path: Path to ViennaRNA binaries (auto-detect if None).
            temperature: Temperature in Celsius for energy calculations.
        """
        self.vienna_rna_path = vienna_rna_path
        self.temperature = temperature
        self._has_vienna: Optional[bool] = None
    
    def analyze(
        self,
        sgRNA: str,
        include_tracr: bool = False,
        tracr_handle: str = "GTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGC",
    ) -> RNAStructureResult:
        """
        Analyze sgRNA stability and structure.
        
        Args:
            sgRNA: 20-nt guide RNA spacer sequence (5' → 3').
            include_tracr: Whether to include tracrRNA handle in analysis.
            tracr_handle: tracrRNA handle sequence for full sgRNA analysis.
            
        Returns:
            RNAStructureResult with complete analysis.
        """
        sgRNA_clean = sgRNA.upper().strip()
        
        # Full sgRNA = spacer + tracrRNA handle
        if include_tracr:
            full_seq = sgRNA_clean + tracr_handle
            full_structure = self._predict_structure(full_seq)
        else:
            full_seq = sgRNA_clean
            full_structure = self._predict_structure(sgRNA_clean)
        
        # Extract spacer-only properties
        spacer_structure = full_structure["structure"][:20] if include_tracr else full_structure["structure"]
        
        # GC content
        gc = self._gc_content(sgRNA_clean)
        
        # G4 detection
        has_g4, g4_positions = self._detect_g4(sgRNA_clean)
        
        # Risk assessment
        risk_flags = []
        recommendations = []
        
        # Check MFE — less negative = less stable secondary structure
        # For sgRNA, we want moderate stability: not so stable it's hard to unwind
        # but stable enough to avoid degradation
        mfe = full_structure["mfe"]
        
        if mfe < -8.0:
            risk_flags.append(f"Strong secondary structure (MFE={mfe:.1f} kcal/mol) may impair Cas9 unwinding")
            recommendations.append("Consider mutating G/C-rich regions to reduce secondary structure")
        
        if mfe > -2.0:
            risk_flags.append(f"Very weak secondary structure (MFE={mfe:.1f} kcal/mol) may lead to rapid degradation")
            recommendations.append("Consider increasing GC content for better stability")
        
        # GC extremes
        if gc < 0.30:
            risk_flags.append(f"Low GC content ({gc*100:.0f}%) — reduced thermodynamic stability")
            recommendations.append("Increase GC content to 40-60% range")
        elif gc > 0.75:
            risk_flags.append(f"High GC content ({gc*100:.0f}%) — may form stable secondary structures")
            recommendations.append("Reduce GC content to 40-60% range")
        
        # G4 warning
        if has_g4:
            risk_flags.append(
                f"G-quadruplex motif detected at positions {g4_positions} — "
                f"may cause aggregation or stacking"
            )
            recommendations.append("Avoid runs of 3+ guanines; consider synonymous mutations")
        
        # Poly-T warning (RNA Pol III terminator)
        if 'TTTT' in sgRNA_clean:
            risk_flags.append("Poly-T stretch detected — may cause premature Pol III termination")
            recommendations.append("Break poly-T stretch with synonymous codon changes")
        
        # Homopolymer runs
        for base in 'ACGT':
            if base * 5 in sgRNA_clean:
                risk_flags.append(f"Poly-{base} run (5+) detected — may impair synthesis or folding")
                recommendations.append(f"Break homopolymer run of {base}")
        
        # Determine overall risk level
        risk_level = self._assess_risk(risk_flags, mfe, gc, has_g4)
        
        # Stability score (0-1, higher = better for sgRNA function)
        stability_score = self._compute_stability_score(mfe, gc, has_g4, risk_flags)
        
        return RNAStructureResult(
            sequence=sgRNA_clean,
            mfe=mfe,
            structure=spacer_structure,
            ensemble_diversity=full_structure.get("ensemble_diversity", 0.5),
            gc_content=gc,
            risk_level=risk_level,
            risk_flags=risk_flags,
            recommendations=recommendations,
            has_g4=has_g4,
            g4_positions=g4_positions,
            stability_score=stability_score,
        )
    
    def suggest_mutations(
        self,
        sgRNA: str,
        target_gene: str = "",
    ) -> List[Dict]:
        """
        Suggest mutations to improve sgRNA stability.
        
        Args:
            sgRNA: Original guide RNA sequence.
            target_gene: Target gene name (for context).
            
        Returns:
            List of mutation suggestions with position, original, suggested.
        """
        result = self.analyze(sgRNA)
        suggestions = []
        
        # If G4 detected, suggest breaking G-runs
        if result.has_g4:
            for start, end in result.g4_positions:
                g4_seq = sgRNA[start:end]
                # Suggest breaking the G4 by mutating a middle G
                mid = start + len(g4_seq) // 2
                if sgRNA[mid] == 'G':
                    # Try A or C (A is less destabilizing in DNA:DNA context)
                    suggestions.append({
                        "position": mid + 1,  # 1-indexed
                        "original": 'G',
                        "suggested": 'A',
                        "reason": f"Break G-quadruplex motif '{g4_seq}' at positions {start+1}-{end}"
                    })
        
        # If GC too high, suggest reducing in non-critical positions
        if result.gc_content > 0.70:
            # Find G/C positions in PAM-distal region (less critical)
            for i in range(min(8, len(sgRNA))):
                if sgRNA[i] in 'GC':
                    alt = 'A' if sgRNA[i] == 'G' else 'T'
                    suggestions.append({
                        "position": i + 1,
                        "original": sgRNA[i],
                        "suggested": alt,
                        "reason": f"Reduce GC content in PAM-distal tolerant region (position {i+1})"
                    })
        
        # If GC too low, suggest adding G/C in PAM-distal region
        if result.gc_content < 0.35:
            for i in range(min(8, len(sgRNA))):
                if sgRNA[i] in 'AT':
                    alt = 'G' if sgRNA[i] == 'A' else 'C'
                    suggestions.append({
                        "position": i + 1,
                        "original": sgRNA[i],
                        "suggested": alt,
                        "reason": f"Increase GC content in PAM-distal region (position {i+1})"
                    })
        
        return suggestions
    
    # ── structure prediction ──────────────────────────────────────
    
    def _predict_structure(self, sequence: str) -> Dict:
        """Predict RNA secondary structure."""
        if self._check_vienna_rna():
            return self._fold_vienna(sequence)
        else:
            return self._fold_python(sequence)
    
    def _fold_vienna(self, sequence: str) -> Dict:
        """Use ViennaRNA RNAfold for structure prediction."""
        try:
            result = subprocess.run(
                [self.vienna_rna_path or "RNAfold", "--noPS", "-T", str(self.temperature)],
                input=sequence + "\n",
                capture_output=True,
                text=True,
                timeout=30,
            )
            
            if result.returncode != 0:
                raise RuntimeError(f"RNAfold failed: {result.stderr}")
            
            # Parse output: "sequence\nstructure (MFE)"
            lines = result.stdout.strip().split('\n')
            if len(lines) >= 2:
                struct_line = lines[1]
                # Extract structure and MFE from format like "(((...)))  (-5.40)"
                parts = struct_line.strip().split()
                structure = parts[0] if parts else ""
                mfe_str = parts[-1] if len(parts) > 1 else "0.0"
                # Remove parentheses
                mfe = float(mfe_str.strip("()"))
                
                return {
                    "mfe": mfe,
                    "structure": structure[:len(sequence)],
                    "ensemble_diversity": 0.3,  # RNAfold doesn't return this easily
                }
        except Exception:
            pass
        
        return self._fold_python(sequence)
    
    def _fold_python(self, sequence: str) -> Dict:
        """
        Python-based secondary structure prediction using simplified
        Nussinov algorithm with nearest-neighbor energies.
        """
        n = len(sequence)
        
        # Nussinov DP table — maximum base pairs
        dp = [[0] * n for _ in range(n)]
        # Traceback table
        trace = [[0] * n for _ in range(n)]
        
        # Base pairing rules
        pairs = {('A', 'U'), ('U', 'A'), ('G', 'C'), ('C', 'G'), ('G', 'U'), ('U', 'G')}
        
        # Minimum hairpin loop size
        MIN_LOOP = 3
        
        # Fill DP table
        for length in range(1, n):
            for i in range(n - length):
                j = i + length
                
                # Case 1: i unpaired
                dp[i][j] = dp[i+1][j]
                trace[i][j] = 0  # i unpaired
                
                # Case 2: j unpaired
                if dp[i][j-1] > dp[i][j]:
                    dp[i][j] = dp[i][j-1]
                    trace[i][j] = 1  # j unpaired
                
                # Case 3: i-j paired (if possible)
                if j - i > MIN_LOOP and (sequence[i], sequence[j]) in pairs:
                    pair_score = 1 + dp[i+1][j-1]
                    if pair_score > dp[i][j]:
                        dp[i][j] = pair_score
                        trace[i][j] = 2  # i-j paired
                
                # Case 4: bifurcation k
                for k in range(i + 1, j):
                    bifurc_score = dp[i][k] + dp[k+1][j]
                    if bifurc_score > dp[i][j]:
                        dp[i][j] = bifurc_score
                        trace[i][j] = 3  # bifurcation at k (stored separately)
        
        # Traceback to get structure
        structure = ['.'] * n
        self._traceback(sequence, dp, trace, 0, n-1, structure, MIN_LOOP)
        structure_str = ''.join(structure)
        
        # Estimate MFE from base pair count and nearest-neighbor energies
        num_pairs = dp[0][n-1] if n > 0 else 0
        
        # Simplified energy estimate:
        # Each base pair contributes ~-1.5 kcal/mol on average
        # Initiation cost: +3.4 kcal/mol per helix
        # Estimate helix count from structure pattern
        helix_count = self._count_helices(structure_str)
        
        mfe = -(num_pairs * 1.5) + (helix_count * NN_INITIATION)
        
        # Ensemble diversity estimate (higher with more unpaired bases)
        unpaired = structure_str.count('.')
        ensemble_diversity = unpaired / n if n > 0 else 0.5
        
        return {
            "mfe": mfe,
            "structure": structure_str,
            "ensemble_diversity": ensemble_diversity,
        }
    
    def _traceback(
        self,
        seq: str,
        dp: List[List[int]],
        trace: List[List[int]],
        i: int,
        j: int,
        structure: List[str],
        min_loop: int,
    ) -> None:
        """Recursive traceback for Nussinov algorithm."""
        if i >= j:
            return
        
        if trace[i][j] == 0:
            # i unpaired
            self._traceback(seq, dp, trace, i+1, j, structure, min_loop)
        elif trace[i][j] == 1:
            # j unpaired
            self._traceback(seq, dp, trace, i, j-1, structure, min_loop)
        elif trace[i][j] == 2:
            # i-j paired
            structure[i] = '('
            structure[j] = ')'
            self._traceback(seq, dp, trace, i+1, j-1, structure, min_loop)
        else:
            # Bifurcation — find k
            for k in range(i + 1, j):
                if dp[i][j] == dp[i][k] + dp[k+1][j]:
                    self._traceback(seq, dp, trace, i, k, structure, min_loop)
                    self._traceback(seq, dp, trace, k+1, j, structure, min_loop)
                    break
    
    # ── G-quadruplex detection ────────────────────────────────────
    
    @staticmethod
    def _detect_g4(sequence: str) -> Tuple[bool, List[Tuple[int, int]]]:
        """
        Detect G-quadruplex motifs.
        
        G4 pattern: G_{3,5} N_{1,7} G_{3,5} N_{1,7} G_{3,5} N_{1,7} G_{3,5}
        
        Returns:
            (has_g4, list of (start, end) positions)
        """
        # Simplified G4 detection: look for GGG patterns with spacing
        positions = []
        
        # Pattern 1: Classic G4: G3+ N1-7 G3+ N1-7 G3+ N1-7 G3+
        g4_pattern = re.compile(r'(?=(G{3,5}.{1,7}G{3,5}.{1,7}G{3,5}.{1,7}G{3,5}))')
        
        for match in g4_pattern.finditer(sequence):
            start = match.start()
            end = match.end() - 1 + len(match.group(1))
            positions.append((start, end))
        
        # Pattern 2: Simple G4: any region with 4+ consecutive G stretches
        # (detected by the pattern above, but also check for shorter loops)
        
        return len(positions) > 0, positions
    
    # ── risk assessment ───────────────────────────────────────────
    
    @staticmethod
    def _assess_risk(
        flags: List[str],
        mfe: float,
        gc: float,
        has_g4: bool,
    ) -> str:
        """Determine overall risk level."""
        n_flags = len(flags)
        
        if n_flags >= 3 or (has_g4 and mfe < -6.0) or (gc < 0.25 or gc > 0.80):
            return "high"
        elif n_flags >= 2 or has_g4 or mfe < -5.0 or gc < 0.30 or gc > 0.70:
            return "medium"
        else:
            return "low"
    
    @staticmethod
    def _compute_stability_score(
        mfe: float,
        gc: float,
        has_g4: bool,
        flags: List[str],
    ) -> float:
        """
        Compute normalized stability score (0-1).
        
        1.0 = ideal for sgRNA function
        0.0 = severe stability problems
        """
        # MFE component: ideal range is [-5, -2] for sgRNA
        if -5 <= mfe <= -2:
            mfe_score = 1.0
        elif mfe < -10:
            mfe_score = 0.2
        elif mfe < -5:
            mfe_score = 0.4 + (mfe + 5) / 3 * 0.6
        elif mfe > -2:
            mfe_score = max(0.0, 1.0 - (mfe + 2) * 0.3)
        else:
            mfe_score = 0.5
        
        # GC component: ideal range [0.35, 0.65]
        if 0.35 <= gc <= 0.65:
            gc_score = 1.0
        elif gc < 0.35:
            gc_score = max(0.0, gc / 0.35)
        else:
            gc_score = max(0.0, (1.0 - gc) / 0.35)
        
        # G4 penalty
        g4_penalty = 0.3 if has_g4 else 0.0
        
        # Flag penalty
        flag_penalty = min(0.4, len(flags) * 0.1)
        
        score = (mfe_score * 0.4 + gc_score * 0.3) - g4_penalty - flag_penalty
        
        return max(0.0, min(1.0, score))
    
    # ── helpers ───────────────────────────────────────────────────
    
    def _check_vienna_rna(self) -> bool:
        """Check if ViennaRNA is available."""
        if self._has_vienna is not None:
            return self._has_vienna
        
        bin_path = self.vienna_rna_path or "RNAfold"
        
        result = subprocess.run(
            ["which", bin_path],
            capture_output=True, text=True,
        )
        
        if result.returncode == 0:
            self.vienna_rna_path = result.stdout.strip()
            self._has_vienna = True
        else:
            self._has_vienna = False
        
        return self._has_vienna
    
    @staticmethod
    def _gc_content(seq: str) -> float:
        """Calculate GC content."""
        gc = sum(1 for c in seq.upper() if c in 'GC')
        return gc / len(seq) if seq else 0.0
    
    @staticmethod
    def _count_helices(structure: str) -> int:
        """Count number of helices from dot-bracket structure."""
        helices = 0
        in_helix = False
        for c in structure:
            if c == '(':
                if not in_helix:
                    helices += 1
                    in_helix = True
            elif c == ')':
                pass  # paired bases
            elif c == '.':
                in_helix = False
        return helices
