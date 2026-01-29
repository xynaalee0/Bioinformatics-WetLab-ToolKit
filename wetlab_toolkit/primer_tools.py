"""
Primer Design and Analysis Tools

This module provides tools for designing and analyzing PCR primers,
including Tm calculation, GC content analysis, and primer validation.
"""

import re
from dataclasses import dataclass
from typing import List, Tuple, Optional, Dict
import math


@dataclass
class PrimerQuality:
    """Stores primer quality assessment results."""
    is_valid: bool
    gc_content: float
    melting_temp: float
    length: int
    issues: List[str]
    score: float  # 0-100 quality score


class PrimerAnalyzer:
    """
    Analyzes PCR primers for various properties including Tm, GC content,
    secondary structures, and overall quality.
    """
    
    # Thermodynamic parameters for nearest-neighbor Tm calculation (SantaLucia 1998)
    NN_PARAMS = {
        'AA': (-7.9, -22.2), 'TT': (-7.9, -22.2),
        'AT': (-7.2, -20.4), 'TA': (-7.2, -21.3),
        'CA': (-8.5, -22.7), 'TG': (-8.5, -22.7),
        'GT': (-8.4, -22.4), 'AC': (-8.4, -22.4),
        'CT': (-7.8, -21.0), 'AG': (-7.8, -21.0),
        'GA': (-8.2, -22.2), 'TC': (-8.2, -22.2),
        'CG': (-10.6, -27.2), 'GC': (-9.8, -24.4),
        'GG': (-8.0, -19.9), 'CC': (-8.0, -19.9),
    }
    
    # Initiation parameters
    INIT_PARAMS = {
        'A': (2.3, 4.1), 'T': (2.3, 4.1),
        'G': (0.1, -2.8), 'C': (0.1, -2.8)
    }
    
    def __init__(self, sequence: str):
        """
        Initialize primer analyzer with a DNA sequence.
        
        Args:
            sequence: DNA primer sequence (5' to 3')
        """
        self.sequence = self._clean_sequence(sequence)
        self._validate_sequence()
    
    def _clean_sequence(self, sequence: str) -> str:
        """Remove whitespace and convert to uppercase."""
        return re.sub(r'\s+', '', sequence.upper())
    
    def _validate_sequence(self) -> None:
        """Validate that sequence contains only valid nucleotides."""
        valid_bases = set('ATGCN')
        invalid = set(self.sequence) - valid_bases
        if invalid:
            raise ValueError(f"Invalid nucleotides in sequence: {invalid}")
    
    def gc_content(self) -> float:
        """
        Calculate GC content percentage.
        
        Returns:
            GC content as percentage (0-100)
        """
        if len(self.sequence) == 0:
            return 0.0
        gc_count = self.sequence.count('G') + self.sequence.count('C')
        return round((gc_count / len(self.sequence)) * 100, 2)
    
    def melting_temperature(self, method: str = 'nearest_neighbor',
                           na_conc: float = 50.0,
                           primer_conc: float = 250.0) -> float:
        """
        Calculate melting temperature using various methods.
        
        Args:
            method: 'basic', 'salt_adjusted', or 'nearest_neighbor'
            na_conc: Sodium concentration in mM (for salt_adjusted and nn)
            primer_conc: Primer concentration in nM (for nearest_neighbor)
        
        Returns:
            Melting temperature in °C
        """
        if method == 'basic':
            return self._tm_basic()
        elif method == 'salt_adjusted':
            return self._tm_salt_adjusted(na_conc)
        elif method == 'nearest_neighbor':
            return self._tm_nearest_neighbor(na_conc, primer_conc)
        else:
            raise ValueError(f"Unknown method: {method}")
    
    def _tm_basic(self) -> float:
        """Basic Tm calculation (Wallace rule)."""
        a_count = self.sequence.count('A')
        t_count = self.sequence.count('T')
        g_count = self.sequence.count('G')
        c_count = self.sequence.count('C')
        
        if len(self.sequence) < 14:
            tm = (a_count + t_count) * 2 + (g_count + c_count) * 4
        else:
            tm = 64.9 + 41 * (g_count + c_count - 16.4) / len(self.sequence)
        
        return round(tm, 2)
    
    def _tm_salt_adjusted(self, na_conc: float) -> float:
        """Salt-adjusted Tm calculation."""
        gc = self.gc_content()
        n = len(self.sequence)
        
        tm = 81.5 + 16.6 * math.log10(na_conc / 1000) + 0.41 * gc - (675 / n)
        return round(tm, 2)
    
    def _tm_nearest_neighbor(self, na_conc: float, primer_conc: float) -> float:
        """Nearest-neighbor Tm calculation (SantaLucia method)."""
        if len(self.sequence) < 2:
            return self._tm_basic()
        
        # Calculate enthalpy and entropy
        dH = 0.0  # kcal/mol
        dS = 0.0  # cal/(mol·K)
        
        # Initiation parameters
        init_H, init_S = self.INIT_PARAMS.get(self.sequence[0], (0, 0))
        dH += init_H
        dS += init_S
        
        term_H, term_S = self.INIT_PARAMS.get(self.sequence[-1], (0, 0))
        dH += term_H
        dS += term_S
        
        # Nearest-neighbor contributions
        for i in range(len(self.sequence) - 1):
            dinuc = self.sequence[i:i+2]
            if dinuc in self.NN_PARAMS:
                h, s = self.NN_PARAMS[dinuc]
                dH += h
                dS += s
        
        # Salt correction
        dS += 0.368 * (len(self.sequence) - 1) * math.log(na_conc / 1000)
        
        # Calculate Tm
        R = 1.987  # Gas constant in cal/(mol·K)
        primer_conc_M = primer_conc * 1e-9  # Convert nM to M
        
        tm = (dH * 1000) / (dS + R * math.log(primer_conc_M / 4)) - 273.15
        return round(tm, 2)
    
    def find_hairpins(self, min_stem: int = 4, max_loop: int = 8) -> List[Dict]:
        """
        Find potential hairpin structures in the primer.
        
        Args:
            min_stem: Minimum stem length
            max_loop: Maximum loop size
        
        Returns:
            List of potential hairpin structures
        """
        hairpins = []
        seq = self.sequence
        n = len(seq)
        
        complement = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}
        
        for loop_size in range(3, max_loop + 1):
            for i in range(n - 2 * min_stem - loop_size + 1):
                for stem_len in range(min_stem, (n - i - loop_size) // 2 + 1):
                    stem1 = seq[i:i + stem_len]
                    loop_start = i + stem_len
                    stem2_start = loop_start + loop_size
                    stem2 = seq[stem2_start:stem2_start + stem_len]
                    
                    # Check if stems are complementary
                    matches = sum(1 for a, b in zip(stem1, stem2[::-1]) 
                                 if complement.get(a) == b)
                    
                    if matches >= min_stem:
                        dG = -1.5 * matches  # Simplified ΔG estimation
                        hairpins.append({
                            'position': i,
                            'stem_length': stem_len,
                            'loop_size': loop_size,
                            'stem1': stem1,
                            'stem2': stem2,
                            'delta_G': round(dG, 2)
                        })
        
        return hairpins
    
    def find_dimers(self, other_primer: Optional[str] = None) -> List[Dict]:
        """
        Find potential primer dimer formations.
        
        Args:
            other_primer: Sequence of another primer (for cross-dimers)
                         If None, checks for self-dimers
        
        Returns:
            List of potential dimer structures
        """
        seq1 = self.sequence
        seq2 = other_primer.upper() if other_primer else self.sequence
        
        complement = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}
        seq2_rc = ''.join(complement.get(b, 'N') for b in reversed(seq2))
        
        dimers = []
        min_match = 4
        
        for i in range(len(seq1)):
            for j in range(len(seq2_rc)):
                match_len = 0
                while (i + match_len < len(seq1) and 
                       j + match_len < len(seq2_rc) and
                       seq1[i + match_len] == seq2_rc[j + match_len]):
                    match_len += 1
                
                if match_len >= min_match:
                    dG = -1.2 * match_len  # Simplified ΔG
                    dimers.append({
                        'type': 'self-dimer' if other_primer is None else 'cross-dimer',
                        'position1': i,
                        'position2': len(seq2) - j - match_len,
                        'length': match_len,
                        'sequence': seq1[i:i + match_len],
                        'delta_G': round(dG, 2)
                    })
        
        return dimers
    
    def check_3prime_stability(self, window: int = 5) -> Dict:
        """
        Check 3' end stability (important for primer extension).
        
        Args:
            window: Number of bases at 3' end to analyze
        
        Returns:
            Dictionary with 3' end analysis
        """
        end_seq = self.sequence[-window:]
        gc_count = end_seq.count('G') + end_seq.count('C')
        
        # Check for GC clamp (G or C at 3' end)
        has_gc_clamp = self.sequence[-1] in 'GC'
        
        # Check for runs of same base at 3' end
        last_base = self.sequence[-1]
        run_length = 1
        for i in range(len(self.sequence) - 2, -1, -1):
            if self.sequence[i] == last_base:
                run_length += 1
            else:
                break
        
        return {
            'sequence': end_seq,
            'gc_count': gc_count,
            'gc_percent': round(gc_count / len(end_seq) * 100, 1),
            'has_gc_clamp': has_gc_clamp,
            'terminal_run': run_length,
            'terminal_base': last_base,
            'is_stable': gc_count >= 2 and run_length <= 3
        }
    
    def analyze(self) -> PrimerQuality:
        """
        Perform comprehensive primer quality analysis.
        
        Returns:
            PrimerQuality object with assessment results
        """
        issues = []
        score = 100
        
        # Length check (optimal: 18-25 bp)
        length = len(self.sequence)
        if length < 18:
            issues.append(f"Primer too short ({length} bp, optimal: 18-25)")
            score -= 20
        elif length > 25:
            issues.append(f"Primer too long ({length} bp, optimal: 18-25)")
            score -= 10
        
        # GC content check (optimal: 40-60%)
        gc = self.gc_content()
        if gc < 40:
            issues.append(f"Low GC content ({gc}%, optimal: 40-60%)")
            score -= 15
        elif gc > 60:
            issues.append(f"High GC content ({gc}%, optimal: 40-60%)")
            score -= 15
        
        # Tm check (optimal: 55-65°C)
        tm = self.melting_temperature()
        if tm < 55:
            issues.append(f"Low Tm ({tm}°C, optimal: 55-65°C)")
            score -= 15
        elif tm > 65:
            issues.append(f"High Tm ({tm}°C, optimal: 55-65°C)")
            score -= 10
        
        # 3' end stability
        stability = self.check_3prime_stability()
        if not stability['is_stable']:
            issues.append("Unstable 3' end")
            score -= 10
        if not stability['has_gc_clamp']:
            issues.append("No GC clamp at 3' end")
            score -= 5
        
        # Repeat sequences
        for base in 'ATGC':
            if base * 4 in self.sequence:
                issues.append(f"Contains {base} repeat (4+ consecutive)")
                score -= 10
        
        # Hairpin check
        hairpins = self.find_hairpins()
        strong_hairpins = [h for h in hairpins if h['delta_G'] < -3.0]
        if strong_hairpins:
            issues.append(f"Potential hairpin structures ({len(strong_hairpins)} found)")
            score -= 10
        
        # Self-dimer check
        dimers = self.find_dimers()
        strong_dimers = [d for d in dimers if d['delta_G'] < -5.0]
        if strong_dimers:
            issues.append(f"Potential self-dimer structures ({len(strong_dimers)} found)")
            score -= 10
        
        score = max(0, score)
        
        return PrimerQuality(
            is_valid=score >= 60,
            gc_content=gc,
            melting_temp=tm,
            length=length,
            issues=issues if issues else ["No issues found"],
            score=score
        )


class PrimerDesigner:
    """
    Designs primers for a given template sequence.
    """
    
    def __init__(self, template: str):
        """
        Initialize primer designer with template sequence.
        
        Args:
            template: DNA template sequence
        """
        self.template = re.sub(r'\s+', '', template.upper())
        self._validate_template()
    
    def _validate_template(self) -> None:
        """Validate template sequence."""
        valid_bases = set('ATGCN')
        invalid = set(self.template) - valid_bases
        if invalid:
            raise ValueError(f"Invalid nucleotides in template: {invalid}")
    
    def _reverse_complement(self, sequence: str) -> str:
        """Get reverse complement of sequence."""
        complement = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G', 'N': 'N'}
        return ''.join(complement[b] for b in reversed(sequence))
    
    def design_primers(self, 
                      product_size: Tuple[int, int] = (150, 500),
                      primer_length: Tuple[int, int] = (18, 25),
                      tm_range: Tuple[float, float] = (55.0, 65.0),
                      gc_range: Tuple[float, float] = (40.0, 60.0),
                      max_results: int = 5) -> List[Dict]:
        """
        Design primer pairs for the template.
        
        Args:
            product_size: (min, max) product size in bp
            primer_length: (min, max) primer length
            tm_range: (min, max) melting temperature
            gc_range: (min, max) GC content percentage
            max_results: Maximum number of primer pairs to return
        
        Returns:
            List of primer pair designs ranked by quality
        """
        min_product, max_product = product_size
        min_len, max_len = primer_length
        min_tm, max_tm = tm_range
        min_gc, max_gc = gc_range
        
        candidates = []
        
        # Find forward primers
        forward_primers = []
        for start in range(len(self.template) - min_product):
            for length in range(min_len, min(max_len + 1, len(self.template) - start)):
                primer_seq = self.template[start:start + length]
                if 'N' in primer_seq:
                    continue
                
                analyzer = PrimerAnalyzer(primer_seq)
                gc = analyzer.gc_content()
                tm = analyzer.melting_temperature()
                
                if min_gc <= gc <= max_gc and min_tm <= tm <= max_tm:
                    quality = analyzer.analyze()
                    if quality.score >= 60:
                        forward_primers.append({
                            'sequence': primer_seq,
                            'position': start,
                            'length': length,
                            'tm': tm,
                            'gc': gc,
                            'score': quality.score
                        })
        
        # Find reverse primers and match pairs
        for fwd in forward_primers:
            fwd_end = fwd['position'] + fwd['length']
            
            for product_len in range(min_product, min(max_product + 1, 
                                     len(self.template) - fwd['position'] + 1)):
                rev_end = fwd['position'] + product_len
                
                if rev_end > len(self.template):
                    continue
                
                for length in range(min_len, min(max_len + 1, rev_end)):
                    rev_start = rev_end - length
                    if rev_start <= fwd_end:
                        continue
                    
                    rev_seq = self._reverse_complement(
                        self.template[rev_start:rev_end]
                    )
                    if 'N' in rev_seq:
                        continue
                    
                    analyzer = PrimerAnalyzer(rev_seq)
                    gc = analyzer.gc_content()
                    tm = analyzer.melting_temperature()
                    
                    if min_gc <= gc <= max_gc and min_tm <= tm <= max_tm:
                        quality = analyzer.analyze()
                        if quality.score >= 60:
                            # Check Tm difference
                            tm_diff = abs(fwd['tm'] - tm)
                            if tm_diff <= 5:  # Tm difference should be < 5°C
                                pair_score = (fwd['score'] + quality.score) / 2
                                pair_score -= tm_diff * 2  # Penalize Tm difference
                                
                                candidates.append({
                                    'forward': {
                                        'sequence': fwd['sequence'],
                                        'position': fwd['position'],
                                        'tm': fwd['tm'],
                                        'gc': fwd['gc'],
                                        'score': fwd['score']
                                    },
                                    'reverse': {
                                        'sequence': rev_seq,
                                        'position': rev_start,
                                        'tm': tm,
                                        'gc': gc,
                                        'score': quality.score
                                    },
                                    'product_size': product_len,
                                    'tm_difference': round(tm_diff, 2),
                                    'pair_score': round(pair_score, 2)
                                })
        
        # Sort by pair score and return top results
        candidates.sort(key=lambda x: x['pair_score'], reverse=True)
        return candidates[:max_results]
    
    def design_sequencing_primers(self,
                                 spacing: int = 500,
                                 primer_length: Tuple[int, int] = (18, 22)) -> List[Dict]:
        """
        Design sequencing primers with regular spacing.
        
        Args:
            spacing: Distance between primers in bp
            primer_length: (min, max) primer length
        
        Returns:
            List of sequencing primers
        """
        primers = []
        position = 0
        primer_num = 1
        
        while position < len(self.template):
            # Try different primer lengths
            best_primer = None
            best_score = 0
            
            for length in range(primer_length[0], primer_length[1] + 1):
                if position + length > len(self.template):
                    break
                
                seq = self.template[position:position + length]
                if 'N' in seq:
                    continue
                
                analyzer = PrimerAnalyzer(seq)
                quality = analyzer.analyze()
                
                if quality.score > best_score and quality.is_valid:
                    best_score = quality.score
                    best_primer = {
                        'name': f'Seq_Primer_{primer_num}',
                        'sequence': seq,
                        'position': position,
                        'direction': 'forward',
                        'tm': quality.melting_temp,
                        'gc': quality.gc_content,
                        'score': quality.score
                    }
            
            if best_primer:
                primers.append(best_primer)
                primer_num += 1
            
            position += spacing
        
        return primers
