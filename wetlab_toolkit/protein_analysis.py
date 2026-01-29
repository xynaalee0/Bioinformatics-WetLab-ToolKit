"""
Protein Analysis Tools

Tools for analyzing protein sequences and properties.
"""

from dataclasses import dataclass
from typing import Dict, List, Tuple
import math


# Amino acid properties
AMINO_ACIDS = {
    'A': {'name': 'Alanine', 'mw': 89.09, 'pKa': None, 'hydropathy': 1.8},
    'R': {'name': 'Arginine', 'mw': 174.20, 'pKa': 12.48, 'hydropathy': -4.5},
    'N': {'name': 'Asparagine', 'mw': 132.12, 'pKa': None, 'hydropathy': -3.5},
    'D': {'name': 'Aspartate', 'mw': 133.10, 'pKa': 3.90, 'hydropathy': -3.5},
    'C': {'name': 'Cysteine', 'mw': 121.15, 'pKa': 8.18, 'hydropathy': 2.5},
    'Q': {'name': 'Glutamine', 'mw': 146.15, 'pKa': None, 'hydropathy': -3.5},
    'E': {'name': 'Glutamate', 'mw': 147.13, 'pKa': 4.07, 'hydropathy': -3.5},
    'G': {'name': 'Glycine', 'mw': 75.07, 'pKa': None, 'hydropathy': -0.4},
    'H': {'name': 'Histidine', 'mw': 155.16, 'pKa': 6.04, 'hydropathy': -3.2},
    'I': {'name': 'Isoleucine', 'mw': 131.17, 'pKa': None, 'hydropathy': 4.5},
    'L': {'name': 'Leucine', 'mw': 131.17, 'pKa': None, 'hydropathy': 3.8},
    'K': {'name': 'Lysine', 'mw': 146.19, 'pKa': 10.54, 'hydropathy': -3.9},
    'M': {'name': 'Methionine', 'mw': 149.21, 'pKa': None, 'hydropathy': 1.9},
    'F': {'name': 'Phenylalanine', 'mw': 165.19, 'pKa': None, 'hydropathy': 2.8},
    'P': {'name': 'Proline', 'mw': 115.13, 'pKa': None, 'hydropathy': -1.6},
    'S': {'name': 'Serine', 'mw': 105.09, 'pKa': None, 'hydropathy': -0.8},
    'T': {'name': 'Threonine', 'mw': 119.12, 'pKa': None, 'hydropathy': -0.7},
    'W': {'name': 'Tryptophan', 'mw': 204.23, 'pKa': None, 'hydropathy': -0.9},
    'Y': {'name': 'Tyrosine', 'mw': 181.19, 'pKa': 10.46, 'hydropathy': -1.3},
    'V': {'name': 'Valine', 'mw': 117.15, 'pKa': None, 'hydropathy': 4.2},
}

WATER_MW = 18.015


@dataclass
class ProteinProperties:
    """Stores calculated protein properties."""
    sequence: str
    length: int
    molecular_weight: float
    theoretical_pi: float
    extinction_coeff_reduced: float
    extinction_coeff_oxidized: float
    instability_index: float
    gravy: float  # Grand average of hydropathy
    composition: Dict[str, int]


class ProteinAnalyzer:
    """Analyzes protein sequences for various properties."""
    
    # pKa values for N-terminus and C-terminus
    N_TERM_PKA = 9.69
    C_TERM_PKA = 2.34
    
    # Extinction coefficients at 280nm
    EXT_COEFF = {
        'Y': 1490,  # Tyrosine
        'W': 5500,  # Tryptophan
        'C': 125,   # Cystine (disulfide)
    }
    
    # Instability index weights (DIWV)
    INSTABILITY_WEIGHTS = {
        ('A', 'A'): 1.0, ('A', 'C'): 44.94, ('A', 'E'): 1.0,
        # ... simplified for brevity
    }
    
    def __init__(self, sequence: str):
        """
        Initialize with protein sequence.
        
        Args:
            sequence: Amino acid sequence (one-letter code)
        """
        self.sequence = sequence.upper().replace(' ', '')
        self._validate()
    
    def _validate(self):
        """Validate sequence."""
        invalid = set(self.sequence) - set(AMINO_ACIDS.keys())
        if invalid:
            raise ValueError(f"Invalid amino acids: {invalid}")
    
    def molecular_weight(self) -> float:
        """
        Calculate molecular weight.
        
        Returns:
            Molecular weight in Daltons
        """
        mw = sum(AMINO_ACIDS[aa]['mw'] for aa in self.sequence)
        # Subtract water for peptide bonds
        mw -= (len(self.sequence) - 1) * WATER_MW
        return round(mw, 2)
    
    def amino_acid_composition(self) -> Dict[str, Dict]:
        """
        Calculate amino acid composition.
        
        Returns:
            Dictionary with count and percentage for each amino acid
        """
        counts = {aa: 0 for aa in AMINO_ACIDS}
        for aa in self.sequence:
            counts[aa] += 1
        
        total = len(self.sequence)
        result = {}
        for aa, count in counts.items():
            if count > 0:
                result[aa] = {
                    'name': AMINO_ACIDS[aa]['name'],
                    'count': count,
                    'percent': round(count / total * 100, 2)
                }
        
        return result
    
    def isoelectric_point(self) -> float:
        """
        Calculate theoretical isoelectric point.
        
        Returns:
            Theoretical pI
        """
        # Count charged residues
        pos_pkas = []  # Positive at low pH
        neg_pkas = []  # Negative at high pH
        
        # N-terminus
        pos_pkas.append(self.N_TERM_PKA)
        
        # C-terminus
        neg_pkas.append(self.C_TERM_PKA)
        
        # Side chains
        for aa in self.sequence:
            pKa = AMINO_ACIDS[aa].get('pKa')
            if pKa:
                if aa in 'RKH':
                    pos_pkas.append(pKa)
                elif aa in 'DECY':
                    neg_pkas.append(pKa)
        
        # Binary search for pI
        low, high = 0.0, 14.0
        while high - low > 0.01:
            pH = (low + high) / 2
            charge = sum(1 / (1 + 10**(pH - pK)) for pK in pos_pkas)
            charge -= sum(1 / (1 + 10**(pK - pH)) for pK in neg_pkas)
            
            if charge > 0:
                low = pH
            else:
                high = pH
        
        return round((low + high) / 2, 2)
    
    def extinction_coefficient(self) -> Tuple[float, float]:
        """
        Calculate molar extinction coefficient at 280nm.
        
        Returns:
            Tuple of (reduced, oxidized) extinction coefficients
        """
        y_count = self.sequence.count('Y')
        w_count = self.sequence.count('W')
        c_count = self.sequence.count('C')
        
        # Reduced (no disulfides)
        reduced = (y_count * self.EXT_COEFF['Y'] + 
                  w_count * self.EXT_COEFF['W'])
        
        # Oxidized (all cysteines in disulfides)
        oxidized = reduced + (c_count // 2) * self.EXT_COEFF['C']
        
        return reduced, oxidized
    
    def gravy(self) -> float:
        """
        Calculate grand average of hydropathy (GRAVY).
        
        Returns:
            GRAVY score
        """
        total = sum(AMINO_ACIDS[aa]['hydropathy'] for aa in self.sequence)
        return round(total / len(self.sequence), 3)
    
    def instability_index(self) -> float:
        """
        Calculate instability index.
        
        A protein with II < 40 is considered stable.
        
        Returns:
            Instability index
        """
        # Simplified calculation
        dipeptide_count = 0
        instability_sum = 0.0
        
        for i in range(len(self.sequence) - 1):
            dipeptide = (self.sequence[i], self.sequence[i+1])
            weight = self.INSTABILITY_WEIGHTS.get(dipeptide, 1.0)
            instability_sum += weight
            dipeptide_count += 1
        
        if dipeptide_count == 0:
            return 0.0
        
        return round((10.0 / len(self.sequence)) * instability_sum, 2)
    
    def charge_at_pH(self, pH: float) -> float:
        """
        Calculate net charge at specific pH.
        
        Args:
            pH: pH value
        
        Returns:
            Net charge
        """
        charge = 0.0
        
        # N-terminus
        charge += 1 / (1 + 10**(pH - self.N_TERM_PKA))
        
        # C-terminus
        charge -= 1 / (1 + 10**(self.C_TERM_PKA - pH))
        
        # Side chains
        for aa in self.sequence:
            pKa = AMINO_ACIDS[aa].get('pKa')
            if pKa:
                if aa in 'RKH':
                    charge += 1 / (1 + 10**(pH - pKa))
                elif aa in 'DECY':
                    charge -= 1 / (1 + 10**(pKa - pH))
        
        return round(charge, 2)
    
    def secondary_structure_propensity(self) -> Dict[str, float]:
        """
        Estimate secondary structure propensities.
        
        Returns:
            Dictionary with helix, sheet, and coil propensities
        """
        # Chou-Fasman parameters (simplified)
        helix_formers = set('AELM')
        sheet_formers = set('VIY')
        helix_breakers = set('PG')
        sheet_breakers = set('PD')
        
        helix = sum(1 for aa in self.sequence if aa in helix_formers)
        sheet = sum(1 for aa in self.sequence if aa in sheet_formers)
        h_break = sum(1 for aa in self.sequence if aa in helix_breakers)
        s_break = sum(1 for aa in self.sequence if aa in sheet_breakers)
        
        total = len(self.sequence)
        
        return {
            'helix': round(helix / total * 100, 1),
            'sheet': round(sheet / total * 100, 1),
            'helix_breakers': round(h_break / total * 100, 1),
            'sheet_breakers': round(s_break / total * 100, 1)
        }
    
    def analyze(self) -> ProteinProperties:
        """
        Perform comprehensive protein analysis.
        
        Returns:
            ProteinProperties object
        """
        ext_red, ext_ox = self.extinction_coefficient()
        composition = {aa: self.sequence.count(aa) 
                      for aa in AMINO_ACIDS if aa in self.sequence}
        
        return ProteinProperties(
            sequence=self.sequence,
            length=len(self.sequence),
            molecular_weight=self.molecular_weight(),
            theoretical_pi=self.isoelectric_point(),
            extinction_coeff_reduced=ext_red,
            extinction_coeff_oxidized=ext_ox,
            instability_index=self.instability_index(),
            gravy=self.gravy(),
            composition=composition
        )
    
    def format_report(self) -> str:
        """Generate formatted analysis report."""
        props = self.analyze()
        ext_red, ext_ox = self.extinction_coefficient()
        
        lines = [
            "PROTEIN ANALYSIS REPORT",
            "="*50,
            f"Sequence Length: {props.length} amino acids",
            f"Molecular Weight: {props.molecular_weight:,.2f} Da",
            f"Theoretical pI: {props.theoretical_pi}",
            "",
            "EXTINCTION COEFFICIENT (280nm)",
            "-"*30,
            f"  Reduced: {ext_red} M⁻¹cm⁻¹",
            f"  Oxidized: {ext_ox} M⁻¹cm⁻¹",
            "",
            f"GRAVY: {props.gravy}",
            f"Instability Index: {props.instability_index}",
            f"  {'(Unstable)' if props.instability_index > 40 else '(Stable)'}",
            "",
            "AMINO ACID COMPOSITION",
            "-"*30
        ]
        
        comp = self.amino_acid_composition()
        for aa, data in sorted(comp.items(), key=lambda x: -x[1]['count']):
            lines.append(f"  {aa} ({data['name'][:3]}): {data['count']} ({data['percent']}%)")
        
        return "\n".join(lines)
