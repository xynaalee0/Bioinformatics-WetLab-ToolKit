"""
Restriction Enzyme Analysis Tools

This module provides tools for analyzing DNA sequences for restriction sites.
"""

from dataclasses import dataclass
from typing import Dict, List, Optional
import re


@dataclass
class RestrictionEnzyme:
    """Represents a restriction enzyme with its recognition sequence."""
    name: str
    recognition_seq: str
    cut_position: int  # Position relative to start of recognition sequence
    overhang: str  # '5', '3', or 'blunt'
    methylation_sensitivity: Optional[str] = None
    
    def pattern(self) -> str:
        """Get regex pattern for recognition sequence."""
        iupac = {'R': '[AG]', 'Y': '[CT]', 'M': '[AC]', 'K': '[GT]',
                 'S': '[GC]', 'W': '[AT]', 'H': '[ACT]', 'B': '[CGT]',
                 'V': '[ACG]', 'D': '[AGT]', 'N': '[ACGT]'}
        pattern = self.recognition_seq.upper()
        for code, regex in iupac.items():
            pattern = pattern.replace(code, regex)
        return pattern


# Common restriction enzymes database
ENZYME_DATABASE = {
    'EcoRI': RestrictionEnzyme('EcoRI', 'GAATTC', 1, '5'),
    'BamHI': RestrictionEnzyme('BamHI', 'GGATCC', 1, '5'),
    'HindIII': RestrictionEnzyme('HindIII', 'AAGCTT', 1, '5'),
    'XhoI': RestrictionEnzyme('XhoI', 'CTCGAG', 1, '5'),
    'SalI': RestrictionEnzyme('SalI', 'GTCGAC', 1, '5'),
    'NotI': RestrictionEnzyme('NotI', 'GCGGCCGC', 2, '5'),
    'XbaI': RestrictionEnzyme('XbaI', 'TCTAGA', 1, '5'),
    'SmaI': RestrictionEnzyme('SmaI', 'CCCGGG', 3, 'blunt'),
    'EcoRV': RestrictionEnzyme('EcoRV', 'GATATC', 3, 'blunt'),
    'PstI': RestrictionEnzyme('PstI', 'CTGCAG', 5, '3'),
    'KpnI': RestrictionEnzyme('KpnI', 'GGTACC', 5, '3'),
    'SacI': RestrictionEnzyme('SacI', 'GAGCTC', 5, '3'),
    'NcoI': RestrictionEnzyme('NcoI', 'CCATGG', 1, '5'),
    'NdeI': RestrictionEnzyme('NdeI', 'CATATG', 2, '5'),
    'BglII': RestrictionEnzyme('BglII', 'AGATCT', 1, '5'),
    'SphI': RestrictionEnzyme('SphI', 'GCATGC', 5, '3'),
    'ApaI': RestrictionEnzyme('ApaI', 'GGGCCC', 5, '3'),
    'ScaI': RestrictionEnzyme('ScaI', 'AGTACT', 3, 'blunt'),
    'HaeIII': RestrictionEnzyme('HaeIII', 'GGCC', 2, 'blunt'),
    'AluI': RestrictionEnzyme('AluI', 'AGCT', 2, 'blunt'),
}


@dataclass
class CutSite:
    """Represents a restriction enzyme cut site."""
    enzyme: str
    position: int
    sequence: str
    strand: str
    fragment_before: int
    fragment_after: int


class RestrictionAnalyzer:
    """Analyzes DNA sequences for restriction enzyme cut sites."""
    
    def __init__(self, sequence: str):
        """
        Initialize with DNA sequence.
        
        Args:
            sequence: DNA sequence to analyze
        """
        self.sequence = re.sub(r'\s+', '', sequence.upper())
        self._validate()
    
    def _validate(self):
        """Validate sequence."""
        invalid = set(self.sequence) - set('ATGCN')
        if invalid:
            raise ValueError(f"Invalid nucleotides: {invalid}")
    
    def _reverse_complement(self, seq: str) -> str:
        """Get reverse complement."""
        comp = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G', 'N': 'N'}
        return ''.join(comp[b] for b in reversed(seq))
    
    def find_sites(self, enzymes: Optional[List[str]] = None) -> Dict[str, List[CutSite]]:
        """
        Find restriction sites in the sequence.
        
        Args:
            enzymes: List of enzyme names. If None, searches all in database.
        
        Returns:
            Dictionary mapping enzyme names to list of cut sites
        """
        if enzymes is None:
            enzymes = list(ENZYME_DATABASE.keys())
        
        results = {}
        
        for enzyme_name in enzymes:
            enzyme = ENZYME_DATABASE.get(enzyme_name)
            if not enzyme:
                continue
            
            sites = []
            pattern = enzyme.pattern()
            
            # Search forward strand
            for match in re.finditer(pattern, self.sequence):
                pos = match.start()
                cut_pos = pos + enzyme.cut_position
                sites.append(CutSite(
                    enzyme=enzyme_name,
                    position=cut_pos,
                    sequence=match.group(),
                    strand='+',
                    fragment_before=cut_pos,
                    fragment_after=len(self.sequence) - cut_pos
                ))
            
            if sites:
                results[enzyme_name] = sites
        
        return results
    
    def find_unique_cutters(self) -> List[str]:
        """Find enzymes that cut exactly once."""
        all_sites = self.find_sites()
        return [name for name, sites in all_sites.items() if len(sites) == 1]
    
    def find_non_cutters(self) -> List[str]:
        """Find enzymes that don't cut the sequence."""
        all_sites = self.find_sites()
        return [name for name in ENZYME_DATABASE if name not in all_sites]
    
    def digest(self, enzymes: List[str]) -> List[int]:
        """
        Simulate restriction digest and return fragment sizes.
        
        Args:
            enzymes: List of enzymes to use for digest
        
        Returns:
            List of fragment sizes in bp
        """
        all_sites = self.find_sites(enzymes)
        
        # Collect all cut positions
        positions = set([0, len(self.sequence)])
        for sites in all_sites.values():
            for site in sites:
                positions.add(site.position)
        
        # Calculate fragment sizes
        positions = sorted(positions)
        fragments = [positions[i+1] - positions[i] for i in range(len(positions)-1)]
        
        return sorted(fragments, reverse=True)
    
    def compatible_ends(self, enzyme1: str, enzyme2: str) -> bool:
        """Check if two enzymes produce compatible sticky ends."""
        e1 = ENZYME_DATABASE.get(enzyme1)
        e2 = ENZYME_DATABASE.get(enzyme2)
        
        if not e1 or not e2:
            return False
        
        # Check if both produce same type of overhang
        if e1.overhang != e2.overhang:
            return False
        
        # For sticky ends, check if sequences are compatible
        if e1.overhang == 'blunt':
            return True
        
        # Get overhang sequences
        seq1 = e1.recognition_seq
        seq2 = e2.recognition_seq
        
        cut1 = e1.cut_position
        cut2 = e2.cut_position
        
        if e1.overhang == '5':
            oh1 = seq1[cut1:]
            oh2 = seq2[cut2:]
        else:
            oh1 = seq1[:cut1]
            oh2 = seq2[:cut2]
        
        return oh1 == oh2
    
    def restriction_map(self) -> str:
        """Generate a visual restriction map."""
        all_sites = self.find_sites()
        
        if not all_sites:
            return "No restriction sites found."
        
        lines = ["RESTRICTION MAP", "="*60, f"Sequence length: {len(self.sequence)} bp", ""]
        
        # Collect all sites
        all_cuts = []
        for enzyme, sites in all_sites.items():
            for site in sites:
                all_cuts.append((site.position, enzyme))
        all_cuts.sort()
        
        # Create map
        lines.append(f"{'Position':<12}{'Enzyme':<15}{'Site':<15}{'Fragments'}")
        lines.append("-"*60)
        
        for pos, enzyme in all_cuts:
            site_info = ENZYME_DATABASE[enzyme].recognition_seq
            lines.append(f"{pos:<12}{enzyme:<15}{site_info:<15}")
        
        lines.append("")
        lines.append("ENZYME SUMMARY")
        lines.append("-"*40)
        for enzyme, sites in sorted(all_sites.items()):
            positions = [str(s.position) for s in sites]
            lines.append(f"{enzyme}: {len(sites)} site(s) at {', '.join(positions)}")
        
        return "\n".join(lines)
