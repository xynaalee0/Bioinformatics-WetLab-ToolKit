"""
Gel Electrophoresis Analysis Tools

Tools for predicting and analyzing gel electrophoresis results.
"""

from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple
import math


@dataclass
class GelBand:
    """Represents a band on a gel."""
    size: int  # bp
    intensity: float  # 0-1
    sample_name: str
    migration: float  # relative migration distance


class GelSimulator:
    """Simulates gel electrophoresis results."""
    
    # Standard DNA ladders
    LADDERS = {
        '1kb': [10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 500],
        '100bp': [1000, 900, 800, 700, 600, 500, 400, 300, 200, 100],
        '1kb_plus': [12000, 11000, 10000, 9000, 8000, 7000, 6000, 5000, 4000, 
                    3000, 2000, 1500, 1000, 850, 650, 500, 400, 300, 200, 100],
    }
    
    def __init__(self, gel_percent: float = 1.0, gel_type: str = 'agarose'):
        """
        Initialize gel simulator.
        
        Args:
            gel_percent: Agarose/polyacrylamide percentage
            gel_type: 'agarose' or 'page'
        """
        self.gel_percent = gel_percent
        self.gel_type = gel_type
    
    def estimate_migration(self, size: int) -> float:
        """
        Estimate relative migration distance.
        
        Args:
            size: DNA fragment size in bp
        
        Returns:
            Relative migration (0-1)
        """
        # Ferguson plot approximation
        # log(mobility) is approximately linear with gel concentration
        if self.gel_type == 'agarose':
            # For agarose gels
            k = 0.5 + (self.gel_percent * 0.3)
        else:
            # For PAGE
            k = 0.3 + (self.gel_percent * 0.1)
        
        migration = 1.0 / (1.0 + (size / 1000) ** k)
        return min(1.0, max(0.05, migration))
    
    def optimal_gel_percent(self, size_range: Tuple[int, int]) -> float:
        """
        Recommend optimal gel percentage for size range.
        
        Args:
            size_range: (min_size, max_size) in bp
        
        Returns:
            Recommended gel percentage
        """
        min_size, max_size = size_range
        avg_size = (min_size + max_size) / 2
        
        if self.gel_type == 'agarose':
            if avg_size > 5000:
                return 0.5
            elif avg_size > 2000:
                return 0.8
            elif avg_size > 1000:
                return 1.0
            elif avg_size > 500:
                return 1.5
            elif avg_size > 200:
                return 2.0
            else:
                return 3.0
        else:  # PAGE
            if avg_size > 1000:
                return 4.0
            elif avg_size > 500:
                return 6.0
            elif avg_size > 200:
                return 8.0
            elif avg_size > 100:
                return 10.0
            else:
                return 15.0
    
    def simulate_bands(self, samples: Dict[str, List[int]], 
                       ladder: str = '1kb') -> Dict[str, List[GelBand]]:
        """
        Simulate gel bands for samples.
        
        Args:
            samples: Dictionary of sample_name -> list of fragment sizes
            ladder: Ladder type to use
        
        Returns:
            Dictionary of sample_name -> list of GelBand objects
        """
        results = {}
        
        # Add ladder
        if ladder in self.LADDERS:
            ladder_bands = []
            for size in self.LADDERS[ladder]:
                migration = self.estimate_migration(size)
                ladder_bands.append(GelBand(
                    size=size, intensity=0.8, 
                    sample_name='Ladder', migration=migration
                ))
            results['Ladder'] = ladder_bands
        
        # Process samples
        for name, sizes in samples.items():
            bands = []
            for size in sizes:
                migration = self.estimate_migration(size)
                bands.append(GelBand(
                    size=size, intensity=1.0,
                    sample_name=name, migration=migration
                ))
            results[name] = sorted(bands, key=lambda b: -b.size)
        
        return results
    
    def estimate_size(self, migration: float, ladder_data: List[Tuple[int, float]]) -> int:
        """
        Estimate fragment size from migration distance using ladder.
        
        Args:
            migration: Observed migration distance
            ladder_data: List of (size, migration) tuples from ladder
        
        Returns:
            Estimated size in bp
        """
        # Log-linear interpolation
        if not ladder_data:
            raise ValueError("Ladder data required")
        
        ladder_data = sorted(ladder_data, key=lambda x: x[1])
        
        # Find bracketing points
        for i in range(len(ladder_data) - 1):
            if ladder_data[i][1] <= migration <= ladder_data[i+1][1]:
                # Linear interpolation in log space
                m1, s1 = ladder_data[i][1], math.log(ladder_data[i][0])
                m2, s2 = ladder_data[i+1][1], math.log(ladder_data[i+1][0])
                
                log_size = s1 + (s2 - s1) * (migration - m1) / (m2 - m1)
                return int(round(math.exp(log_size)))
        
        # Extrapolate if outside range
        if migration < ladder_data[0][1]:
            return ladder_data[0][0]
        return ladder_data[-1][0]


class GelAnalyzer:
    """Analyzes gel electrophoresis results."""
    
    def __init__(self, ladder: str = '1kb'):
        """Initialize with ladder type."""
        self.ladder = ladder
        self.simulator = GelSimulator()
    
    def predict_fragments(self, sequence_length: int, 
                         cut_positions: List[int]) -> List[int]:
        """
        Predict fragment sizes from cut positions.
        
        Args:
            sequence_length: Total sequence length
            cut_positions: List of cut positions
        
        Returns:
            List of fragment sizes
        """
        if not cut_positions:
            return [sequence_length]
        
        positions = sorted([0] + cut_positions + [sequence_length])
        fragments = [positions[i+1] - positions[i] 
                    for i in range(len(positions)-1)]
        return sorted(fragments, reverse=True)
    
    def running_time(self, voltage: float, gel_length: float = 10.0,
                    buffer: str = 'TAE') -> Dict:
        """
        Calculate recommended running time.
        
        Args:
            voltage: Applied voltage in V
            gel_length: Gel length in cm
            buffer: Buffer type ('TAE' or 'TBE')
        
        Returns:
            Dictionary with running recommendations
        """
        # Voltage should be ~5-10 V/cm for agarose
        v_per_cm = voltage / gel_length
        
        if buffer == 'TAE':
            base_time = 45  # minutes
            efficiency = 1.0
        else:  # TBE
            base_time = 60
            efficiency = 1.2
        
        # Adjust for voltage
        time_factor = 5 / v_per_cm  # Normalized to 5 V/cm
        run_time = base_time * time_factor / efficiency
        
        warnings = []
        if v_per_cm > 10:
            warnings.append("High voltage may cause gel melting")
        if v_per_cm < 3:
            warnings.append("Low voltage will result in poor resolution")
        
        return {
            'recommended_time_min': round(run_time),
            'voltage_per_cm': round(v_per_cm, 1),
            'buffer': buffer,
            'warnings': warnings
        }
    
    def dye_position(self, gel_percent: float) -> Dict:
        """
        Estimate tracking dye migration equivalent size.
        
        Args:
            gel_percent: Gel percentage
        
        Returns:
            Dictionary with dye positions
        """
        # Approximate sizes where dyes migrate
        dyes = {
            'bromophenol_blue': {
                0.5: 7000, 0.8: 4000, 1.0: 3000,
                1.5: 1500, 2.0: 500, 3.0: 100
            },
            'xylene_cyanol': {
                0.5: 20000, 0.8: 12000, 1.0: 8000,
                1.5: 4000, 2.0: 2000, 3.0: 500
            }
        }
        
        result = {}
        for dye, sizes in dyes.items():
            # Find closest gel percentage
            closest = min(sizes.keys(), key=lambda x: abs(x - gel_percent))
            result[dye] = sizes[closest]
        
        return result
