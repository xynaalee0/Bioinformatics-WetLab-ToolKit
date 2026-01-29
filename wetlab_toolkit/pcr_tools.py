"""
PCR Planning and Protocol Tools

This module provides tools for planning PCR experiments.
"""

from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple
from enum import Enum


class PolymeraseType(Enum):
    TAQ = "Taq"
    PHUSION = "Phusion"
    Q5 = "Q5"


@dataclass
class PCRConditions:
    """Stores PCR cycling conditions."""
    initial_denaturation: Tuple[float, int]
    denaturation: Tuple[float, int]
    annealing: Tuple[float, int]
    extension: Tuple[float, int]
    final_extension: Tuple[float, int]
    cycles: int = 30
    hold_temp: float = 4.0
    
    def format_protocol(self) -> str:
        """Format as human-readable protocol."""
        def fmt_time(s):
            return f"{s//60} min {s%60} sec" if s >= 60 else f"{s} sec"
        
        return f"""PCR CYCLING CONDITIONS
{'='*40}

1. Initial Denaturation: {self.initial_denaturation[0]}°C for {fmt_time(self.initial_denaturation[1])}

2. Cycling ({self.cycles} cycles):
   a. Denaturation: {self.denaturation[0]}°C for {fmt_time(self.denaturation[1])}
   b. Annealing: {self.annealing[0]}°C for {fmt_time(self.annealing[1])}
   c. Extension: {self.extension[0]}°C for {fmt_time(self.extension[1])}

3. Final Extension: {self.final_extension[0]}°C for {fmt_time(self.final_extension[1])}

4. Hold at {self.hold_temp}°C"""

    def estimate_run_time(self) -> int:
        """Estimate total PCR run time in minutes."""
        total = (self.initial_denaturation[1] + self.final_extension[1] +
                self.cycles * (self.denaturation[1] + self.annealing[1] + self.extension[1]))
        return round((total + (self.cycles * 3 + 3) * 10) / 60)


@dataclass
class ReagentVolume:
    """Stores reagent volume information."""
    name: str
    stock: str
    final: str
    vol_per_rxn: float
    vol_mm: float = 0.0


class PCRPlanner:
    """Plans PCR experiments including master mix and cycling conditions."""
    
    POLYMERASE_PARAMS = {
        PolymeraseType.TAQ: {'ext_temp': 72, 'ext_rate': 60, 'denat_temp': 95, 'hifi': False},
        PolymeraseType.PHUSION: {'ext_temp': 72, 'ext_rate': 30, 'denat_temp': 98, 'hifi': True},
        PolymeraseType.Q5: {'ext_temp': 72, 'ext_rate': 30, 'denat_temp': 98, 'hifi': True},
    }
    
    def __init__(self, reactions: int = 1, final_volume: float = 25.0,
                 polymerase: PolymeraseType = PolymeraseType.TAQ):
        self.reactions = reactions
        self.final_volume = final_volume
        self.polymerase = polymerase
    
    def master_mix(self) -> Dict:
        """Calculate master mix recipe."""
        extra = self.reactions * 0.1
        total = self.reactions + extra
        
        reagents = [
            ReagentVolume("Nuclease-free Water", "-", "-", self.final_volume * 0.6, 0),
            ReagentVolume("PCR Buffer", "10X", "1X", self.final_volume / 10, 0),
            ReagentVolume("dNTPs", "10 mM", "200 µM", 0.5, 0),
            ReagentVolume("Forward Primer", "10 µM", "0.5 µM", self.final_volume / 20, 0),
            ReagentVolume("Reverse Primer", "10 µM", "0.5 µM", self.final_volume / 20, 0),
            ReagentVolume("MgCl2", "25 mM", "1.5 mM", 1.5, 0),
            ReagentVolume(f"{self.polymerase.value} Polymerase", "5 U/µL", "1.25 U", 0.25, 0),
        ]
        
        for r in reagents:
            r.vol_mm = r.vol_per_rxn * total
        
        # Adjust water
        used = sum(r.vol_per_rxn for r in reagents[1:])
        reagents[0].vol_per_rxn = self.final_volume - used - 1  # -1 for template
        reagents[0].vol_mm = reagents[0].vol_per_rxn * total
        
        return {'reagents': reagents, 'reactions': self.reactions, 'extra': extra,
                'final_volume': self.final_volume}
    
    def format_master_mix(self) -> str:
        """Format master mix as readable string."""
        mm = self.master_mix()
        lines = [f"PCR MASTER MIX ({mm['reactions']} reactions + {mm['extra']:.1f} extra)",
                 "="*60,
                 f"{'Reagent':<25}{'Stock':<10}{'Final':<10}{'Per Rxn':<10}{'MM (µL)':<10}",
                 "-"*60]
        for r in mm['reagents']:
            lines.append(f"{r.name:<25}{r.stock:<10}{r.final:<10}{r.vol_per_rxn:<10.2f}{r.vol_mm:<10.2f}")
        lines.append(f"\n* Add 1 µL template DNA per reaction separately")
        return "\n".join(lines)
    
    def cycling_conditions(self, annealing_temp: float, product_size: int,
                          cycles: int = 30) -> PCRConditions:
        """Calculate optimal cycling conditions."""
        p = self.POLYMERASE_PARAMS.get(self.polymerase, self.POLYMERASE_PARAMS[PolymeraseType.TAQ])
        ext_time = max(30, int(product_size / 1000 * p['ext_rate'])) if p['hifi'] else max(30, int(product_size / p['ext_rate']))
        
        return PCRConditions(
            initial_denaturation=(p['denat_temp'], 180 if p['hifi'] else 120),
            denaturation=(p['denat_temp'], 30),
            annealing=(annealing_temp, 30),
            extension=(p['ext_temp'], ext_time),
            final_extension=(p['ext_temp'], 300),
            cycles=cycles
        )
    
    def optimize_annealing(self, tm1: float, tm2: float) -> Dict:
        """Suggest optimal annealing temperature."""
        avg = (tm1 + tm2) / 2
        p = self.POLYMERASE_PARAMS.get(self.polymerase, self.POLYMERASE_PARAMS[PolymeraseType.TAQ])
        suggested = avg + 3 if p['hifi'] else avg - 5
        return {'avg_tm': avg, 'suggested_temp': round(suggested, 1),
                'gradient_range': (suggested - 5, suggested + 5)}
