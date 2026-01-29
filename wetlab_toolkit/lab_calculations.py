"""
Lab Calculations Module

Common laboratory calculations for solution preparation, dilutions, and unit conversions.
"""

from dataclasses import dataclass
from typing import Dict, Optional, Tuple
import math


@dataclass
class Solution:
    """Represents a solution with concentration and volume."""
    name: str
    concentration: float
    concentration_unit: str
    volume: float
    volume_unit: str


class DilutionCalculator:
    """Calculator for C1V1 = C2V2 dilutions."""
    
    @staticmethod
    def calculate_volume(c1: float, c2: float, v2: float) -> float:
        """
        Calculate volume of stock needed (V1).
        
        Args:
            c1: Stock concentration
            c2: Final concentration
            v2: Final volume
        
        Returns:
            Volume of stock needed (V1)
        """
        if c1 <= 0:
            raise ValueError("Stock concentration must be positive")
        if c2 > c1:
            raise ValueError("Final concentration cannot exceed stock concentration")
        
        return (c2 * v2) / c1
    
    @staticmethod
    def calculate_final_concentration(c1: float, v1: float, v2: float) -> float:
        """
        Calculate final concentration (C2).
        
        Args:
            c1: Stock concentration
            v1: Volume of stock
            v2: Final volume
        
        Returns:
            Final concentration (C2)
        """
        if v2 <= 0:
            raise ValueError("Final volume must be positive")
        if v1 > v2:
            raise ValueError("Stock volume cannot exceed final volume")
        
        return (c1 * v1) / v2
    
    @staticmethod
    def serial_dilution(stock_conc: float, final_conc: float, 
                       dilution_factor: float, volume_per_tube: float) -> Dict:
        """
        Calculate serial dilution series.
        
        Args:
            stock_conc: Starting concentration
            final_conc: Target final concentration
            dilution_factor: Dilution factor per step (e.g., 2 for 1:2)
            volume_per_tube: Volume per dilution tube
        
        Returns:
            Dictionary with dilution series details
        """
        concentrations = [stock_conc]
        current = stock_conc
        
        while current > final_conc:
            current = current / dilution_factor
            concentrations.append(current)
        
        num_dilutions = len(concentrations) - 1
        transfer_volume = volume_per_tube / dilution_factor
        diluent_volume = volume_per_tube - transfer_volume
        
        return {
            'num_dilutions': num_dilutions,
            'concentrations': concentrations,
            'transfer_volume': round(transfer_volume, 2),
            'diluent_volume': round(diluent_volume, 2),
            'volume_per_tube': volume_per_tube,
            'dilution_factor': dilution_factor
        }
    
    @staticmethod
    def format_dilution(result: Dict) -> str:
        """Format dilution series for display."""
        lines = [
            "SERIAL DILUTION PROTOCOL",
            "="*50,
            f"Dilution factor: 1:{int(result['dilution_factor'])}",
            f"Volume per tube: {result['volume_per_tube']} µL",
            f"Transfer volume: {result['transfer_volume']} µL",
            f"Diluent volume: {result['diluent_volume']} µL",
            "",
            "DILUTION SERIES",
            "-"*30
        ]
        
        for i, conc in enumerate(result['concentrations']):
            if i == 0:
                lines.append(f"Tube 1 (Stock): {conc:.4g}")
            else:
                lines.append(f"Tube {i+1}: {conc:.4g}")
        
        return "\n".join(lines)


class MolarityCalculator:
    """Calculator for molarity and related concentrations."""
    
    @staticmethod
    def mass_to_prepare(molarity: float, volume_ml: float, 
                       molecular_weight: float) -> float:
        """
        Calculate mass needed to prepare molar solution.
        
        Args:
            molarity: Target molarity (M)
            volume_ml: Volume in mL
            molecular_weight: Molecular weight in g/mol
        
        Returns:
            Mass in grams
        """
        volume_L = volume_ml / 1000
        moles = molarity * volume_L
        mass = moles * molecular_weight
        return round(mass, 4)
    
    @staticmethod
    def molarity_from_mass(mass_g: float, volume_ml: float,
                          molecular_weight: float) -> float:
        """
        Calculate molarity from mass.
        
        Args:
            mass_g: Mass in grams
            volume_ml: Volume in mL
            molecular_weight: Molecular weight in g/mol
        
        Returns:
            Molarity (M)
        """
        volume_L = volume_ml / 1000
        moles = mass_g / molecular_weight
        return round(moles / volume_L, 6)
    
    @staticmethod
    def percent_to_molarity(percent: float, molecular_weight: float,
                           density: float = 1.0) -> float:
        """
        Convert percent w/v to molarity.
        
        Args:
            percent: Percent w/v
            molecular_weight: Molecular weight in g/mol
            density: Solution density in g/mL (default 1.0)
        
        Returns:
            Molarity (M)
        """
        # percent w/v = g per 100 mL
        mass_per_L = percent * 10 * density
        return round(mass_per_L / molecular_weight, 4)
    
    @staticmethod
    def molarity_to_percent(molarity: float, molecular_weight: float) -> float:
        """
        Convert molarity to percent w/v.
        
        Args:
            molarity: Molarity (M)
            molecular_weight: Molecular weight in g/mol
        
        Returns:
            Percent w/v
        """
        mass_per_L = molarity * molecular_weight
        return round(mass_per_L / 10, 2)


class BufferCalculator:
    """Calculator for buffer preparation."""
    
    # Common buffer pKa values
    BUFFER_PKA = {
        'phosphate': 7.20,
        'tris': 8.06,
        'hepes': 7.55,
        'mes': 6.15,
        'mops': 7.20,
        'taps': 8.40,
        'bicine': 8.35,
        'tricine': 8.05,
        'citrate': 4.76,
        'acetate': 4.76,
    }
    
    @staticmethod
    def henderson_hasselbalch(pH: float, pKa: float) -> float:
        """
        Calculate [A-]/[HA] ratio from Henderson-Hasselbalch equation.
        
        Args:
            pH: Desired pH
            pKa: pKa of buffer
        
        Returns:
            Ratio of [A-]/[HA]
        """
        return 10 ** (pH - pKa)
    
    def calculate_buffer(self, buffer_type: str, target_pH: float,
                        total_concentration_mM: float, volume_ml: float) -> Dict:
        """
        Calculate buffer component amounts.
        
        Args:
            buffer_type: Buffer name (e.g., 'tris', 'phosphate')
            target_pH: Target pH
            total_concentration_mM: Total buffer concentration in mM
            volume_ml: Final volume in mL
        
        Returns:
            Dictionary with buffer preparation details
        """
        pKa = self.BUFFER_PKA.get(buffer_type.lower())
        if not pKa:
            raise ValueError(f"Unknown buffer: {buffer_type}")
        
        # Calculate ratio
        ratio = self.henderson_hasselbalch(target_pH, pKa)
        
        # Calculate individual concentrations
        # [HA] + [A-] = total
        # [A-]/[HA] = ratio
        # [HA] = total / (1 + ratio)
        # [A-] = total * ratio / (1 + ratio)
        
        ha_conc = total_concentration_mM / (1 + ratio)
        a_conc = total_concentration_mM * ratio / (1 + ratio)
        
        # Check if pH is within buffering range
        buffering_range = (pKa - 1, pKa + 1)
        in_range = buffering_range[0] <= target_pH <= buffering_range[1]
        
        return {
            'buffer': buffer_type,
            'pKa': pKa,
            'target_pH': target_pH,
            'in_buffering_range': in_range,
            'buffering_range': buffering_range,
            'acid_form_mM': round(ha_conc, 2),
            'base_form_mM': round(a_conc, 2),
            'total_concentration_mM': total_concentration_mM,
            'volume_ml': volume_ml,
            'ratio': round(ratio, 2)
        }
    
    def format_buffer_recipe(self, result: Dict) -> str:
        """Format buffer recipe for display."""
        lines = [
            f"BUFFER PREPARATION: {result['buffer'].upper()}",
            "="*50,
            f"Target pH: {result['target_pH']}",
            f"Buffer pKa: {result['pKa']}",
            f"Buffering range: pH {result['buffering_range'][0]:.1f} - {result['buffering_range'][1]:.1f}",
            "",
        ]
        
        if not result['in_buffering_range']:
            lines.append("⚠️ WARNING: Target pH is outside optimal buffering range!")
            lines.append("")
        
        lines.extend([
            "COMPONENTS",
            "-"*30,
            f"Acid form: {result['acid_form_mM']} mM",
            f"Base form: {result['base_form_mM']} mM",
            f"Total: {result['total_concentration_mM']} mM",
            f"Volume: {result['volume_ml']} mL",
            "",
            "NOTES",
            "-"*30,
            "• Adjust pH with NaOH or HCl as needed",
            "• Check pH with calibrated pH meter",
            "• Buffer capacity is maximal within ±1 pH unit of pKa"
        ])
        
        return "\n".join(lines)


class UnitConverter:
    """Common unit conversions for molecular biology."""
    
    # DNA/RNA concentration conversions
    DNA_OD260 = 50  # µg/mL per OD260 for dsDNA
    RNA_OD260 = 40  # µg/mL per OD260 for ssRNA
    SSDNA_OD260 = 33  # µg/mL per OD260 for ssDNA
    
    @staticmethod
    def od260_to_concentration(od260: float, nucleic_acid: str = 'dsDNA') -> float:
        """
        Convert OD260 to concentration.
        
        Args:
            od260: Absorbance at 260nm
            nucleic_acid: 'dsDNA', 'ssDNA', or 'RNA'
        
        Returns:
            Concentration in µg/mL
        """
        factors = {'dsDNA': 50, 'ssDNA': 33, 'RNA': 40}
        factor = factors.get(nucleic_acid, 50)
        return round(od260 * factor, 2)
    
    @staticmethod
    def mass_to_moles(mass_ng: float, length_bp: int, 
                     is_double_stranded: bool = True) -> float:
        """
        Convert mass of DNA to moles.
        
        Args:
            mass_ng: Mass in nanograms
            length_bp: Length in base pairs
            is_double_stranded: Whether dsDNA
        
        Returns:
            Amount in picomoles
        """
        # Average MW per bp: 660 Da for dsDNA, 330 Da for ssDNA
        mw_per_bp = 660 if is_double_stranded else 330
        total_mw = length_bp * mw_per_bp
        
        # Convert ng to g, then to moles
        mass_g = mass_ng * 1e-9
        moles = mass_g / total_mw
        pmol = moles * 1e12
        
        return round(pmol, 4)
    
    @staticmethod
    def moles_to_mass(pmol: float, length_bp: int,
                     is_double_stranded: bool = True) -> float:
        """
        Convert moles of DNA to mass.
        
        Args:
            pmol: Amount in picomoles
            length_bp: Length in base pairs
            is_double_stranded: Whether dsDNA
        
        Returns:
            Mass in nanograms
        """
        mw_per_bp = 660 if is_double_stranded else 330
        total_mw = length_bp * mw_per_bp
        
        moles = pmol * 1e-12
        mass_g = moles * total_mw
        mass_ng = mass_g * 1e9
        
        return round(mass_ng, 2)
    
    @staticmethod
    def copy_number(mass_ng: float, length_bp: int,
                   is_double_stranded: bool = True) -> float:
        """
        Calculate DNA copy number.
        
        Args:
            mass_ng: Mass in nanograms
            length_bp: Length in base pairs
            is_double_stranded: Whether dsDNA
        
        Returns:
            Number of copies
        """
        AVOGADRO = 6.022e23
        mw_per_bp = 660 if is_double_stranded else 330
        total_mw = length_bp * mw_per_bp
        
        mass_g = mass_ng * 1e-9
        moles = mass_g / total_mw
        copies = moles * AVOGADRO
        
        return copies
    
    @staticmethod
    def temperature_conversion(temp: float, from_unit: str, to_unit: str) -> float:
        """
        Convert between temperature units.
        
        Args:
            temp: Temperature value
            from_unit: 'C', 'F', or 'K'
            to_unit: 'C', 'F', or 'K'
        
        Returns:
            Converted temperature
        """
        # Convert to Celsius first
        if from_unit == 'F':
            celsius = (temp - 32) * 5/9
        elif from_unit == 'K':
            celsius = temp - 273.15
        else:
            celsius = temp
        
        # Convert from Celsius to target
        if to_unit == 'F':
            return round(celsius * 9/5 + 32, 2)
        elif to_unit == 'K':
            return round(celsius + 273.15, 2)
        else:
            return round(celsius, 2)
    
    @staticmethod
    def volume_conversion(volume: float, from_unit: str, to_unit: str) -> float:
        """
        Convert between volume units.
        
        Args:
            volume: Volume value
            from_unit: 'L', 'mL', 'µL', 'nL'
            to_unit: 'L', 'mL', 'µL', 'nL'
        
        Returns:
            Converted volume
        """
        # Convert to liters first
        factors = {'L': 1, 'mL': 1e-3, 'µL': 1e-6, 'uL': 1e-6, 'nL': 1e-9}
        
        liters = volume * factors.get(from_unit, 1)
        result = liters / factors.get(to_unit, 1)
        
        return round(result, 6)
