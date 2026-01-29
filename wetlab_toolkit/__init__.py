"""
WetLab Toolkit - A comprehensive bioinformatics toolkit for wet lab researchers.

This package provides practical tools for everyday molecular biology
and biochemistry laboratory work.
"""

from .primer_tools import PrimerAnalyzer, PrimerDesigner
from .pcr_tools import PCRPlanner, PCRConditions, PolymeraseType
from .restriction import RestrictionAnalyzer, RestrictionEnzyme, ENZYME_DATABASE
from .gel_analysis import GelAnalyzer, GelSimulator
from .protein_analysis import ProteinAnalyzer, ProteinProperties, AMINO_ACIDS
from .lab_calculations import (
    DilutionCalculator,
    BufferCalculator,
    MolarityCalculator,
    UnitConverter
)

__version__ = "1.0.0"
__author__ = "WetLab Toolkit Team"

__all__ = [
    # Primer tools
    "PrimerAnalyzer",
    "PrimerDesigner",
    # PCR tools
    "PCRPlanner",
    "PCRConditions",
    "PolymeraseType",
    # Restriction enzyme tools
    "RestrictionAnalyzer",
    "RestrictionEnzyme",
    "ENZYME_DATABASE",
    # Gel analysis
    "GelAnalyzer",
    "GelSimulator",
    # Protein analysis
    "ProteinAnalyzer",
    "ProteinProperties",
    "AMINO_ACIDS",
    # Lab calculations
    "DilutionCalculator",
    "BufferCalculator",
    "MolarityCalculator",
    "UnitConverter",
]
