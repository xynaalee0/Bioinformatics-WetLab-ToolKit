# 🧬 WetLab Toolkit

A comprehensive Python bioinformatics toolkit designed for wet lab researchers. This project provides practical tools for everyday molecular biology and biochemistry laboratory work.

## Features

### 🔬 Molecular Biology Tools
- **Primer Design & Analysis** - Calculate Tm, GC content, validate primers
- **PCR Planning** - Master mix calculations, cycling parameters
- **Restriction Enzyme Analysis** - Find cut sites in DNA sequences
- **Gel Electrophoresis Prediction** - Predict band migration patterns

### 🧪 Protein Analysis
- **Molecular Weight Calculator** - Calculate protein MW from sequence
- **Isoelectric Point (pI)** - Estimate protein pI
- **Amino Acid Composition** - Analyze protein composition

### ⚗️ Lab Calculations
- **Solution Preparation** - Buffer and reagent calculations
- **Dilution Calculator** - C1V1 = C2V2 calculations
- **Unit Conversions** - Common molecular biology conversions

## Installation

```bash
# Clone the repository
cd BioPython

# Create virtual environment (recommended)
python -m venv venv
venv\Scripts\activate  # Windows

# Install dependencies
pip install -r requirements.txt
```

## Quick Start

```python
from wetlab_toolkit import PrimerAnalyzer, PCRPlanner, RestrictionAnalyzer

# Analyze a primer
primer = PrimerAnalyzer("ATGCGATCGATCGATCG")
print(f"Tm: {primer.melting_temperature()}°C")
print(f"GC Content: {primer.gc_content()}%")

# Plan PCR reactions
pcr = PCRPlanner(reactions=10, final_volume=25)
print(pcr.master_mix())

# Find restriction sites
re_analyzer = RestrictionAnalyzer("ATGAATTCGCGGATCCATG")
print(re_analyzer.find_sites(["EcoRI", "BamHI"]))
```

## Project Structure

```
BioPython/
├── wetlab_toolkit/
│   ├── __init__.py
│   ├── primer_tools.py      # Primer design and analysis
│   ├── pcr_tools.py         # PCR planning utilities
│   ├── restriction.py       # Restriction enzyme analysis
│   ├── gel_analysis.py      # Gel electrophoresis tools
│   ├── protein_analysis.py  # Protein calculations
│   └── lab_calculations.py  # General lab calculations
├── examples/
│   ├── primer_design_example.py
│   ├── pcr_planning_example.py
│   └── protein_analysis_example.py
├── tests/
│   └── test_toolkit.py
├── main.py                  # Interactive CLI
├── requirements.txt
└── README.md
```

## Usage Examples

See the `examples/` directory for detailed usage examples.

## Dependencies

- Python 3.8+
- Biopython
- NumPy
- Rich (for CLI display)

## License

MIT License

## Contributing

Contributions are welcome! Please feel free to submit a Pull Request.
