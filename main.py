#!/usr/bin/env python3
"""
WetLab Toolkit - Interactive Command Line Interface

A comprehensive bioinformatics toolkit for wet lab researchers.
"""

from wetlab_toolkit import (
    PrimerAnalyzer, PrimerDesigner,
    PCRPlanner, PolymeraseType,
    RestrictionAnalyzer,
    GelSimulator, GelAnalyzer,
    ProteinAnalyzer,
    DilutionCalculator, MolarityCalculator, BufferCalculator, UnitConverter
)


def print_header():
    """Print application header."""
    print("""
╔══════════════════════════════════════════════════════════════╗
║                    🧬 WetLab Toolkit 🧪                       ║
║         Bioinformatics Tools for Wet Lab Research            ║
╚══════════════════════════════════════════════════════════════╝
""")


def print_menu():
    """Print main menu."""
    print("""
Choose a tool:

  [1] Primer Analysis        - Analyze PCR primers (Tm, GC%, quality)
  [2] Primer Design          - Design primers for a template
  [3] PCR Planning           - Master mix and cycling conditions
  [4] Restriction Analysis   - Find restriction sites
  [5] Gel Analysis           - Predict gel migration
  [6] Protein Analysis       - Calculate protein properties
  [7] Dilution Calculator    - C1V1 = C2V2 calculations
  [8] Buffer Calculator      - Prepare buffer solutions
  [9] Unit Converter         - DNA/RNA unit conversions
  [0] Exit

""")


def primer_analysis():
    """Run primer analysis tool."""
    print("\n=== PRIMER ANALYSIS ===\n")
    sequence = input("Enter primer sequence (5' to 3'): ").strip()
    
    if not sequence:
        print("No sequence entered.")
        return
    
    try:
        analyzer = PrimerAnalyzer(sequence)
        quality = analyzer.analyze()
        
        print(f"\n{'='*50}")
        print(f"Primer: 5'-{sequence}-3'")
        print(f"{'='*50}")
        print(f"Length: {quality.length} bp")
        print(f"GC Content: {quality.gc_content}%")
        print(f"Melting Temperature: {quality.melting_temp}°C")
        print(f"Quality Score: {quality.score}/100")
        print(f"Valid: {'✓ Yes' if quality.is_valid else '✗ No'}")
        
        print(f"\n3' End Analysis:")
        stability = analyzer.check_3prime_stability()
        print(f"  Sequence: ...{stability['sequence']}")
        print(f"  GC Clamp: {'Yes' if stability['has_gc_clamp'] else 'No'}")
        print(f"  Stable: {'Yes' if stability['is_stable'] else 'No'}")
        
        if quality.issues:
            print(f"\nIssues/Notes:")
            for issue in quality.issues:
                print(f"  • {issue}")
        
        # Check for dimers
        dimers = analyzer.find_dimers()
        if dimers:
            print(f"\nPotential self-dimers: {len(dimers)} found")
        
        # Check for hairpins
        hairpins = analyzer.find_hairpins()
        if hairpins:
            print(f"Potential hairpins: {len(hairpins)} found")
            
    except ValueError as e:
        print(f"Error: {e}")


def pcr_planning():
    """Run PCR planning tool."""
    print("\n=== PCR PLANNING ===\n")
    
    try:
        reactions = int(input("Number of reactions: "))
        volume = float(input("Reaction volume (µL) [25]: ") or "25")
        
        print("\nPolymerase options:")
        print("  1. Taq")
        print("  2. Phusion (high-fidelity)")
        print("  3. Q5 (high-fidelity)")
        poly_choice = input("Select polymerase [1]: ") or "1"
        
        poly_map = {'1': PolymeraseType.TAQ, '2': PolymeraseType.PHUSION, 
                    '3': PolymeraseType.Q5}
        polymerase = poly_map.get(poly_choice, PolymeraseType.TAQ)
        
        planner = PCRPlanner(reactions=reactions, final_volume=volume, 
                            polymerase=polymerase)
        
        print("\n" + planner.format_master_mix())
        
        # Cycling conditions
        print("\n--- CYCLING CONDITIONS ---")
        annealing = float(input("Annealing temperature (°C): "))
        product_size = int(input("Expected product size (bp): "))
        cycles = int(input("Number of cycles [30]: ") or "30")
        
        conditions = planner.cycling_conditions(annealing, product_size, cycles)
        print("\n" + conditions.format_protocol())
        print(f"\nEstimated run time: ~{conditions.estimate_run_time()} minutes")
        
    except ValueError as e:
        print(f"Error: {e}")


def restriction_analysis():
    """Run restriction analysis tool."""
    print("\n=== RESTRICTION ANALYSIS ===\n")
    
    sequence = input("Enter DNA sequence: ").strip()
    if not sequence:
        print("No sequence entered.")
        return
    
    try:
        analyzer = RestrictionAnalyzer(sequence)
        
        print(f"\nSequence length: {len(sequence)} bp")
        
        # Find all sites
        print("\n" + analyzer.restriction_map())
        
        # Unique cutters
        unique = analyzer.find_unique_cutters()
        if unique:
            print(f"\nUnique cutters ({len(unique)}): {', '.join(unique)}")
        
        # Simulate digest
        enzymes = input("\nEnzymes for digest (comma-separated, or Enter to skip): ").strip()
        if enzymes:
            enzyme_list = [e.strip() for e in enzymes.split(',')]
            fragments = analyzer.digest(enzyme_list)
            print(f"\nFragment sizes: {fragments} bp")
            
    except ValueError as e:
        print(f"Error: {e}")


def protein_analysis():
    """Run protein analysis tool."""
    print("\n=== PROTEIN ANALYSIS ===\n")
    
    sequence = input("Enter protein sequence (one-letter code): ").strip()
    if not sequence:
        print("No sequence entered.")
        return
    
    try:
        analyzer = ProteinAnalyzer(sequence)
        print("\n" + analyzer.format_report())
        
    except ValueError as e:
        print(f"Error: {e}")


def dilution_calculator():
    """Run dilution calculator."""
    print("\n=== DILUTION CALCULATOR ===\n")
    
    print("Options:")
    print("  1. Simple dilution (C1V1 = C2V2)")
    print("  2. Serial dilution")
    
    choice = input("\nSelect option [1]: ") or "1"
    
    try:
        if choice == "1":
            c1 = float(input("Stock concentration: "))
            c2 = float(input("Final concentration: "))
            v2 = float(input("Final volume: "))
            
            v1 = DilutionCalculator.calculate_volume(c1, c2, v2)
            diluent = v2 - v1
            
            print(f"\n{'='*40}")
            print(f"Take {v1:.2f} of stock")
            print(f"Add {diluent:.2f} of diluent")
            print(f"Total volume: {v2}")
            
        else:
            stock = float(input("Stock concentration: "))
            final = float(input("Lowest concentration needed: "))
            factor = float(input("Dilution factor (e.g., 2 for 1:2): "))
            volume = float(input("Volume per tube (µL): "))
            
            result = DilutionCalculator.serial_dilution(stock, final, factor, volume)
            print("\n" + DilutionCalculator.format_dilution(result))
            
    except ValueError as e:
        print(f"Error: {e}")


def buffer_calculator():
    """Run buffer calculator."""
    print("\n=== BUFFER CALCULATOR ===\n")
    
    print("Available buffers: phosphate, tris, hepes, mes, mops, taps, bicine, tricine")
    
    try:
        buffer_type = input("Buffer type: ").strip()
        target_ph = float(input("Target pH: "))
        concentration = float(input("Concentration (mM): "))
        volume = float(input("Volume (mL): "))
        
        calc = BufferCalculator()
        result = calc.calculate_buffer(buffer_type, target_ph, concentration, volume)
        print("\n" + calc.format_buffer_recipe(result))
        
    except ValueError as e:
        print(f"Error: {e}")


def unit_converter():
    """Run unit converter."""
    print("\n=== UNIT CONVERTER ===\n")
    
    print("Options:")
    print("  1. OD260 to concentration")
    print("  2. DNA mass to moles")
    print("  3. DNA copy number")
    
    choice = input("\nSelect option [1]: ") or "1"
    
    try:
        if choice == "1":
            od = float(input("OD260 reading: "))
            na_type = input("Type (dsDNA/ssDNA/RNA) [dsDNA]: ") or "dsDNA"
            
            conc = UnitConverter.od260_to_concentration(od, na_type)
            print(f"\nConcentration: {conc} µg/mL")
            
        elif choice == "2":
            mass = float(input("Mass (ng): "))
            length = int(input("Length (bp): "))
            ds = input("Double-stranded? (y/n) [y]: ").lower() != 'n'
            
            pmol = UnitConverter.mass_to_moles(mass, length, ds)
            print(f"\nAmount: {pmol} pmol")
            
        else:
            mass = float(input("Mass (ng): "))
            length = int(input("Length (bp): "))
            ds = input("Double-stranded? (y/n) [y]: ").lower() != 'n'
            
            copies = UnitConverter.copy_number(mass, length, ds)
            print(f"\nCopy number: {copies:.2e} copies")
            
    except ValueError as e:
        print(f"Error: {e}")


def gel_analysis():
    """Run gel analysis tool."""
    print("\n=== GEL ANALYSIS ===\n")
    
    try:
        gel_percent = float(input("Gel percentage [1.0]: ") or "1.0")
        simulator = GelSimulator(gel_percent=gel_percent)
        
        print("\nEnter fragment sizes (comma-separated, e.g., 500,1000,2000):")
        sizes_str = input("Fragment sizes: ").strip()
        
        if sizes_str:
            sizes = [int(s.strip()) for s in sizes_str.split(',')]
            
            samples = {'Sample': sizes}
            results = simulator.simulate_bands(samples, ladder='1kb')
            
            print(f"\n{'='*50}")
            print("PREDICTED GEL MIGRATION")
            print(f"{'='*50}")
            print(f"Gel: {gel_percent}% agarose")
            print(f"\n{'Lane':<10}{'Size (bp)':<12}{'Migration':<10}")
            print("-"*32)
            
            for name, bands in results.items():
                for band in bands:
                    print(f"{name:<10}{band.size:<12}{band.migration:.3f}")
            
            # Recommend optimal gel
            size_range = (min(sizes), max(sizes))
            optimal = simulator.optimal_gel_percent(size_range)
            print(f"\nOptimal gel for this size range: {optimal}%")
            
    except ValueError as e:
        print(f"Error: {e}")


def primer_design():
    """Run primer design tool."""
    print("\n=== PRIMER DESIGN ===\n")
    
    print("Enter template sequence (paste and press Enter twice when done):")
    lines = []
    while True:
        line = input()
        if line:
            lines.append(line)
        else:
            break
    
    template = ''.join(lines).replace(' ', '').replace('\n', '')
    
    if not template:
        print("No template entered.")
        return
    
    try:
        designer = PrimerDesigner(template)
        
        print(f"\nTemplate length: {len(template)} bp")
        print("Designing primers...\n")
        
        primers = designer.design_primers(max_results=3)
        
        if not primers:
            print("No suitable primer pairs found.")
            return
        
        for i, pair in enumerate(primers, 1):
            print(f"{'='*50}")
            print(f"PRIMER PAIR #{i} (Score: {pair['pair_score']})")
            print(f"{'='*50}")
            print(f"Forward: 5'-{pair['forward']['sequence']}-3'")
            print(f"         Position: {pair['forward']['position']}")
            print(f"         Tm: {pair['forward']['tm']}°C, GC: {pair['forward']['gc']}%")
            print(f"Reverse: 5'-{pair['reverse']['sequence']}-3'")
            print(f"         Position: {pair['reverse']['position']}")
            print(f"         Tm: {pair['reverse']['tm']}°C, GC: {pair['reverse']['gc']}%")
            print(f"Product size: {pair['product_size']} bp")
            print(f"Tm difference: {pair['tm_difference']}°C")
            print()
            
    except ValueError as e:
        print(f"Error: {e}")


def main():
    """Main application loop."""
    print_header()
    
    while True:
        print_menu()
        choice = input("Enter choice: ").strip()
        
        if choice == '0':
            print("\nGoodbye! Happy experimenting! 🧬\n")
            break
        elif choice == '1':
            primer_analysis()
        elif choice == '2':
            primer_design()
        elif choice == '3':
            pcr_planning()
        elif choice == '4':
            restriction_analysis()
        elif choice == '5':
            gel_analysis()
        elif choice == '6':
            protein_analysis()
        elif choice == '7':
            dilution_calculator()
        elif choice == '8':
            buffer_calculator()
        elif choice == '9':
            unit_converter()
        else:
            print("Invalid choice. Please try again.")
        
        input("\nPress Enter to continue...")


if __name__ == "__main__":
    main()
