"""
PCR Planning Example

This example demonstrates how to plan PCR experiments.
"""

from wetlab_toolkit import PCRPlanner, PolymeraseType, PrimerAnalyzer


def main():
    print("=" * 60)
    print("PCR PLANNING EXAMPLE")
    print("=" * 60)
    
    # Example: Planning a PCR for 8 reactions
    print("\n--- Standard Taq PCR (8 reactions, 25 µL each) ---\n")
    
    planner = PCRPlanner(
        reactions=8,
        final_volume=25.0,
        polymerase=PolymeraseType.TAQ
    )
    
    # Print master mix
    print(planner.format_master_mix())
    
    # Example primers for calculating annealing temperature
    forward_primer = "ATGGTGAGCAAGGGCGAGGAG"
    reverse_primer = "TTACTTGTACAGCTCGTCCAT"
    
    fwd_analyzer = PrimerAnalyzer(forward_primer)
    rev_analyzer = PrimerAnalyzer(reverse_primer)
    
    fwd_tm = fwd_analyzer.melting_temperature()
    rev_tm = rev_analyzer.melting_temperature()
    
    print(f"\n--- Primer Analysis ---")
    print(f"Forward primer Tm: {fwd_tm}°C")
    print(f"Reverse primer Tm: {rev_tm}°C")
    
    # Get annealing temperature recommendation
    temp_rec = planner.optimize_annealing(fwd_tm, rev_tm)
    print(f"\nRecommended annealing temperature: {temp_rec['suggested_temp']}°C")
    print(f"Gradient range: {temp_rec['gradient_range'][0]}°C - {temp_rec['gradient_range'][1]}°C")
    
    # Get cycling conditions for 750 bp product
    product_size = 750
    conditions = planner.cycling_conditions(
        annealing_temp=temp_rec['suggested_temp'],
        product_size=product_size,
        cycles=30
    )
    
    print(f"\n--- Cycling Conditions (for {product_size} bp product) ---\n")
    print(conditions.format_protocol())
    print(f"\nEstimated run time: ~{conditions.estimate_run_time()} minutes")
    
    # High-fidelity PCR example
    print("\n" + "=" * 60)
    print("HIGH-FIDELITY PCR EXAMPLE (Phusion)")
    print("=" * 60)
    
    hifi_planner = PCRPlanner(
        reactions=4,
        final_volume=50.0,
        polymerase=PolymeraseType.PHUSION
    )
    
    print(hifi_planner.format_master_mix())
    
    # Phusion can use higher annealing temperatures
    hifi_conditions = hifi_planner.cycling_conditions(
        annealing_temp=65.0,  # Higher for Phusion
        product_size=2000,    # Larger product
        cycles=25             # Fewer cycles for HiFi
    )
    
    print(hifi_conditions.format_protocol())


if __name__ == "__main__":
    main()
