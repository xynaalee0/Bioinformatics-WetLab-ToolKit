"""
Protein Analysis Example

This example demonstrates protein sequence analysis.
"""

from wetlab_toolkit import ProteinAnalyzer


def main():
    print("=" * 60)
    print("PROTEIN ANALYSIS EXAMPLE")
    print("=" * 60)
    
    # Example: Green Fluorescent Protein (GFP) sequence
    gfp_sequence = """
    MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTL
    VTTLTYGVQCFSRYPDHMKQHDFFKSAMPEGYVQERTIFFKDDGNYKTRAEVKFEGDTLV
    NRIELKGIDFKEDGNILGHKLEYNYNSHNVYIMADKQKNGIKVNFKIRHNIEDGSVQLAD
    HYQQNTPIGDGPVLLPDNHYLSTQSALSKDPNEKRDHMVLLEFVTAAGITLGMDELYK
    """
    
    # Clean and analyze
    gfp = gfp_sequence.replace('\n', '').replace(' ', '')
    
    print(f"\nAnalyzing GFP ({len(gfp)} amino acids)\n")
    
    analyzer = ProteinAnalyzer(gfp)
    print(analyzer.format_report())
    
    # Additional analyses
    print("\n" + "=" * 60)
    print("ADDITIONAL ANALYSES")
    print("=" * 60)
    
    # Charge at different pH values
    print("\nNet charge at different pH values:")
    for pH in [4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0]:
        charge = analyzer.charge_at_pH(pH)
        print(f"  pH {pH}: {charge:+.2f}")
    
    # Secondary structure propensity
    print("\nSecondary structure propensity:")
    ss = analyzer.secondary_structure_propensity()
    for key, value in ss.items():
        print(f"  {key.replace('_', ' ').title()}: {value}%")
    
    # Example 2: Insulin B chain
    print("\n" + "=" * 60)
    print("INSULIN B CHAIN ANALYSIS")
    print("=" * 60)
    
    insulin_b = "FVNQHLCGSHLVEALYLVCGERGFFYTPKT"
    
    print(f"\nAnalyzing Insulin B chain ({len(insulin_b)} amino acids)\n")
    
    analyzer2 = ProteinAnalyzer(insulin_b)
    print(analyzer2.format_report())


if __name__ == "__main__":
    main()
