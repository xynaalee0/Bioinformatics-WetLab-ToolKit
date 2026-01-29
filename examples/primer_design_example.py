"""
Primer Design and Analysis Example

This example demonstrates how to use the primer analysis tools.
"""

from wetlab_toolkit import PrimerAnalyzer, PrimerDesigner


def main():
    print("=" * 60)
    print("PRIMER ANALYSIS EXAMPLE")
    print("=" * 60)
    
    # Example primers
    primers = [
        "ATGCGATCGATCGATCGATCG",  # Good primer
        "AAAAAATTTTTGGGGGCCCCC",  # Poor composition
        "ATGC",  # Too short
    ]
    
    for primer in primers:
        print(f"\n--- Analyzing: {primer} ---")
        try:
            analyzer = PrimerAnalyzer(primer)
            quality = analyzer.analyze()
            
            print(f"Length: {quality.length} bp")
            print(f"GC Content: {quality.gc_content}%")
            print(f"Tm: {quality.melting_temp}°C")
            print(f"Score: {quality.score}/100")
            print(f"Valid: {'Yes' if quality.is_valid else 'No'}")
            
            if quality.issues:
                print("Issues:")
                for issue in quality.issues:
                    print(f"  - {issue}")
                    
        except ValueError as e:
            print(f"Error: {e}")
    
    # Primer design example
    print("\n" + "=" * 60)
    print("PRIMER DESIGN EXAMPLE")
    print("=" * 60)
    
    # Example template (GFP fragment)
    template = """
    ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTCAGCGTGTCCGGCGAGGGCGAGGGCGATGCCACCTACGGCAAGCTGACCCTGAAGTTCATCTGCACCACCGGCAAGCTGCCCGTGCCCTGGCCCACCCTCGTGACCACCCTGACCTACGGCGTGCAGTGCTTCAGCCGCTACCCCGACCACATGAAGCAGCACGACTTCTTCAAGTCCGCCATGCCCGAAGGCTACGTCCAGGAGCGCACCATCTTCTTCAAGGACGACGGCAACTACAAGACCCGCGCCGAGGTGAAGTTCGAGGGCGACACCCTGGTGAACCGCATCGAGCTGAAGGGCATCGACTTCAAGGAGGACGGCAACATCCTGGGGCACAAGCTGGAGTACAACTACAACAGCCACAACGTCTATATCATGGCCGACAAGCAGAAGAACGGCATCAAGGTGAACTTCAAGATCCGCCACAACATCGAGGACGGCAGCGTGCAGCTCGCCGACCACTACCAGCAGAACACCCCCATCGGCGACGGCCCCGTGCTGCTGCCCGACAACCACTACCTGAGCACCCAGTCCGCCCTGAGCAAAGACCCCAACGAGAAGCGCGATCACATGGTCCTGCTGGAGTTCGTGACCGCCGCCGGGATCACTCTCGGCATGGACGAGCTGTACAAGTAA
    """
    
    designer = PrimerDesigner(template)
    
    print(f"\nTemplate length: {len(template.replace(' ', '').replace(chr(10), ''))} bp")
    print("Designing primers for product size 200-400 bp...\n")
    
    primer_pairs = designer.design_primers(
        product_size=(200, 400),
        primer_length=(18, 24),
        max_results=3
    )
    
    for i, pair in enumerate(primer_pairs, 1):
        print(f"Primer Pair #{i} (Score: {pair['pair_score']})")
        print(f"  Forward: 5'-{pair['forward']['sequence']}-3'")
        print(f"           Tm: {pair['forward']['tm']}°C")
        print(f"  Reverse: 5'-{pair['reverse']['sequence']}-3'")
        print(f"           Tm: {pair['reverse']['tm']}°C")
        print(f"  Product: {pair['product_size']} bp")
        print()


if __name__ == "__main__":
    main()
