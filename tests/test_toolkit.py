"""
Tests for WetLab Toolkit

Run with: python -m pytest tests/test_toolkit.py
"""

import pytest
from wetlab_toolkit import (
    PrimerAnalyzer,
    PCRPlanner, PolymeraseType,
    RestrictionAnalyzer,
    GelSimulator,
    ProteinAnalyzer,
    DilutionCalculator, MolarityCalculator, UnitConverter
)


class TestPrimerAnalyzer:
    """Tests for PrimerAnalyzer class."""
    
    def test_gc_content(self):
        """Test GC content calculation."""
        analyzer = PrimerAnalyzer("ATGCATGC")
        assert analyzer.gc_content() == 50.0
        
        analyzer2 = PrimerAnalyzer("GGGGCCCC")
        assert analyzer2.gc_content() == 100.0
        
        analyzer3 = PrimerAnalyzer("AAAATTTT")
        assert analyzer3.gc_content() == 0.0
    
    def test_melting_temperature_basic(self):
        """Test basic Tm calculation."""
        analyzer = PrimerAnalyzer("ATGCGATCGATCGATCG")
        tm = analyzer.melting_temperature(method='basic')
        assert 40 < tm < 70  # Reasonable range
    
    def test_melting_temperature_nearest_neighbor(self):
        """Test nearest-neighbor Tm calculation."""
        analyzer = PrimerAnalyzer("ATGCGATCGATCGATCGATCG")
        tm = analyzer.melting_temperature(method='nearest_neighbor')
        assert 50 < tm < 70
    
    def test_invalid_sequence(self):
        """Test that invalid sequences raise errors."""
        with pytest.raises(ValueError):
            PrimerAnalyzer("ATGCXYZ")
    
    def test_quality_analysis(self):
        """Test comprehensive quality analysis."""
        analyzer = PrimerAnalyzer("ATGCGATCGATCGATCGATCG")
        quality = analyzer.analyze()
        
        assert quality.length == 21
        assert 0 <= quality.gc_content <= 100
        assert quality.score >= 0
        assert isinstance(quality.is_valid, bool)
    
    def test_3prime_stability(self):
        """Test 3' end stability check."""
        analyzer = PrimerAnalyzer("ATGCGATCGATCG")
        stability = analyzer.check_3prime_stability()
        
        assert 'sequence' in stability
        assert 'has_gc_clamp' in stability
        assert 'is_stable' in stability


class TestPCRPlanner:
    """Tests for PCRPlanner class."""
    
    def test_master_mix_calculation(self):
        """Test master mix calculation."""
        planner = PCRPlanner(reactions=5, final_volume=25)
        mm = planner.master_mix()
        
        assert mm['reactions'] == 5
        assert mm['final_volume'] == 25
        assert len(mm['reagents']) > 0
    
    def test_cycling_conditions(self):
        """Test cycling conditions calculation."""
        planner = PCRPlanner()
        conditions = planner.cycling_conditions(annealing_temp=55, product_size=500)
        
        assert conditions.cycles == 30
        assert conditions.annealing[0] == 55
        assert conditions.extension[1] > 0
    
    def test_annealing_optimization(self):
        """Test annealing temperature optimization."""
        planner = PCRPlanner()
        result = planner.optimize_annealing(60.0, 62.0)
        
        assert 'suggested_temp' in result
        assert 'gradient_range' in result
        assert result['avg_tm'] == 61.0


class TestRestrictionAnalyzer:
    """Tests for RestrictionAnalyzer class."""
    
    def test_find_ecori_site(self):
        """Test finding EcoRI site."""
        sequence = "ATGAATTCGCG"  # Contains GAATTC
        analyzer = RestrictionAnalyzer(sequence)
        sites = analyzer.find_sites(['EcoRI'])
        
        assert 'EcoRI' in sites
        assert len(sites['EcoRI']) == 1
    
    def test_find_multiple_sites(self):
        """Test finding multiple enzyme sites."""
        sequence = "GAATTCGCGGATCC"  # EcoRI and BamHI
        analyzer = RestrictionAnalyzer(sequence)
        sites = analyzer.find_sites(['EcoRI', 'BamHI'])
        
        assert 'EcoRI' in sites
        assert 'BamHI' in sites
    
    def test_digest_fragments(self):
        """Test restriction digest simulation."""
        sequence = "A" * 50 + "GAATTC" + "A" * 44  # 100 bp with EcoRI
        analyzer = RestrictionAnalyzer(sequence)
        fragments = analyzer.digest(['EcoRI'])
        
        assert sum(fragments) == 100
    
    def test_unique_cutters(self):
        """Test finding unique cutters."""
        sequence = "ATGAATTCGCGATGAATTC"  # Two EcoRI sites
        analyzer = RestrictionAnalyzer(sequence)
        unique = analyzer.find_unique_cutters()
        
        assert 'EcoRI' not in unique  # Has two sites


class TestGelSimulator:
    """Tests for GelSimulator class."""
    
    def test_migration_estimation(self):
        """Test migration distance estimation."""
        simulator = GelSimulator(gel_percent=1.0)
        
        small_migration = simulator.estimate_migration(500)
        large_migration = simulator.estimate_migration(5000)
        
        # Smaller fragments should migrate further
        assert small_migration > large_migration
    
    def test_optimal_gel_percentage(self):
        """Test gel percentage recommendation."""
        simulator = GelSimulator()
        
        # Large fragments need lower percentage
        large = simulator.optimal_gel_percent((3000, 10000))
        small = simulator.optimal_gel_percent((100, 500))
        
        assert large < small


class TestProteinAnalyzer:
    """Tests for ProteinAnalyzer class."""
    
    def test_molecular_weight(self):
        """Test molecular weight calculation."""
        # Simple dipeptide
        analyzer = ProteinAnalyzer("AA")  # Two alanines
        mw = analyzer.molecular_weight()
        
        # Should be approximately 2 * Ala - water
        assert 140 < mw < 180
    
    def test_isoelectric_point(self):
        """Test pI calculation."""
        analyzer = ProteinAnalyzer("ACDEFGHIKLMNPQRSTVWY")
        pi = analyzer.isoelectric_point()
        
        assert 4 < pi < 10  # Reasonable pI range
    
    def test_gravy(self):
        """Test GRAVY calculation."""
        # Hydrophobic sequence
        hydrophobic = ProteinAnalyzer("AAAVVVIII")
        assert hydrophobic.gravy() > 0
        
        # Hydrophilic sequence
        hydrophilic = ProteinAnalyzer("DDDEEEKKKR")
        assert hydrophilic.gravy() < 0
    
    def test_invalid_amino_acid(self):
        """Test that invalid amino acids raise errors."""
        with pytest.raises(ValueError):
            ProteinAnalyzer("ACDEFXYZ")


class TestLabCalculations:
    """Tests for lab calculation tools."""
    
    def test_dilution_calculator(self):
        """Test C1V1 = C2V2 calculation."""
        v1 = DilutionCalculator.calculate_volume(10, 1, 100)
        assert v1 == 10.0
    
    def test_serial_dilution(self):
        """Test serial dilution calculation."""
        result = DilutionCalculator.serial_dilution(
            stock_conc=100, final_conc=1, 
            dilution_factor=10, volume_per_tube=100
        )
        
        assert result['num_dilutions'] == 2
        assert len(result['concentrations']) == 3
    
    def test_molarity_from_mass(self):
        """Test molarity calculation."""
        # 180g glucose in 1000mL = 1M
        molarity = MolarityCalculator.molarity_from_mass(
            mass_g=180, volume_ml=1000, molecular_weight=180
        )
        assert abs(molarity - 1.0) < 0.01
    
    def test_od260_conversion(self):
        """Test OD260 to concentration conversion."""
        conc = UnitConverter.od260_to_concentration(1.0, 'dsDNA')
        assert conc == 50.0
    
    def test_dna_copy_number(self):
        """Test DNA copy number calculation."""
        copies = UnitConverter.copy_number(mass_ng=1.0, length_bp=1000)
        assert copies > 1e6  # Should be millions of copies


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
