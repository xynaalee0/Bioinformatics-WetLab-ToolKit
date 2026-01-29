"""
WetLab Toolkit - Streamlit Web Application

A beautiful web interface for bioinformatics tools.
"""

import streamlit as st
import plotly.graph_objects as go
import plotly.express as px
from wetlab_toolkit import (
    PrimerAnalyzer, PrimerDesigner,
    PCRPlanner, PolymeraseType, PCRConditions,
    RestrictionAnalyzer, ENZYME_DATABASE,
    GelSimulator, GelAnalyzer,
    ProteinAnalyzer, AMINO_ACIDS,
    DilutionCalculator, MolarityCalculator, BufferCalculator, UnitConverter
)

# Page configuration
st.set_page_config(
    page_title="🧬 WetLab Toolkit",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded"
)

# Custom CSS for better styling
st.markdown("""
<style>
    .main-header {
        font-size: 2.5rem;
        font-weight: 700;
        background: linear-gradient(90deg, #667eea 0%, #764ba2 100%);
        -webkit-background-clip: text;
        -webkit-text-fill-color: transparent;
        text-align: center;
        padding: 1rem 0;
    }
    .tool-header {
        font-size: 1.5rem;
        color: #667eea;
        border-bottom: 2px solid #667eea;
        padding-bottom: 0.5rem;
        margin-bottom: 1rem;
    }
    .metric-card {
        background: linear-gradient(135deg, #667eea 0%, #764ba2 100%);
        padding: 1rem;
        border-radius: 10px;
        color: white;
    }
    .stMetric {
        background-color: #f0f2f6;
        padding: 1rem;
        border-radius: 10px;
    }
    .success-box {
        background-color: #d4edda;
        border: 1px solid #c3e6cb;
        padding: 1rem;
        border-radius: 5px;
        color: #155724;
    }
    .warning-box {
        background-color: #fff3cd;
        border: 1px solid #ffeeba;
        padding: 1rem;
        border-radius: 5px;
        color: #856404;
    }
</style>
""", unsafe_allow_html=True)


def main():
    # Sidebar navigation
    st.sidebar.markdown("# 🧬 WetLab Toolkit")
    st.sidebar.markdown("---")
    
    tool = st.sidebar.radio(
        "Select Tool",
        [
            "🏠 Home",
            "🔬 Primer Analysis",
            "🧪 PCR Planning",
            "✂️ Restriction Analysis",
            "📊 Gel Electrophoresis",
            "🧫 Protein Analysis",
            "💧 Dilution Calculator",
            "⚗️ Buffer Calculator",
            "🔄 Unit Converter"
        ]
    )
    
    st.sidebar.markdown("---")
    st.sidebar.markdown("### About")
    st.sidebar.info(
        "A comprehensive bioinformatics toolkit for wet lab researchers. "
        "Built with Python and Streamlit."
    )
    
    # Route to appropriate tool
    if tool == "🏠 Home":
        show_home()
    elif tool == "🔬 Primer Analysis":
        show_primer_analysis()
    elif tool == "🧪 PCR Planning":
        show_pcr_planning()
    elif tool == "✂️ Restriction Analysis":
        show_restriction_analysis()
    elif tool == "📊 Gel Electrophoresis":
        show_gel_analysis()
    elif tool == "🧫 Protein Analysis":
        show_protein_analysis()
    elif tool == "💧 Dilution Calculator":
        show_dilution_calculator()
    elif tool == "⚗️ Buffer Calculator":
        show_buffer_calculator()
    elif tool == "🔄 Unit Converter":
        show_unit_converter()


def show_home():
    """Display home page."""
    st.markdown('<h1 class="main-header">🧬 WetLab Toolkit</h1>', unsafe_allow_html=True)
    st.markdown("<h3 style='text-align: center; color: #666;'>Bioinformatics Tools for Wet Lab Research</h3>", unsafe_allow_html=True)
    
    st.markdown("---")
    
    # Feature cards
    col1, col2, col3 = st.columns(3)
    
    with col1:
        st.markdown("### 🔬 Molecular Biology")
        st.markdown("""
        - **Primer Analysis** - Tm, GC%, quality assessment
        - **Primer Design** - Design optimal primers
        - **PCR Planning** - Master mix & cycling conditions
        - **Restriction Analysis** - Find cut sites
        """)
    
    with col2:
        st.markdown("### 🧫 Protein Tools")
        st.markdown("""
        - **Molecular Weight** - Calculate protein MW
        - **Isoelectric Point** - Theoretical pI
        - **Extinction Coefficient** - At 280nm
        - **Amino Acid Composition** - Detailed breakdown
        """)
    
    with col3:
        st.markdown("### ⚗️ Lab Calculations")
        st.markdown("""
        - **Dilution Calculator** - C1V1 = C2V2
        - **Serial Dilutions** - Full series planning
        - **Buffer Preparation** - pH calculations
        - **Unit Conversions** - DNA/RNA units
        """)
    
    st.markdown("---")
    
    # Quick start
    st.markdown("### 🚀 Quick Start")
    st.markdown("Select a tool from the sidebar to get started!")
    
    # Sample analysis
    with st.expander("📌 Try a Quick Demo - Primer Analysis"):
        demo_primer = "ATGCGATCGATCGATCGATCG"
        st.code(demo_primer, language="text")
        if st.button("Analyze This Primer"):
            analyzer = PrimerAnalyzer(demo_primer)
            quality = analyzer.analyze()
            
            col1, col2, col3, col4 = st.columns(4)
            col1.metric("Length", f"{quality.length} bp")
            col2.metric("GC Content", f"{quality.gc_content}%")
            col3.metric("Tm", f"{quality.melting_temp}°C")
            col4.metric("Quality Score", f"{quality.score}/100")


def show_primer_analysis():
    """Primer analysis tool."""
    st.markdown('<h2 class="tool-header">🔬 Primer Analysis</h2>', unsafe_allow_html=True)
    
    # Input
    sequence = st.text_input(
        "Enter primer sequence (5' to 3')",
        placeholder="e.g., ATGCGATCGATCGATCG",
        help="Enter a DNA primer sequence using A, T, G, C nucleotides"
    )
    
    col1, col2 = st.columns(2)
    with col1:
        na_conc = st.slider("Na+ concentration (mM)", 10, 200, 50)
    with col2:
        primer_conc = st.slider("Primer concentration (nM)", 50, 1000, 250)
    
    if sequence:
        try:
            analyzer = PrimerAnalyzer(sequence)
            quality = analyzer.analyze()
            
            # Metrics row
            st.markdown("### Results")
            col1, col2, col3, col4 = st.columns(4)
            
            col1.metric("Length", f"{quality.length} bp", 
                       delta="✓ Good" if 18 <= quality.length <= 25 else "⚠️ Check")
            col2.metric("GC Content", f"{quality.gc_content}%",
                       delta="✓ Good" if 40 <= quality.gc_content <= 60 else "⚠️ Check")
            col3.metric("Melting Temp", f"{quality.melting_temp}°C",
                       delta="✓ Good" if 55 <= quality.melting_temp <= 65 else "⚠️ Check")
            col4.metric("Quality Score", f"{quality.score}/100",
                       delta="✓ Valid" if quality.is_valid else "✗ Issues")
            
            # Detailed analysis
            col1, col2 = st.columns(2)
            
            with col1:
                st.markdown("#### 3' End Stability")
                stability = analyzer.check_3prime_stability()
                st.write(f"**Sequence:** ...{stability['sequence']}")
                st.write(f"**GC Clamp:** {'✅ Yes' if stability['has_gc_clamp'] else '❌ No'}")
                st.write(f"**Stable:** {'✅ Yes' if stability['is_stable'] else '❌ No'}")
                
                # Different Tm methods
                st.markdown("#### Tm by Different Methods")
                tm_basic = analyzer.melting_temperature(method='basic')
                tm_salt = analyzer.melting_temperature(method='salt_adjusted', na_conc=na_conc)
                tm_nn = analyzer.melting_temperature(method='nearest_neighbor', 
                                                    na_conc=na_conc, primer_conc=primer_conc)
                
                tm_df = {
                    'Method': ['Basic (Wallace)', 'Salt-adjusted', 'Nearest-neighbor'],
                    'Tm (°C)': [tm_basic, tm_salt, tm_nn]
                }
                st.dataframe(tm_df, hide_index=True)
            
            with col2:
                st.markdown("#### Issues & Recommendations")
                if quality.issues:
                    for issue in quality.issues:
                        if "No issues" in issue:
                            st.success(issue)
                        else:
                            st.warning(issue)
                
                # Secondary structures
                hairpins = analyzer.find_hairpins()
                dimers = analyzer.find_dimers()
                
                if hairpins:
                    st.info(f"🔄 {len(hairpins)} potential hairpin structures detected")
                if dimers:
                    st.info(f"🔗 {len(dimers)} potential self-dimer structures detected")
            
            # Sequence visualization
            st.markdown("#### Sequence Composition")
            comp = {'A': sequence.count('A'), 'T': sequence.count('T'),
                   'G': sequence.count('G'), 'C': sequence.count('C')}
            
            fig = px.pie(values=list(comp.values()), names=list(comp.keys()),
                        color_discrete_sequence=['#FF6B6B', '#4ECDC4', '#45B7D1', '#96CEB4'],
                        title='Nucleotide Composition')
            fig.update_layout(height=300)
            st.plotly_chart(fig, use_container_width=True)
            
        except ValueError as e:
            st.error(f"Error: {e}")


def show_pcr_planning():
    """PCR planning tool."""
    st.markdown('<h2 class="tool-header">🧪 PCR Planning</h2>', unsafe_allow_html=True)
    
    col1, col2 = st.columns(2)
    
    with col1:
        st.markdown("### Reaction Setup")
        reactions = st.number_input("Number of reactions", 1, 96, 8)
        final_volume = st.selectbox("Reaction volume (µL)", [20, 25, 50, 100], index=1)
        
        polymerase = st.selectbox(
            "Polymerase",
            ["Taq", "Phusion (High-Fidelity)", "Q5 (High-Fidelity)"]
        )
        
        poly_map = {
            "Taq": PolymeraseType.TAQ,
            "Phusion (High-Fidelity)": PolymeraseType.PHUSION,
            "Q5 (High-Fidelity)": PolymeraseType.Q5
        }
    
    with col2:
        st.markdown("### Cycling Parameters")
        annealing_temp = st.slider("Annealing temperature (°C)", 45.0, 72.0, 55.0, 0.5)
        product_size = st.number_input("Expected product size (bp)", 100, 10000, 500)
        cycles = st.slider("Number of cycles", 20, 40, 30)
    
    if st.button("Generate Protocol", type="primary"):
        planner = PCRPlanner(
            reactions=reactions,
            final_volume=final_volume,
            polymerase=poly_map[polymerase]
        )
        
        # Master mix
        st.markdown("### 📋 Master Mix Recipe")
        mm = planner.master_mix()
        
        mm_data = []
        for r in mm['reagents']:
            mm_data.append({
                'Reagent': r.name,
                'Stock': r.stock,
                'Final': r.final,
                'Per Rxn (µL)': round(r.vol_per_rxn, 2),
                'Master Mix (µL)': round(r.vol_mm, 2)
            })
        
        st.dataframe(mm_data, hide_index=True, use_container_width=True)
        st.info(f"📌 Add 1 µL template DNA per reaction separately")
        
        # Cycling conditions
        st.markdown("### 🔄 Cycling Conditions")
        conditions = planner.cycling_conditions(annealing_temp, product_size, cycles)
        
        col1, col2 = st.columns(2)
        
        with col1:
            st.markdown(f"""
            | Step | Temperature | Time |
            |------|------------|------|
            | Initial Denaturation | {conditions.initial_denaturation[0]}°C | {conditions.initial_denaturation[1]//60} min |
            | **Cycling ({cycles}x)** | | |
            | → Denaturation | {conditions.denaturation[0]}°C | {conditions.denaturation[1]} sec |
            | → Annealing | {conditions.annealing[0]}°C | {conditions.annealing[1]} sec |
            | → Extension | {conditions.extension[0]}°C | {conditions.extension[1]} sec |
            | Final Extension | {conditions.final_extension[0]}°C | {conditions.final_extension[1]//60} min |
            | Hold | {conditions.hold_temp}°C | ∞ |
            """)
        
        with col2:
            st.metric("Estimated Run Time", f"~{conditions.estimate_run_time()} min")
            
            # Visual timeline
            steps = ['Init', 'Denature', 'Anneal', 'Extend', 'Final', 'Hold']
            temps = [conditions.initial_denaturation[0], conditions.denaturation[0],
                    conditions.annealing[0], conditions.extension[0],
                    conditions.final_extension[0], conditions.hold_temp]
            
            fig = go.Figure(data=go.Scatter(x=steps, y=temps, mode='lines+markers',
                                           line=dict(color='#667eea', width=3),
                                           marker=dict(size=12)))
            fig.update_layout(title='Temperature Profile', 
                            xaxis_title='Step', yaxis_title='Temperature (°C)',
                            height=300)
            st.plotly_chart(fig, use_container_width=True)


def show_restriction_analysis():
    """Restriction enzyme analysis tool."""
    st.markdown('<h2 class="tool-header">✂️ Restriction Enzyme Analysis</h2>', unsafe_allow_html=True)
    
    sequence = st.text_area(
        "Enter DNA sequence",
        height=150,
        placeholder="Paste your DNA sequence here...",
        help="Enter a DNA sequence to find restriction sites"
    )
    
    # Enzyme selection
    available_enzymes = list(ENZYME_DATABASE.keys())
    selected_enzymes = st.multiselect(
        "Select enzymes to search",
        available_enzymes,
        default=['EcoRI', 'BamHI', 'HindIII', 'XhoI']
    )
    
    if sequence and selected_enzymes:
        # Clean sequence
        clean_seq = ''.join(c for c in sequence.upper() if c in 'ATGCN')
        
        try:
            analyzer = RestrictionAnalyzer(clean_seq)
            
            st.markdown(f"### Sequence: {len(clean_seq)} bp")
            
            # Find sites
            sites = analyzer.find_sites(selected_enzymes)
            
            if sites:
                st.markdown("### 🎯 Restriction Sites Found")
                
                # Summary table
                summary_data = []
                for enzyme, cuts in sites.items():
                    enz_info = ENZYME_DATABASE[enzyme]
                    positions = [str(c.position) for c in cuts]
                    summary_data.append({
                        'Enzyme': enzyme,
                        'Recognition': enz_info.recognition_seq,
                        'Overhang': enz_info.overhang,
                        'Sites': len(cuts),
                        'Positions': ', '.join(positions)
                    })
                
                st.dataframe(summary_data, hide_index=True, use_container_width=True)
                
                # Restriction map visualization
                st.markdown("### 📍 Restriction Map")
                
                fig = go.Figure()
                
                # Draw sequence line
                fig.add_trace(go.Scatter(
                    x=[0, len(clean_seq)], y=[0, 0],
                    mode='lines', line=dict(color='#333', width=4),
                    showlegend=False
                ))
                
                # Add cut sites
                colors = px.colors.qualitative.Set1
                for i, (enzyme, cuts) in enumerate(sites.items()):
                    for cut in cuts:
                        fig.add_trace(go.Scatter(
                            x=[cut.position], y=[0],
                            mode='markers+text',
                            marker=dict(size=15, color=colors[i % len(colors)], symbol='triangle-down'),
                            text=[enzyme], textposition='top center',
                            name=enzyme, showlegend=False
                        ))
                
                fig.update_layout(
                    height=200,
                    xaxis_title='Position (bp)',
                    yaxis=dict(visible=False, range=[-0.5, 1]),
                    margin=dict(l=20, r=20, t=30, b=40)
                )
                st.plotly_chart(fig, use_container_width=True)
                
                # Digest simulation
                st.markdown("### 🧬 Digest Simulation")
                if st.button("Simulate Digest"):
                    fragments = analyzer.digest(selected_enzymes)
                    
                    col1, col2 = st.columns(2)
                    with col1:
                        st.write(f"**Number of fragments:** {len(fragments)}")
                        st.write(f"**Fragment sizes (bp):** {fragments}")
                    
                    with col2:
                        fig = px.bar(x=list(range(1, len(fragments)+1)), y=fragments,
                                    labels={'x': 'Fragment', 'y': 'Size (bp)'},
                                    title='Fragment Sizes')
                        fig.update_layout(height=300)
                        st.plotly_chart(fig, use_container_width=True)
            else:
                st.info("No restriction sites found for the selected enzymes.")
                
            # Unique cutters
            unique = analyzer.find_unique_cutters()
            if unique:
                st.markdown(f"### 🎯 Unique Cutters: {', '.join(unique)}")
                
        except ValueError as e:
            st.error(f"Error: {e}")


def show_gel_analysis():
    """Gel electrophoresis analysis tool."""
    st.markdown('<h2 class="tool-header">📊 Gel Electrophoresis</h2>', unsafe_allow_html=True)
    
    col1, col2 = st.columns(2)
    
    with col1:
        gel_percent = st.slider("Gel percentage (%)", 0.5, 3.0, 1.0, 0.1)
        gel_type = st.selectbox("Gel type", ["agarose", "PAGE"])
        ladder = st.selectbox("DNA Ladder", ["1kb", "100bp", "1kb_plus"])
    
    with col2:
        fragments_input = st.text_input(
            "Fragment sizes (bp, comma-separated)",
            placeholder="e.g., 500, 1000, 2000, 3500",
            value="500, 1000, 2000, 3500"
        )
    
    if fragments_input:
        try:
            fragments = [int(f.strip()) for f in fragments_input.split(',')]
            
            simulator = GelSimulator(gel_percent=gel_percent, gel_type=gel_type)
            samples = {'Sample': fragments}
            results = simulator.simulate_bands(samples, ladder=ladder)
            
            # Gel visualization
            st.markdown("### 🧬 Predicted Gel Migration")
            
            fig = go.Figure()
            
            # Create lanes
            lanes = list(results.keys())
            
            for i, (lane_name, bands) in enumerate(results.items()):
                for band in bands:
                    # Draw band as rectangle
                    y_pos = 1 - band.migration  # Invert so small fragments are at bottom
                    
                    fig.add_trace(go.Scatter(
                        x=[i - 0.3, i + 0.3, i + 0.3, i - 0.3, i - 0.3],
                        y=[y_pos - 0.01, y_pos - 0.01, y_pos + 0.01, y_pos + 0.01, y_pos - 0.01],
                        fill='toself',
                        fillcolor='#333' if lane_name == 'Ladder' else '#667eea',
                        line=dict(width=0),
                        mode='lines',
                        name=f'{band.size} bp',
                        showlegend=False,
                        hovertemplate=f'{lane_name}: {band.size} bp<extra></extra>'
                    ))
                    
                    # Add size labels for ladder
                    if lane_name == 'Ladder':
                        fig.add_annotation(
                            x=i - 0.5, y=y_pos,
                            text=f'{band.size}', showarrow=False,
                            font=dict(size=10)
                        )
            
            fig.update_layout(
                title=f'{gel_percent}% {gel_type.title()} Gel',
                xaxis=dict(
                    tickmode='array',
                    tickvals=list(range(len(lanes))),
                    ticktext=lanes,
                    title='Lane'
                ),
                yaxis=dict(visible=False, range=[0, 1.1]),
                height=500,
                plot_bgcolor='white',
                shapes=[
                    # Wells at top
                    dict(type='rect', x0=-0.5, x1=len(lanes)-0.5, y0=0.98, y1=1.02,
                         fillcolor='#ddd', line=dict(width=0))
                ]
            )
            
            st.plotly_chart(fig, use_container_width=True)
            
            # Recommendations
            col1, col2 = st.columns(2)
            with col1:
                size_range = (min(fragments), max(fragments))
                optimal = simulator.optimal_gel_percent(size_range)
                st.metric("Optimal Gel %", f"{optimal}%")
            
            with col2:
                analyzer = GelAnalyzer()
                run_info = analyzer.running_time(voltage=100, gel_length=10)
                st.metric("Suggested Run Time", f"~{run_info['recommended_time_min']} min")
                if run_info['warnings']:
                    for w in run_info['warnings']:
                        st.warning(w)
                        
        except ValueError as e:
            st.error(f"Error parsing fragment sizes: {e}")


def show_protein_analysis():
    """Protein analysis tool."""
    st.markdown('<h2 class="tool-header">🧫 Protein Analysis</h2>', unsafe_allow_html=True)
    
    sequence = st.text_area(
        "Enter protein sequence (one-letter code)",
        height=150,
        placeholder="e.g., MSKGEELFTGVVPILVELD...",
        help="Enter amino acid sequence using standard one-letter codes"
    )
    
    if sequence:
        # Clean sequence
        clean_seq = ''.join(c for c in sequence.upper() if c in AMINO_ACIDS)
        
        if not clean_seq:
            st.error("No valid amino acids found in sequence")
            return
        
        try:
            analyzer = ProteinAnalyzer(clean_seq)
            props = analyzer.analyze()
            
            # Main metrics
            st.markdown("### 📊 Protein Properties")
            col1, col2, col3, col4 = st.columns(4)
            
            col1.metric("Length", f"{props.length} aa")
            col2.metric("Molecular Weight", f"{props.molecular_weight:,.1f} Da")
            col3.metric("Theoretical pI", f"{props.theoretical_pi}")
            col4.metric("GRAVY", f"{props.gravy}")
            
            # Additional properties
            col1, col2 = st.columns(2)
            
            with col1:
                st.markdown("#### Extinction Coefficient (280 nm)")
                ext_red, ext_ox = analyzer.extinction_coefficient()
                st.write(f"**Reduced:** {ext_red:,} M⁻¹cm⁻¹")
                st.write(f"**Oxidized:** {ext_ox:,} M⁻¹cm⁻¹")
                
                st.markdown("#### Stability")
                ii = props.instability_index
                st.write(f"**Instability Index:** {ii}")
                if ii > 40:
                    st.warning("Protein may be unstable (II > 40)")
                else:
                    st.success("Protein predicted to be stable (II < 40)")
            
            with col2:
                st.markdown("#### Charge vs pH")
                ph_values = [4, 5, 6, 7, 8, 9, 10]
                charges = [analyzer.charge_at_pH(ph) for ph in ph_values]
                
                fig = go.Figure(data=go.Scatter(
                    x=ph_values, y=charges,
                    mode='lines+markers',
                    line=dict(color='#667eea', width=3)
                ))
                fig.add_hline(y=0, line_dash="dash", line_color="gray")
                fig.add_vline(x=props.theoretical_pi, line_dash="dash", 
                             line_color="red", annotation_text=f"pI={props.theoretical_pi}")
                fig.update_layout(
                    xaxis_title='pH', yaxis_title='Net Charge',
                    height=300, margin=dict(l=0, r=0, t=30, b=0)
                )
                st.plotly_chart(fig, use_container_width=True)
            
            # Amino acid composition
            st.markdown("#### Amino Acid Composition")
            comp = analyzer.amino_acid_composition()
            
            # Sort by count
            sorted_comp = sorted(comp.items(), key=lambda x: -x[1]['count'])
            
            aa_names = [f"{aa} ({data['name'][:3]})" for aa, data in sorted_comp]
            aa_counts = [data['count'] for _, data in sorted_comp]
            aa_percents = [data['percent'] for _, data in sorted_comp]
            
            fig = px.bar(x=aa_names, y=aa_counts,
                        labels={'x': 'Amino Acid', 'y': 'Count'},
                        color=aa_percents,
                        color_continuous_scale='Viridis',
                        title='Amino Acid Distribution')
            fig.update_layout(height=400)
            st.plotly_chart(fig, use_container_width=True)
            
        except ValueError as e:
            st.error(f"Error: {e}")


def show_dilution_calculator():
    """Dilution calculator tool."""
    st.markdown('<h2 class="tool-header">💧 Dilution Calculator</h2>', unsafe_allow_html=True)
    
    calc_type = st.radio("Calculation type", ["Simple Dilution (C1V1=C2V2)", "Serial Dilution"])
    
    if calc_type == "Simple Dilution (C1V1=C2V2)":
        st.markdown("### Calculate: C₁V₁ = C₂V₂")
        
        col1, col2, col3 = st.columns(3)
        
        with col1:
            c1 = st.number_input("C₁ (Stock concentration)", min_value=0.0, value=10.0)
        with col2:
            c2 = st.number_input("C₂ (Final concentration)", min_value=0.0, value=1.0)
        with col3:
            v2 = st.number_input("V₂ (Final volume)", min_value=0.0, value=100.0)
        
        unit = st.selectbox("Unit", ["mM", "µM", "nM", "M", "mg/mL", "µg/mL"])
        vol_unit = st.selectbox("Volume unit", ["µL", "mL", "L"])
        
        if st.button("Calculate", type="primary"):
            try:
                v1 = DilutionCalculator.calculate_volume(c1, c2, v2)
                diluent = v2 - v1
                
                st.markdown("### Result")
                col1, col2, col3 = st.columns(3)
                col1.metric("Stock Volume (V₁)", f"{v1:.2f} {vol_unit}")
                col2.metric("Diluent Volume", f"{diluent:.2f} {vol_unit}")
                col3.metric("Final Volume (V₂)", f"{v2:.2f} {vol_unit}")
                
                st.success(f"Take **{v1:.2f} {vol_unit}** of stock ({c1} {unit}) and add **{diluent:.2f} {vol_unit}** of diluent")
                
            except ValueError as e:
                st.error(f"Error: {e}")
    
    else:  # Serial dilution
        st.markdown("### Serial Dilution Planning")
        
        col1, col2 = st.columns(2)
        with col1:
            stock_conc = st.number_input("Starting concentration", min_value=0.0, value=100.0)
            final_conc = st.number_input("Target lowest concentration", min_value=0.0, value=0.1)
        with col2:
            dilution_factor = st.selectbox("Dilution factor", [2, 3, 5, 10], index=3)
            volume_per_tube = st.number_input("Volume per tube (µL)", min_value=10, value=100)
        
        if st.button("Plan Series", type="primary"):
            try:
                result = DilutionCalculator.serial_dilution(
                    stock_conc, final_conc, dilution_factor, volume_per_tube
                )
                
                st.markdown("### Serial Dilution Protocol")
                
                col1, col2, col3 = st.columns(3)
                col1.metric("Number of dilutions", result['num_dilutions'])
                col2.metric("Transfer volume", f"{result['transfer_volume']:.1f} µL")
                col3.metric("Diluent per tube", f"{result['diluent_volume']:.1f} µL")
                
                # Concentration series
                st.markdown("### Concentration Series")
                series_data = [{"Tube": i+1, "Concentration": f"{c:.4g}"} 
                              for i, c in enumerate(result['concentrations'])]
                st.dataframe(series_data, hide_index=True)
                
                # Visual representation
                fig = px.line(x=list(range(1, len(result['concentrations'])+1)),
                             y=result['concentrations'],
                             log_y=True,
                             labels={'x': 'Tube Number', 'y': 'Concentration'},
                             title='Dilution Series (log scale)')
                fig.update_traces(mode='lines+markers')
                st.plotly_chart(fig, use_container_width=True)
                
            except ValueError as e:
                st.error(f"Error: {e}")


def show_buffer_calculator():
    """Buffer calculator tool."""
    st.markdown('<h2 class="tool-header">⚗️ Buffer Calculator</h2>', unsafe_allow_html=True)
    
    calc = BufferCalculator()
    
    col1, col2 = st.columns(2)
    
    with col1:
        buffer_type = st.selectbox(
            "Buffer type",
            list(calc.BUFFER_PKA.keys()),
            format_func=str.title
        )
        target_ph = st.slider("Target pH", 3.0, 11.0, 7.0, 0.1)
    
    with col2:
        concentration = st.number_input("Total concentration (mM)", 10, 500, 50)
        volume = st.number_input("Final volume (mL)", 10, 5000, 100)
    
    if st.button("Calculate Buffer", type="primary"):
        try:
            result = calc.calculate_buffer(buffer_type, target_ph, concentration, volume)
            
            st.markdown("### Buffer Recipe")
            
            # pKa info
            pka = result['pKa']
            in_range = result['in_buffering_range']
            
            if not in_range:
                st.warning(f"⚠️ Target pH ({target_ph}) is outside the optimal buffering range "
                          f"(pH {result['buffering_range'][0]:.1f} - {result['buffering_range'][1]:.1f})")
            else:
                st.success(f"✓ Target pH is within optimal buffering range")
            
            # Results
            col1, col2, col3 = st.columns(3)
            col1.metric("Buffer pKa", f"{pka}")
            col2.metric("Acid Form", f"{result['acid_form_mM']:.2f} mM")
            col3.metric("Base Form", f"{result['base_form_mM']:.2f} mM")
            
            # Henderson-Hasselbalch visualization
            st.markdown("### Buffer Capacity Curve")
            
            ph_range = [pka + x for x in [-2, -1.5, -1, -0.5, 0, 0.5, 1, 1.5, 2]]
            capacity = [1 / (1 + 10**(abs(ph - pka))) for ph in ph_range]
            
            fig = go.Figure()
            fig.add_trace(go.Scatter(x=ph_range, y=capacity, mode='lines+markers',
                                    line=dict(color='#667eea', width=3)))
            fig.add_vline(x=target_ph, line_dash="dash", line_color="red",
                         annotation_text=f"Target pH = {target_ph}")
            fig.add_vline(x=pka, line_dash="dot", line_color="gray",
                         annotation_text=f"pKa = {pka}")
            fig.update_layout(
                xaxis_title='pH', yaxis_title='Relative Buffer Capacity',
                height=300
            )
            st.plotly_chart(fig, use_container_width=True)
            
            st.info("""
            **Instructions:**
            1. Prepare the acid and base forms in the calculated amounts
            2. Mix and bring to the target volume with water
            3. Adjust pH with NaOH or HCl as needed
            4. Verify pH with a calibrated pH meter
            """)
            
        except ValueError as e:
            st.error(f"Error: {e}")


def show_unit_converter():
    """Unit converter tool."""
    st.markdown('<h2 class="tool-header">🔄 Unit Converter</h2>', unsafe_allow_html=True)
    
    conversion_type = st.selectbox(
        "Conversion type",
        ["OD260 to Concentration", "DNA Mass ↔ Moles", "DNA Copy Number",
         "Molarity Calculations", "Temperature Conversion"]
    )
    
    if conversion_type == "OD260 to Concentration":
        st.markdown("### OD260 to Concentration")
        
        col1, col2 = st.columns(2)
        with col1:
            od260 = st.number_input("OD260 reading", min_value=0.0, value=1.0, step=0.01)
        with col2:
            na_type = st.selectbox("Nucleic acid type", ["dsDNA", "ssDNA", "RNA"])
        
        if st.button("Convert"):
            conc = UnitConverter.od260_to_concentration(od260, na_type)
            st.metric("Concentration", f"{conc} µg/mL")
            
            # 260/280 ratio calculator
            st.markdown("---")
            od280 = st.number_input("OD280 reading (optional)", min_value=0.0, value=0.0, step=0.01)
            if od280 > 0:
                ratio = od260 / od280
                st.metric("A260/A280 Ratio", f"{ratio:.2f}")
                if na_type in ["dsDNA", "ssDNA"]:
                    if 1.8 <= ratio <= 2.0:
                        st.success("✓ Pure DNA (expected: ~1.8)")
                    else:
                        st.warning("⚠️ Possible contamination")
                else:
                    if 1.9 <= ratio <= 2.1:
                        st.success("✓ Pure RNA (expected: ~2.0)")
                    else:
                        st.warning("⚠️ Possible contamination")
    
    elif conversion_type == "DNA Mass ↔ Moles":
        st.markdown("### DNA Mass ↔ Moles Conversion")
        
        direction = st.radio("Convert", ["Mass to Moles", "Moles to Mass"])
        
        col1, col2 = st.columns(2)
        with col1:
            length_bp = st.number_input("DNA length (bp)", min_value=1, value=1000)
            is_ds = st.checkbox("Double-stranded", value=True)
        
        if direction == "Mass to Moles":
            with col2:
                mass_ng = st.number_input("Mass (ng)", min_value=0.0, value=100.0)
            
            if st.button("Convert"):
                pmol = UnitConverter.mass_to_moles(mass_ng, length_bp, is_ds)
                st.metric("Amount", f"{pmol:.4f} pmol")
                st.write(f"= {pmol * 1000:.4f} fmol")
        else:
            with col2:
                pmol = st.number_input("Amount (pmol)", min_value=0.0, value=1.0)
            
            if st.button("Convert"):
                mass = UnitConverter.moles_to_mass(pmol, length_bp, is_ds)
                st.metric("Mass", f"{mass:.2f} ng")
    
    elif conversion_type == "DNA Copy Number":
        st.markdown("### DNA Copy Number Calculator")
        
        col1, col2 = st.columns(2)
        with col1:
            mass_ng = st.number_input("Mass (ng)", min_value=0.0, value=1.0)
        with col2:
            length_bp = st.number_input("DNA length (bp)", min_value=1, value=1000)
        
        is_ds = st.checkbox("Double-stranded", value=True)
        
        if st.button("Calculate"):
            copies = UnitConverter.copy_number(mass_ng, length_bp, is_ds)
            st.metric("Copy Number", f"{copies:.2e}")
            st.write(f"= {copies:,.0f} copies")
    
    elif conversion_type == "Molarity Calculations":
        st.markdown("### Molarity Calculations")
        
        calc_type = st.radio("Calculate", ["Mass to prepare", "Molarity from mass"])
        
        if calc_type == "Mass to prepare":
            col1, col2, col3 = st.columns(3)
            with col1:
                molarity = st.number_input("Target molarity (M)", min_value=0.0, value=0.1, format="%.4f")
            with col2:
                volume_ml = st.number_input("Volume (mL)", min_value=1, value=100)
            with col3:
                mw = st.number_input("Molecular weight (g/mol)", min_value=1.0, value=342.3)
            
            if st.button("Calculate"):
                mass = MolarityCalculator.mass_to_prepare(molarity, volume_ml, mw)
                st.metric("Mass needed", f"{mass:.4f} g")
                if mass < 1:
                    st.write(f"= {mass * 1000:.2f} mg")
        else:
            col1, col2, col3 = st.columns(3)
            with col1:
                mass_g = st.number_input("Mass (g)", min_value=0.0, value=1.0, format="%.4f")
            with col2:
                volume_ml = st.number_input("Volume (mL)", min_value=1, value=100)
            with col3:
                mw = st.number_input("Molecular weight (g/mol)", min_value=1.0, value=342.3)
            
            if st.button("Calculate"):
                molarity = MolarityCalculator.molarity_from_mass(mass_g, volume_ml, mw)
                st.metric("Molarity", f"{molarity:.6f} M")
                st.write(f"= {molarity * 1000:.4f} mM")
    
    elif conversion_type == "Temperature Conversion":
        st.markdown("### Temperature Conversion")
        
        col1, col2 = st.columns(2)
        with col1:
            temp = st.number_input("Temperature", value=37.0)
            from_unit = st.selectbox("From", ["°C", "°F", "K"])
        with col2:
            to_unit = st.selectbox("To", ["°C", "°F", "K"], index=1)
        
        unit_map = {"°C": "C", "°F": "F", "K": "K"}
        
        if st.button("Convert"):
            result = UnitConverter.temperature_conversion(temp, unit_map[from_unit], unit_map[to_unit])
            st.metric(f"Result", f"{result:.2f} {to_unit}")


if __name__ == "__main__":
    main()
