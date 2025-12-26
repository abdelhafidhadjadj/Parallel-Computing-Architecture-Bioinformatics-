"""
Streamlit Web Interface for Smith-Waterman Parallel Project
Author: Hadjadj Abdelhafidh
Master 2 Bioinformatics - USTHB
"""

import streamlit as st
import json
import os
import sys
import time
import pandas as pd
import matplotlib.pyplot as plt
from datetime import datetime

# Add parent directory to path
sys.path.append(os.path.dirname(os.path.abspath(__file__)))

# Import project modules
from utils import read_submat_file, read_sequences_from_file, convert_fasta_to_simple
from smith_waterman_sequential import align_query
from smith_waterman_parallel_pool import align_query_parallel_pool


# ============================================================================
# PAGE CONFIGURATION
# ============================================================================

st.set_page_config(
    page_title="Smith-Waterman Parallel Analysis",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded"
)

# Custom CSS
st.markdown("""
<style>
    .main-header {
        font-size: 3rem;
        color: #1f77b4;
        text-align: center;
        padding: 1rem;
        background: linear-gradient(90deg, #667eea 0%, #764ba2 100%);
        -webkit-background-clip: text;
        -webkit-text-fill-color: transparent;
        font-weight: bold;
    }
    .stButton>button {
        width: 100%;
        background-color: #4CAF50;
        color: white;
        font-weight: bold;
        border-radius: 10px;
        padding: 0.5rem 1rem;
    }
    .metric-card {
        background-color: #f0f2f6;
        padding: 1rem;
        border-radius: 10px;
        border-left: 5px solid #4CAF50;
    }
</style>
""", unsafe_allow_html=True)


# ============================================================================
# SIDEBAR
# ============================================================================

with st.sidebar:    
    st.markdown("### 🎓 Project Information")
    st.info("""
    **Author:** Hadjadj Abdelhafidh  
    **Program:** Master 2 Bioinformatics  
    **Institution:** USTHB  
    **Course:** Parallel Computing Architecture

    **Learning Objectives:**
    - Understand parallel architectures (multi-core, multi-threading)
    - Master parallelization in Python with `multiprocessing`
    - Analyze performance and scalability
    - Apply theoretical concepts (Amdahl, Gustafson) to real cases
    - Optimize computationally intensive bioinformatics algorithms
    
    **Skills Developed:**
    - Parallel programming (Pool, Queue, async)
    - Performance analysis (profiling, benchmarking)
    - Data visualization (matplotlib, streamlit)
    - Biological dataset management
    - Technical documentation
    """)
    
    st.markdown("---")
    
    st.markdown("### 📊 Navigation")
    page = st.radio(
        "Select a page:",
        ["🏠 Home", 
         "🧪 Quick Test", 
         "📈 Benchmark", 
         "📉 Scalability", 
         "📊 Visualizations",
         "📁 Dataset Manager",
         "ℹ️ About"],
        label_visibility="collapsed"
    )
    
    st.markdown("---")
    
    # System info
    st.markdown("### 💻 System Info")
    import multiprocessing
    st.metric("CPU Cores", multiprocessing.cpu_count())
    
    # Check dataset
    if os.path.exists('../data/real_proteins.txt'):
        with open('../data/real_proteins.txt', 'r') as f:
            num_proteins = sum(1 for _ in f)
        st.metric("Proteins Loaded", f"{num_proteins:,}")
    else:
        st.warning("No dataset loaded")


# ============================================================================
# HOME PAGE
# ============================================================================

if page == "🏠 Home":
    st.markdown('<h1 class="main-header">🧬 Smith-Waterman Parallel Implementation</h1>', 
                unsafe_allow_html=True)
    
    st.markdown("---")
    
    col1, col2 = st.columns(2)
    
    with col1:
        st.markdown("### 🎯 Project Overview")
        st.markdown("""
        This project implements and analyzes parallel versions of the **Smith-Waterman** 
        algorithm for local sequence alignment in bioinformatics.
        
        **Key Features:**
        - Sequential baseline implementation
        - Multiple parallel strategies (Pool, Queue)
        - Performance benchmarking
        - Scalability analysis
        - Real biological data (UniProt)
        """)
    
    with col2:
        st.markdown("### 📊 Algorithm Complexity")
        st.markdown("""
        **Time Complexity:** O(m × n)  
        **Space Complexity:** O(m × n)
        
        Where:
        - m = query sequence length
        - n = database sequence length
        
        **Parallelization Strategy:**
        - Data parallelism (SIMD)
        - Independent sequence comparisons
        - Multi-core processing
        """)
    

    
    st.markdown("---")
    
    # Recent Results Summary
    st.markdown("### 📈 Recent Results Summary")
    
    col1, col2 = st.columns(2)
    
    with col1:
        if os.path.exists('../results/benchmark_results.json'):
            with open('../results/benchmark_results.json', 'r') as f:
                data = json.load(f)
            
            st.success("✅ Benchmark Results Available")
            
            if 'results' in data:
                results = data['results']
                if 'sequential' in results:
                    seq_time = results['sequential']['time']
                    
                    # Find best parallel
                    best_speedup = 0
                    best_impl = ""
                    for impl, metrics in results.items():
                        if impl != 'sequential' and metrics.get('speedup', 0) > best_speedup:
                            best_speedup = metrics['speedup']
                            best_impl = impl.replace('_', ' ').title()
                    
                    st.metric("Sequential Time", f"{seq_time:.2f}s")
                    st.metric("Best Speedup", f"{best_speedup:.2f}×", delta=f"{best_impl}")
        else:
            st.info("ℹ️ No benchmark results yet. Run a benchmark first!")
    
    with col2:
        if os.path.exists('../results/scalability_results.json'):
            with open('../results/scalability_results.json', 'r') as f:
                data = json.load(f)
            
            st.success("✅ Scalability Results Available")
            
            if 'optimal_cores' in data:
                st.metric("Optimal Cores", data['optimal_cores'])
                st.metric("Best Speedup", f"{data['optimal_speedup']:.2f}×")
        else:
            st.info("ℹ️ No scalability results yet. Run a scalability test first!")


# ============================================================================
# QUICK TEST PAGE
# ============================================================================

elif page == "🧪 Quick Test":
    st.markdown("## 🧪 Quick Performance Test")
    st.markdown("Run a quick benchmark with real protein data")
    
    st.markdown("---")
    
    # Configuration
    col1, col2 = st.columns(2)
    
    with col1:
        num_sequences = st.slider(
            "Number of sequences to test",
            min_value=100,
            max_value=2000,
            value=500,
            step=100
        )
    
    with col2:
        max_cores = st.slider(
            "Maximum cores to test",
            min_value=2,
            max_value=8,
            value=4,
            step=1
        )
    
    if st.button("🚀 Run Quick Test", type="primary", use_container_width=True):
        
        # Check if dataset exists
        if not os.path.exists('../data/real_proteins.txt'):
            st.error("❌ Dataset not found! Please load dataset first in 'Dataset Manager'")
        else:
            with st.spinner("Loading data..."):
                sm = read_submat_file('../data/blosum62.mat')
                all_sequences = read_sequences_from_file('../data/real_proteins.txt')
                sequences = all_sequences[:num_sequences]
                query = sequences[0][:50]
                database = sequences[1:]
            
            st.success(f"✅ Loaded {len(database)} sequences")
            
            # Progress bar
            progress_bar = st.progress(0)
            status_text = st.empty()
            
            results = []
            
            # Sequential
            status_text.text("⏱️ Testing Sequential...")
            progress_bar.progress(0.2)
            t1 = time.perf_counter()
            result_seq = align_query(query, database, sm, -8)
            time_seq = time.perf_counter() - t1
            results.append(("Sequential", time_seq, 1.0, 100.0))
            
            # Parallel tests
            for i, cores in enumerate([2, max_cores]):
                status_text.text(f"⏱️ Testing Parallel ({cores} cores)...")
                progress_bar.progress(0.2 + (i+1) * (0.8 / 2))
                
                t1 = time.perf_counter()
                result_par = align_query_parallel_pool(query, database, sm, -8, cores)
                time_par = time.perf_counter() - t1
                
                speedup = time_seq / time_par
                efficiency = (speedup / cores) * 100
                
                results.append((f"Parallel ({cores}c)", time_par, speedup, efficiency))
            
            progress_bar.progress(1.0)
            status_text.text("✅ Test completed!")
            
            st.markdown("---")
            st.markdown("### 📊 Results")
            
            # Display results
            df = pd.DataFrame(results, columns=['Method', 'Time (s)', 'Speedup', 'Efficiency (%)'])
            
            col1, col2 = st.columns([2, 1])
            
            with col1:
                st.dataframe(df, use_container_width=True, hide_index=True)
            
            with col2:
                best_idx = df['Speedup'].idxmax()
                st.metric("Best Method", df.loc[best_idx, 'Method'])
                st.metric("Best Speedup", f"{df.loc[best_idx, 'Speedup']:.2f}×")
                st.metric("Time Saved", f"{((time_seq - df.loc[best_idx, 'Time (s)'])/time_seq*100):.1f}%")
            
            # Plot
            st.markdown("### 📈 Speedup Visualization")
            fig, ax = plt.subplots(figsize=(10, 5))
            
            df_parallel = df[df['Method'] != 'Sequential']
            ax.bar(df_parallel['Method'], df_parallel['Speedup'], color='#3498db', alpha=0.8)
            ax.set_ylabel('Speedup (×)', fontweight='bold')
            ax.set_title('Speedup Comparison', fontweight='bold')
            ax.grid(axis='y', alpha=0.3)
            
            st.pyplot(fig)


# ============================================================================
# BENCHMARK PAGE
# ============================================================================

elif page == "📈 Benchmark":
    st.markdown("## 📈 Comprehensive Benchmark")
    
    if st.button("🔄 Run New Benchmark", type="primary"):
        with st.spinner("Running comprehensive benchmark... This may take a few minutes."):
            from benchmark import run_comprehensive_benchmark
            
            # Redirect output
            import io
            from contextlib import redirect_stdout
            
            f = io.StringIO()
            with redirect_stdout(f):
                run_comprehensive_benchmark()
            
            output = f.getvalue()
            
            st.success("✅ Benchmark completed!")
            
            with st.expander("📋 View Full Output"):
                st.code(output)
    
    st.markdown("---")
    
    # Load and display results
    if os.path.exists('../results/benchmark_results.json'):
        with open('../results/benchmark_results.json', 'r') as f:
            data = json.load(f)
        
        st.markdown("### 📊 Benchmark Results")
        
        # Dataset info
        col1, col2, col3, col4 = st.columns(4)
        col1.metric("Sequences", data.get('num_sequences', 'N/A'))
        col2.metric("Query Length", f"{data.get('query_length', 'N/A')} AA")
        col3.metric("Avg Length", f"{data.get('avg_sequence_length', 0):.0f} AA")
        col4.metric("CPU Cores", data.get('num_cores', 'N/A'))
        
        st.markdown("---")
        
        # Results table
        if 'results' in data:
            results = data['results']
            
            df_data = []
            for impl, metrics in results.items():
                df_data.append({
                    'Implementation': impl.replace('_', ' ').title(),
                    'Time (s)': metrics['time'],
                    'Speedup': metrics.get('speedup', 1.0),
                    'Efficiency (%)': metrics.get('efficiency', 100.0)
                })
            
            df = pd.DataFrame(df_data)
            
            col1, col2 = st.columns([3, 1])
            
            with col1:
                st.dataframe(df, use_container_width=True, hide_index=True)
            
            with col2:
                best_idx = df['Speedup'].idxmax()
                st.markdown("### 🏆 Best Result")
                st.metric("Implementation", df.loc[best_idx, 'Implementation'])
                st.metric("Speedup", f"{df.loc[best_idx, 'Speedup']:.2f}×")
                st.metric("Efficiency", f"{df.loc[best_idx, 'Efficiency (%)']:.1f}%")
            
            # Plots
            st.markdown("---")
            st.markdown("### 📊 Visualizations")
            
            tab1, tab2, tab3 = st.tabs(["Execution Time", "Speedup", "Efficiency"])
            
            with tab1:
                fig, ax = plt.subplots(figsize=(10, 5))
                ax.bar(df['Implementation'], df['Time (s)'], color='#2ecc71', alpha=0.8)
                ax.set_ylabel('Time (seconds)', fontweight='bold')
                ax.set_title('Execution Time Comparison', fontweight='bold')
                ax.grid(axis='y', alpha=0.3)
                plt.xticks(rotation=45, ha='right')
                st.pyplot(fig)
            
            with tab2:
                fig, ax = plt.subplots(figsize=(10, 5))
                df_parallel = df[df['Implementation'] != 'Sequential']
                ax.bar(df_parallel['Implementation'], df_parallel['Speedup'], 
                       color='#3498db', alpha=0.8)
                ax.set_ylabel('Speedup (×)', fontweight='bold')
                ax.set_title('Speedup Comparison', fontweight='bold')
                ax.grid(axis='y', alpha=0.3)
                plt.xticks(rotation=45, ha='right')
                st.pyplot(fig)
            
            with tab3:
                fig, ax = plt.subplots(figsize=(10, 5))
                df_parallel = df[df['Implementation'] != 'Sequential']
                ax.bar(df_parallel['Implementation'], df_parallel['Efficiency (%)'],
                       color='#e74c3c', alpha=0.8)
                ax.axhline(y=100, color='green', linestyle='--', alpha=0.5, label='Ideal')
                ax.set_ylabel('Efficiency (%)', fontweight='bold')
                ax.set_title('Parallel Efficiency', fontweight='bold')
                ax.grid(axis='y', alpha=0.3)
                ax.legend()
                plt.xticks(rotation=45, ha='right')
                st.pyplot(fig)
    
    else:
        st.info("ℹ️ No benchmark results found. Run a benchmark first!")


# ============================================================================
# SCALABILITY PAGE
# ============================================================================

elif page == "📉 Scalability":
    st.markdown("## 📉 Scalability Analysis")
    
    if st.button("🔄 Run Scalability Test", type="primary"):
        with st.spinner("Running scalability test... This may take several minutes."):
            from benchmark import test_scalability
            
            import io
            from contextlib import redirect_stdout
            
            f = io.StringIO()
            with redirect_stdout(f):
                test_scalability()
            
            output = f.getvalue()
            
            st.success("✅ Scalability test completed!")
            
            with st.expander("📋 View Full Output"):
                st.code(output)
    
    st.markdown("---")
    
    # Load and display results
    if os.path.exists('../results/scalability_results.json'):
        with open('../results/scalability_results.json', 'r') as f:
            data = json.load(f)
        
        st.markdown("### 📊 Scalability Results")
        
        # Info
        col1, col2, col3 = st.columns(3)
        col1.metric("Sequences", data.get('num_sequences', 'N/A'))
        col2.metric("Sequential Time", f"{data.get('sequential_time', 0):.2f}s")
        col3.metric("Max Cores Tested", data.get('max_cores', 'N/A'))
        
        st.markdown("---")
        
        if 'results' in data:
            results = data['results']
            
            df = pd.DataFrame(results)
            
            # Display table
            st.dataframe(df, use_container_width=True, hide_index=True)
            
            # Optimal configuration
            if 'optimal_cores' in data:
                st.markdown("---")
                st.markdown("### 🎯 Optimal Configuration")
                
                col1, col2, col3 = st.columns(3)
                col1.metric("Optimal Cores", data['optimal_cores'])
                col2.metric("Best Speedup", f"{data['optimal_speedup']:.2f}×")
                col3.metric("Efficiency", f"{data.get('parallel_fraction', 0)*100:.1f}% Parallel")
            
            # Plots
            st.markdown("---")
            st.markdown("### 📈 Scalability Curves")
            
            tab1, tab2 = st.tabs(["Speedup vs Cores", "Efficiency vs Cores"])
            
            with tab1:
                fig, ax = plt.subplots(figsize=(10, 6))
                
                cores = df['cores'].tolist()
                speedups = df['speedup'].tolist()
                
                ax.plot(cores, speedups, 'o-', linewidth=2, markersize=8, 
                        label='Actual Speedup', color='#3498db')
                ax.plot(cores, cores, '--', linewidth=2, label='Ideal (Linear)', 
                        color='#e74c3c', alpha=0.7)
                
                ax.set_xlabel('Number of Cores', fontweight='bold')
                ax.set_ylabel('Speedup (×)', fontweight='bold')
                ax.set_title('Speedup vs Number of Cores', fontweight='bold', fontsize=14)
                ax.grid(True, alpha=0.3)
                ax.legend()
                ax.set_xticks(cores)
                
                st.pyplot(fig)
            
            with tab2:
                fig, ax = plt.subplots(figsize=(10, 6))
                
                efficiencies = df['efficiency'].tolist()
                
                ax.plot(cores, efficiencies, 'o-', linewidth=2, markersize=8,
                        label='Efficiency', color='#2ecc71')
                ax.axhline(y=100, color='red', linestyle='--', alpha=0.5, 
                          label='Ideal (100%)')
                
                ax.set_xlabel('Number of Cores', fontweight='bold')
                ax.set_ylabel('Efficiency (%)', fontweight='bold')
                ax.set_title('Efficiency vs Number of Cores', fontweight='bold', fontsize=14)
                ax.grid(True, alpha=0.3)
                ax.legend()
                ax.set_xticks(cores)
                ax.set_ylim(0, 120)
                
                st.pyplot(fig)
    
    else:
        st.info("ℹ️ No scalability results found. Run a scalability test first!")


# ============================================================================
# VISUALIZATIONS PAGE
# ============================================================================

elif page == "📊 Visualizations":
    st.markdown("## 📊 Visualizations Gallery")
    
    if st.button("🎨 Generate All Plots", type="primary"):
        with st.spinner("Generating matplotlib visualizations..."):
            from visualize_results import generate_full_report
            
            import io
            from contextlib import redirect_stdout
            
            f = io.StringIO()
            with redirect_stdout(f):
                generate_full_report()
            
            output = f.getvalue()
            
            st.success("✅ Visualizations generated!")
            
            with st.expander("📋 View Output"):
                st.code(output)
    
    st.markdown("---")
    
    # Display generated plots
    plots_dir = '../results/plots'
    
    if os.path.exists(plots_dir):
        plot_files = [f for f in os.listdir(plots_dir) if f.endswith('.png')]
        
        if plot_files:
            st.markdown("### 🖼️ Generated Plots")
            
            # Group plots
            benchmark_plots = [f for f in plot_files if 'scalability' not in f]
            scalability_plots = [f for f in plot_files if 'scalability' in f]
            
            if benchmark_plots:
                st.markdown("#### 📈 Benchmark Plots")
                cols = st.columns(2)
                for i, plot_file in enumerate(benchmark_plots):
                    with cols[i % 2]:
                        st.image(os.path.join(plots_dir, plot_file), 
                                caption=plot_file.replace('_', ' ').replace('.png', '').title(),
                                use_container_width=True)
            
            if scalability_plots:
                st.markdown("---")
                st.markdown("#### 📉 Scalability Plots")
                cols = st.columns(2)
                for i, plot_file in enumerate(scalability_plots):
                    with cols[i % 2]:
                        st.image(os.path.join(plots_dir, plot_file),
                                caption=plot_file.replace('_', ' ').replace('.png', '').title(),
                                use_container_width=True)
        else:
            st.info("ℹ️ No plots found. Generate plots first!")
    else:
        st.info("ℹ️ Plots directory not found. Generate plots first!")


# ============================================================================
# DATASET MANAGER PAGE
# ============================================================================

elif page == "📁 Dataset Manager":
    st.markdown("## 📁 Dataset Manager")
    
    st.markdown("---")
    
    # Check current dataset
    if os.path.exists('../data/real_proteins.txt'):
        with open('../data/real_proteins.txt', 'r') as f:
            num_proteins = sum(1 for _ in f)
        
        st.success(f"✅ Dataset loaded: {num_proteins:,} proteins")
        
        # Dataset info
        sequences = read_sequences_from_file('../data/real_proteins.txt')
        lengths = [len(s) for s in sequences[:1000]]  # Sample
        
        col1, col2, col3 = st.columns(3)
        col1.metric("Total Proteins", f"{num_proteins:,}")
        col2.metric("Avg Length", f"{sum(lengths)/len(lengths):.0f} AA")
        col3.metric("Min/Max Length", f"{min(lengths)}/{max(lengths)} AA")
        
        if st.button("🗑️ Clear Dataset", type="secondary"):
            os.remove('../data/real_proteins.txt')
            st.success("✅ Dataset cleared!")
            st.rerun()
    
    else:
        st.warning("⚠️ No dataset loaded")
        
        st.markdown("### 📥 Load Dataset")
        
        # Option 1: Convert from FASTA
        if os.path.exists('../data/human_proteins_200.fasta'):
            if st.button("🔄 Convert FASTA to Simple Format", type="primary"):
                with st.spinner("Converting..."):
                    num_seq = convert_fasta_to_simple(
                        '../data/human_proteins_200.fasta',
                        '../data/real_proteins.txt',
                        '../data/blosum62.mat'
                    )
                st.success(f"✅ Converted {num_seq} sequences!")
                st.rerun()
        else:
            st.info("ℹ️ Place human_proteins_200.fasta in data/ folder first")
        
        # Option 2: Generate synthetic
        st.markdown("---")
        st.markdown("### 🎲 Generate Synthetic Dataset")
        
        num_seq = st.number_input("Number of sequences", min_value=10, max_value=1000, value=100)
        
        if st.button("🎲 Generate Synthetic Data"):
            from utils import generate_random_sequences, save_sequences_to_file
            
            with st.spinner("Generating..."):
                sequences = generate_random_sequences(num_seq, 50, 500)
                save_sequences_to_file(sequences, '../data/real_proteins.txt')
            
            st.success(f"✅ Generated {num_seq} synthetic sequences!")
            st.rerun()


# ============================================================================
# ABOUT PAGE
# ============================================================================

elif page == "ℹ️ About":
    st.markdown("## ℹ️ About This Project")
    
    st.markdown("""
    ### 🧬 Smith-Waterman Algorithm
    
    The **Smith-Waterman algorithm** is a dynamic programming algorithm for performing 
    local sequence alignment. It's guaranteed to find the optimal local alignment 
    between two sequences.
    
    **Applications:**
    - Protein homology search
    - Gene annotation
    - Phylogenetic analysis
    - Domain identification
    
    ---
    
    ### 🚀 Parallelization Strategy
    
    This project explores different parallelization approaches:
    
    1. **Pool.map()** - Simple parallel mapping
    2. **Pool.map_async()** - Asynchronous processing
    3. **Queue-based** - Producer-consumer pattern
    4. **Chunked processing** - Manual load balancing
    
    ---
    
    ### 📊 Performance Metrics
    
    - **Speedup:** Sequential_time / Parallel_time
    - **Efficiency:** (Speedup / Number_of_cores) × 100%
    - **Scalability:** How performance changes with core count
    
    ---
    
    ### 👨‍💻 Author
    
    **Hadjadj Abdelhafidh**  
    Master 2 Bioinformatics  
    USTHB - Algeria
    
    ---
    
    ### 📚 Technologies Used
    
    - Python 3.x
    - multiprocessing
    - matplotlib
    - streamlit
    - pandas
    
    ---
    
    ### 📄 License
    
    Academic Project - USTHB 2025
    """)
    
    st.markdown("---")
    
    st.markdown("### 🔗 Useful Links")
    
    col1, col2, col3 = st.columns(3)
    
    with col1:
        st.markdown("[📖 Smith-Waterman Wiki](https://en.wikipedia.org/wiki/Smith%E2%80%93Waterman_algorithm)")
    
    with col2:
        st.markdown("[🧬 UniProt Database](https://www.uniprot.org/)")
    
    with col3:
        st.markdown("[🐍 Python multiprocessing](https://docs.python.org/3/library/multiprocessing.html)")


# ============================================================================
# FOOTER
# ============================================================================

st.markdown("---")
st.markdown("""
<div style='text-align: center; color: #666; padding: 1rem;'>
    🧬 Smith-Waterman Parallel Implementation | Master 2 Bioinformatics - USTHB | 2025
</div>
""", unsafe_allow_html=True)