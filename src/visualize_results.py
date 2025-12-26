"""
Results Visualization Script with Matplotlib
Generate performance reports and visualizations
Author: Hadjadj Abdelhafidh
Master 2 Bioinformatics - USTHB
"""

import json
import os
from datetime import datetime
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use('Agg')  # Use non-interactive backend


def print_separator(char="=", length=80):
    """Print a separator line"""
    print(char * length)


def print_header(title):
    """Print a formatted header"""
    print_separator()
    print(f"{title:^80}")
    print_separator()


def plot_benchmark_results(filepath="../results/benchmark_results.json", 
                          output_dir="../results/plots"):
    """
    Create matplotlib visualizations for benchmark results
    """
    if not os.path.exists(filepath):
        print(f"\n❌ Error: File {filepath} not found.")
        print("   Please run the benchmark first (option 3 in main.py)")
        return False
    
    try:
        with open(filepath, 'r') as f:
            data = json.load(f)
    except json.JSONDecodeError:
        print(f"\n❌ Error: Invalid JSON in {filepath}")
        return False
    
    if 'results' not in data:
        print("\n❌ Error: No 'results' found in benchmark file!")
        return False
    
    results = data['results']
    
    # Create output directory
    os.makedirs(output_dir, exist_ok=True)
    
    # Extract data
    implementations = []
    times = []
    speedups = []
    efficiencies = []
    
    if 'sequential' not in results:
        print("\n❌ Error: Sequential results not found!")
        return False
    
    seq_time = results['sequential']['time']
    
    # Collect all implementations
    for impl_key, impl_data in results.items():
        impl_name = impl_key.replace('_', ' ').title()
        implementations.append(impl_name)
        times.append(impl_data.get('time', 0))
        speedups.append(impl_data.get('speedup', 1.0))
        efficiencies.append(impl_data.get('efficiency', 100.0))
    
    # Color scheme
    colors = ['#2ecc71', '#3498db', '#e74c3c', '#f39c12', '#9b59b6']
    
    # ============================================================================
    # FIGURE 1: Execution Time Comparison
    # ============================================================================
    fig, ax = plt.subplots(figsize=(12, 6))
    
    bars = ax.bar(implementations, times, color=colors[:len(implementations)], 
                   edgecolor='black', linewidth=1.5, alpha=0.8)
    
    ax.set_xlabel('Implementation', fontsize=14, fontweight='bold')
    ax.set_ylabel('Execution Time (seconds)', fontsize=14, fontweight='bold')
    ax.set_title('Smith-Waterman: Execution Time Comparison\n' + 
                 f'{data.get("num_sequences", "N/A")} sequences, ' +
                 f'{data.get("num_cores", "N/A")} cores available',
                 fontsize=16, fontweight='bold', pad=20)
    
    # Add value labels on bars
    for bar in bars:
        height = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2., height,
                f'{height:.2f}s',
                ha='center', va='bottom', fontsize=11, fontweight='bold')
    
    ax.grid(axis='y', alpha=0.3, linestyle='--')
    ax.set_axisbelow(True)
    plt.xticks(rotation=45, ha='right')
    plt.tight_layout()
    plt.savefig(f'{output_dir}/execution_time.png', dpi=300, bbox_inches='tight')
    plt.close()
    print(f"✅ Saved: {output_dir}/execution_time.png")
    
    # ============================================================================
    # FIGURE 2: Speedup Comparison
    # ============================================================================
    fig, ax = plt.subplots(figsize=(12, 6))
    
    # Remove sequential from speedup plot
    impl_parallel = [impl for impl in implementations if 'Sequential' not in impl]
    speedups_parallel = [s for impl, s in zip(implementations, speedups) 
                         if 'Sequential' not in impl]
    colors_parallel = colors[1:len(impl_parallel)+1]
    
    bars = ax.bar(impl_parallel, speedups_parallel, color=colors_parallel,
                   edgecolor='black', linewidth=1.5, alpha=0.8)
    
    # Add ideal speedup line (linear)
    if impl_parallel:
        ax.axhline(y=len(impl_parallel), color='red', linestyle='--', 
                   linewidth=2, label='Ideal (Linear) Speedup', alpha=0.7)
    
    ax.set_xlabel('Parallel Implementation', fontsize=14, fontweight='bold')
    ax.set_ylabel('Speedup (×)', fontsize=14, fontweight='bold')
    ax.set_title('Smith-Waterman: Speedup Comparison\n' +
                 f'Baseline: Sequential = {seq_time:.2f}s',
                 fontsize=16, fontweight='bold', pad=20)
    
    # Add value labels
    for bar in bars:
        height = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2., height,
                f'{height:.2f}×',
                ha='center', va='bottom', fontsize=11, fontweight='bold')
    
    ax.grid(axis='y', alpha=0.3, linestyle='--')
    ax.set_axisbelow(True)
    ax.legend(fontsize=12)
    plt.xticks(rotation=45, ha='right')
    plt.tight_layout()
    plt.savefig(f'{output_dir}/speedup.png', dpi=300, bbox_inches='tight')
    plt.close()
    print(f"✅ Saved: {output_dir}/speedup.png")
    
    # ============================================================================
    # FIGURE 3: Efficiency Comparison
    # ============================================================================
    fig, ax = plt.subplots(figsize=(12, 6))
    
    efficiencies_parallel = [e for impl, e in zip(implementations, efficiencies) 
                             if 'Sequential' not in impl]
    
    bars = ax.bar(impl_parallel, efficiencies_parallel, color=colors_parallel,
                   edgecolor='black', linewidth=1.5, alpha=0.8)
    
    # Add 100% reference line
    ax.axhline(y=100, color='green', linestyle='--', linewidth=2, 
               label='Ideal Efficiency (100%)', alpha=0.7)
    
    ax.set_xlabel('Parallel Implementation', fontsize=14, fontweight='bold')
    ax.set_ylabel('Efficiency (%)', fontsize=14, fontweight='bold')
    ax.set_title('Smith-Waterman: Parallel Efficiency\n' +
                 'Efficiency = (Speedup / Number of Cores) × 100%',
                 fontsize=16, fontweight='bold', pad=20)
    
    # Add value labels
    for bar in bars:
        height = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2., height,
                f'{height:.1f}%',
                ha='center', va='bottom', fontsize=11, fontweight='bold')
    
    ax.set_ylim(0, 120)
    ax.grid(axis='y', alpha=0.3, linestyle='--')
    ax.set_axisbelow(True)
    ax.legend(fontsize=12)
    plt.xticks(rotation=45, ha='right')
    plt.tight_layout()
    plt.savefig(f'{output_dir}/efficiency.png', dpi=300, bbox_inches='tight')
    plt.close()
    print(f"✅ Saved: {output_dir}/efficiency.png")
    
    # ============================================================================
    # FIGURE 4: Combined Summary Dashboard
    # ============================================================================
    fig = plt.figure(figsize=(16, 10))
    gs = fig.add_gridspec(3, 2, hspace=0.3, wspace=0.3)
    
    # Plot 1: Execution Time
    ax1 = fig.add_subplot(gs[0, :])
    ax1.bar(implementations, times, color=colors[:len(implementations)], alpha=0.8)
    ax1.set_ylabel('Time (s)', fontweight='bold')
    ax1.set_title('Execution Time Comparison', fontweight='bold', fontsize=14)
    ax1.grid(axis='y', alpha=0.3)
    plt.setp(ax1.xaxis.get_majorticklabels(), rotation=45, ha='right')
    
    # Plot 2: Speedup
    ax2 = fig.add_subplot(gs[1, 0])
    ax2.bar(impl_parallel, speedups_parallel, color=colors_parallel, alpha=0.8)
    ax2.set_ylabel('Speedup (×)', fontweight='bold')
    ax2.set_title('Speedup vs Sequential', fontweight='bold', fontsize=14)
    ax2.grid(axis='y', alpha=0.3)
    plt.setp(ax2.xaxis.get_majorticklabels(), rotation=45, ha='right')
    
    # Plot 3: Efficiency
    ax3 = fig.add_subplot(gs[1, 1])
    ax3.bar(impl_parallel, efficiencies_parallel, color=colors_parallel, alpha=0.8)
    ax3.axhline(y=100, color='green', linestyle='--', alpha=0.5)
    ax3.set_ylabel('Efficiency (%)', fontweight='bold')
    ax3.set_title('Parallel Efficiency', fontweight='bold', fontsize=14)
    ax3.grid(axis='y', alpha=0.3)
    plt.setp(ax3.xaxis.get_majorticklabels(), rotation=45, ha='right')
    
    # Plot 4: Summary Statistics (Text)
    ax4 = fig.add_subplot(gs[2, :])
    ax4.axis('off')
    
    best_idx = speedups.index(max(speedups[1:]))
    best_impl = implementations[best_idx]
    best_speedup = speedups[best_idx]
    time_saved = ((seq_time - times[best_idx]) / seq_time) * 100
    
    summary_text = f"""
    📊 BENCHMARK SUMMARY
    
    Dataset: {data.get('num_sequences', 'N/A')} sequences | Query: {data.get('query_length', 'N/A')} AA | Cores: {data.get('num_cores', 'N/A')}
    
    ✓ Best Implementation: {best_impl}
    ✓ Best Speedup: {best_speedup:.2f}×
    ✓ Time Saved: {time_saved:.1f}%
    ✓ Sequential Baseline: {seq_time:.2f}s
    """
    
    ax4.text(0.5, 0.5, summary_text, ha='center', va='center',
             fontsize=14, family='monospace',
             bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
    
    fig.suptitle('Smith-Waterman Parallel Performance Dashboard', 
                 fontsize=18, fontweight='bold', y=0.98)
    
    plt.savefig(f'{output_dir}/dashboard.png', dpi=300, bbox_inches='tight')
    plt.close()
    print(f"✅ Saved: {output_dir}/dashboard.png")
    
    return True


def plot_scalability_results(filepath="../results/scalability_results.json",
                             output_dir="../results/plots"):
    """
    Create matplotlib visualizations for scalability results
    """
    if not os.path.exists(filepath):
        print(f"\n❌ Error: File {filepath} not found.")
        print("   Please run the scalability test (option 4 in main.py)")
        return False
    
    try:
        with open(filepath, 'r') as f:
            data = json.load(f)
    except json.JSONDecodeError:
        print(f"\n❌ Error: Invalid JSON in {filepath}")
        return False
    
    if 'results' not in data:
        print("\n❌ Error: No 'results' found!")
        return False
    
    results = data['results']
    seq_time = data.get('sequential_time', 0)
    
    # Create output directory
    os.makedirs(output_dir, exist_ok=True)
    
    # Extract data
    cores = [r['cores'] for r in results]
    times = [r['time'] for r in results]
    speedups = [r['speedup'] for r in results]
    efficiencies = [r['efficiency'] for r in results]
    
    # ============================================================================
    # FIGURE 1: Speedup vs Cores (with Ideal Line)
    # ============================================================================
    fig, ax = plt.subplots(figsize=(12, 8))
    
    # Plot actual speedup
    ax.plot(cores, speedups, 'o-', color='#3498db', linewidth=3, 
            markersize=10, label='Actual Speedup', markeredgecolor='black',
            markeredgewidth=1.5)
    
    # Plot ideal (linear) speedup
    ideal_speedup = cores
    ax.plot(cores, ideal_speedup, '--', color='#e74c3c', linewidth=2, 
            label='Ideal (Linear) Speedup', alpha=0.7)
    
    # Amdahl's Law curve (if data available)
    if 'parallel_fraction' in data:
        p = data['parallel_fraction']
        amdahl_speedup = [1 / ((1 - p) + p / c) for c in cores]
        ax.plot(cores, amdahl_speedup, ':', color='#f39c12', linewidth=2,
                label="Amdahl's Law Prediction", alpha=0.7)
    
    ax.set_xlabel('Number of Cores', fontsize=14, fontweight='bold')
    ax.set_ylabel('Speedup (×)', fontsize=14, fontweight='bold')
    ax.set_title('Scalability Analysis: Speedup vs Number of Cores\n' +
                 f'Sequential Baseline: {seq_time:.2f}s | ' +
                 f'{data.get("num_sequences", "N/A")} sequences',
                 fontsize=16, fontweight='bold', pad=20)
    
    # Add value labels
    for i, (c, s) in enumerate(zip(cores, speedups)):
        ax.annotate(f'{s:.2f}×', xy=(c, s), xytext=(0, 10),
                    textcoords='offset points', ha='center',
                    fontsize=10, fontweight='bold')
    
    ax.grid(True, alpha=0.3, linestyle='--')
    ax.legend(fontsize=12, loc='upper left')
    ax.set_xticks(cores)
    plt.tight_layout()
    plt.savefig(f'{output_dir}/scalability_speedup.png', dpi=300, bbox_inches='tight')
    plt.close()
    print(f"✅ Saved: {output_dir}/scalability_speedup.png")
    
    # ============================================================================
    # FIGURE 2: Efficiency vs Cores
    # ============================================================================
    fig, ax = plt.subplots(figsize=(12, 8))
    
    ax.plot(cores, efficiencies, 'o-', color='#2ecc71', linewidth=3,
            markersize=10, label='Parallel Efficiency', markeredgecolor='black',
            markeredgewidth=1.5)
    
    # 100% efficiency reference
    ax.axhline(y=100, color='#e74c3c', linestyle='--', linewidth=2,
               label='Ideal Efficiency (100%)', alpha=0.7)
    
    ax.set_xlabel('Number of Cores', fontsize=14, fontweight='bold')
    ax.set_ylabel('Efficiency (%)', fontsize=14, fontweight='bold')
    ax.set_title('Scalability Analysis: Efficiency vs Number of Cores\n' +
                 'Efficiency = (Speedup / Cores) × 100%',
                 fontsize=16, fontweight='bold', pad=20)
    
    # Add value labels
    for i, (c, e) in enumerate(zip(cores, efficiencies)):
        ax.annotate(f'{e:.1f}%', xy=(c, e), xytext=(0, -15),
                    textcoords='offset points', ha='center',
                    fontsize=10, fontweight='bold')
    
    ax.grid(True, alpha=0.3, linestyle='--')
    ax.legend(fontsize=12)
    ax.set_xticks(cores)
    ax.set_ylim(0, 120)
    plt.tight_layout()
    plt.savefig(f'{output_dir}/scalability_efficiency.png', dpi=300, bbox_inches='tight')
    plt.close()
    print(f"✅ Saved: {output_dir}/scalability_efficiency.png")
    
    # ============================================================================
    # FIGURE 3: Execution Time vs Cores
    # ============================================================================
    fig, ax = plt.subplots(figsize=(12, 8))
    
    # Add sequential baseline
    cores_with_seq = [1] + cores
    times_with_seq = [seq_time] + times
    
    ax.plot(cores_with_seq, times_with_seq, 'o-', color='#9b59b6', 
            linewidth=3, markersize=10, label='Execution Time',
            markeredgecolor='black', markeredgewidth=1.5)
    
    # Mark sequential
    ax.plot(1, seq_time, 's', color='#e74c3c', markersize=12,
            label='Sequential Baseline', markeredgecolor='black',
            markeredgewidth=1.5, zorder=5)
    
    ax.set_xlabel('Number of Cores', fontsize=14, fontweight='bold')
    ax.set_ylabel('Execution Time (seconds)', fontsize=14, fontweight='bold')
    ax.set_title('Scalability Analysis: Execution Time vs Number of Cores',
                 fontsize=16, fontweight='bold', pad=20)
    
    # Add value labels
    for i, (c, t) in enumerate(zip(cores_with_seq, times_with_seq)):
        if i == 0:
            label = f'{t:.2f}s\n(Sequential)'
            xytext = (0, 15)
        else:
            label = f'{t:.2f}s'
            xytext = (0, -20)
        ax.annotate(label, xy=(c, t), xytext=xytext,
                    textcoords='offset points', ha='center',
                    fontsize=9, fontweight='bold')
    
    ax.grid(True, alpha=0.3, linestyle='--')
    ax.legend(fontsize=12)
    ax.set_xticks(cores_with_seq)
    plt.tight_layout()
    plt.savefig(f'{output_dir}/scalability_time.png', dpi=300, bbox_inches='tight')
    plt.close()
    print(f"✅ Saved: {output_dir}/scalability_time.png")
    
    # ============================================================================
    # FIGURE 4: Combined Scalability Dashboard
    # ============================================================================
    fig = plt.figure(figsize=(16, 12))
    gs = fig.add_gridspec(3, 2, hspace=0.3, wspace=0.3)
    
    # Speedup
    ax1 = fig.add_subplot(gs[0, :])
    ax1.plot(cores, speedups, 'o-', color='#3498db', linewidth=2, markersize=8)
    ax1.plot(cores, ideal_speedup, '--', color='#e74c3c', linewidth=1.5, alpha=0.7)
    ax1.set_ylabel('Speedup (×)', fontweight='bold')
    ax1.set_title('Speedup vs Cores', fontweight='bold')
    ax1.grid(True, alpha=0.3)
    ax1.legend(['Actual', 'Ideal'], loc='upper left')
    
    # Efficiency
    ax2 = fig.add_subplot(gs[1, 0])
    ax2.plot(cores, efficiencies, 'o-', color='#2ecc71', linewidth=2, markersize=8)
    ax2.axhline(y=100, color='red', linestyle='--', alpha=0.5)
    ax2.set_ylabel('Efficiency (%)', fontweight='bold')
    ax2.set_title('Efficiency vs Cores', fontweight='bold')
    ax2.grid(True, alpha=0.3)
    
    # Execution Time
    ax3 = fig.add_subplot(gs[1, 1])
    ax3.plot(cores_with_seq, times_with_seq, 'o-', color='#9b59b6', linewidth=2, markersize=8)
    ax3.set_ylabel('Time (s)', fontweight='bold')
    ax3.set_title('Execution Time vs Cores', fontweight='bold')
    ax3.grid(True, alpha=0.3)
    
    # Summary
    ax4 = fig.add_subplot(gs[2, :])
    ax4.axis('off')
    
    best_speedup = max(speedups)
    best_speedup_cores = cores[speedups.index(best_speedup)]
    best_efficiency = max(efficiencies)
    best_efficiency_cores = cores[efficiencies.index(best_efficiency)]
    
    summary_text = f"""
    📊 SCALABILITY SUMMARY
    
    Dataset: {data.get('num_sequences', 'N/A')} sequences | Sequential: {seq_time:.2f}s
    
    ✓ Best Speedup: {best_speedup:.2f}× ({best_speedup_cores} cores)
    ✓ Best Efficiency: {best_efficiency:.1f}% ({best_efficiency_cores} cores)
    ✓ Time Reduction: {((seq_time - min(times)) / seq_time * 100):.1f}%
    """
    
    if 'parallel_fraction' in data:
        summary_text += f"""
    📐 Amdahl's Law Analysis:
    ✓ Parallel Fraction: {data['parallel_fraction']*100:.1f}%
    ✓ Max Theoretical Speedup: {1/data['serial_fraction']:.2f}×
        """
    
    ax4.text(0.5, 0.5, summary_text, ha='center', va='center',
             fontsize=13, family='monospace',
             bbox=dict(boxstyle='round', facecolor='lightblue', alpha=0.5))
    
    fig.suptitle('Smith-Waterman Scalability Dashboard',
                 fontsize=18, fontweight='bold', y=0.98)
    
    plt.savefig(f'{output_dir}/scalability_dashboard.png', dpi=300, bbox_inches='tight')
    plt.close()
    print(f"✅ Saved: {output_dir}/scalability_dashboard.png")
    
    return True


def generate_full_report():
    """
    Generate complete report with all visualizations
    """
    print_header("SMITH-WATERMAN PARALLEL PROJECT - VISUALIZATION")
    
    print(f"\n👤 Author: Hadjadj Abdelhafidh")
    print(f"🎓 Master 2 Bioinformatics - USTHB")
    print(f"📅 Date: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
    
    # Check if files exist
    benchmark_exists = os.path.exists("../results/benchmark_results.json")
    scalability_exists = os.path.exists("../results/scalability_results.json")
    
    if not benchmark_exists and not scalability_exists:
        print("\n" + "⚠️ " * 20)
        print("\n❌ No results found!")
        print("\n📝 To generate results:")
        print("   1. Run: python main.py")
        print("   2. Choose option 3 (Comprehensive benchmark)")
        print("   3. Choose option 4 (Scalability test)")
        print("   4. Run this script again")
        print("\n" + "⚠️ " * 20 + "\n")
        return
    
    output_dir = "../results/plots"
    os.makedirs(output_dir, exist_ok=True)
    
    print("\n" + "="*80)
    print("GENERATING MATPLOTLIB VISUALIZATIONS")
    print("="*80 + "\n")
    
    # Benchmark plots
    if benchmark_exists:
        print("📊 Generating benchmark plots...")
        success = plot_benchmark_results()
        if success:
            print("✅ Benchmark plots generated!\n")
    else:
        print("⚠️  Benchmark results not found. Skipping...\n")
    
    # Scalability plots
    if scalability_exists:
        print("📈 Generating scalability plots...")
        success = plot_scalability_results()
        if success:
            print("✅ Scalability plots generated!\n")
    else:
        print("⚠️  Scalability results not found. Skipping...\n")
    
    print("="*80)
    print("✅ ALL VISUALIZATIONS GENERATED!")
    print("="*80)
    print(f"\n📁 Output directory: {output_dir}/")
    print("\n📊 Generated files:")
    
    if os.path.exists(output_dir):
        for file in sorted(os.listdir(output_dir)):
            if file.endswith('.png'):
                print(f"   ✓ {file}")
    
    print("\n💡 You can now include these graphs in your report!")
    print_separator()


if __name__ == "__main__":
    import sys
    
    if len(sys.argv) > 1:
        if sys.argv[1] == "benchmark":
            plot_benchmark_results()
        elif sys.argv[1] == "scalability":
            plot_scalability_results()
        elif sys.argv[1] == "full":
            generate_full_report()
        else:
            print("Usage: python visualize_results.py [benchmark|scalability|full]")
            print("\nOptions:")
            print("  benchmark    - Generate benchmark plots only")
            print("  scalability  - Generate scalability plots only")
            print("  full         - Generate all plots (default)")
    else:
        generate_full_report()