"""
Main execution script for Smith-Waterman Parallel Project
Author: Hadjadj Abdelhafidh
Master 2 Bioinformatics - USTHB
"""

import sys
import os
import time
from utils import read_submat_file, read_sequences_from_file
from smith_waterman_sequential import align_query
from smith_waterman_parallel_pool import align_query_parallel_pool

def ensure_real_data():
    """Ensure real protein data is converted and ready"""
    from utils import convert_fasta_to_simple
    
    if not os.path.exists('../data/real_proteins.txt'):
        print("\n⚠️  Converting FASTA to simple format...")
        try:
            convert_fasta_to_simple(
                '../data/human_proteins_200.fasta',
                '../data/real_proteins.txt'
            )
            print("✅ Conversion completed!")
        except FileNotFoundError:
            print("❌ Error: human_proteins_200.fasta not found!")
            print("   Please download it first.")
            return False
    return True


def print_menu():
    """Display main menu"""
    print("\n" + "="*80)
    print("SMITH-WATERMAN PARALLEL IMPLEMENTATION PROJECT")
    print("Master 2 Bioinformatics - USTHB")
    print("="*80)
    print("\n📊 Dataset: UniProt Human Proteins (Real Biological Data)")
    print("\nSelect an option:")
    print("  1. Run sequential Smith-Waterman test")
    print("  2. Run profiling analysis (identify bottlenecks)")
    print("  3. Run comprehensive benchmark (compare all implementations)")
    print("  4. Run scalability test (test with different core counts)")
    print("  5. Generate synthetic database (for testing)")
    print("  6. Run all tests (complete project demonstration)")
    print("  7. Test with real protein data (Quick benchmark)")
    print("  8. Generate visualizations (matplotlib graphs)")
    print("  9. Launch Streamlit Web Interface") 
    print("  0. Exit")
    print("-"*80)


def run_sequential_test():
    """Test sequential implementation"""
    print("\n" + "="*80)
    print("RUNNING SEQUENTIAL SMITH-WATERMAN TEST")
    print("="*80)
    
    from smith_waterman_sequential import test_smith_waterman
    test_smith_waterman()


def run_profiling():
    """Run profiling analysis"""
    if not ensure_real_data():
        return
    
    print("\n" + "="*80)
    print("RUNNING PROFILING ANALYSIS WITH REAL DATA")
    print("="*80)
    
    # Temporarily modify profiling to use real data
    from profiling_analysis import profile_smith_waterman
    profile_smith_waterman()


def run_benchmark():
    """Run comprehensive benchmark"""
    if not ensure_real_data():
        return
    
    print("\n" + "="*80)
    print("RUNNING COMPREHENSIVE BENCHMARK WITH REAL DATA")
    print("="*80)
    
    from benchmark import run_comprehensive_benchmark
    run_comprehensive_benchmark()


def run_scalability():
    """Run scalability test"""
    if not ensure_real_data():
        return
    
    print("\n" + "="*80)
    print("RUNNING SCALABILITY TEST WITH REAL DATA")
    print("="*80)
    
    from benchmark import test_scalability
    test_scalability()


def generate_database():
    """Generate large database"""
    print("\n" + "="*80)
    print("GENERATE SYNTHETIC SEQUENCE DATABASE")
    print("="*80)
    
    from benchmark import generate_large_database
    
    try:
        num_seq = int(input("Enter number of sequences (default 100): ") or "100")
        generate_large_database(num_seq)
    except ValueError:
        print("Invalid input. Using default value of 100.")
        generate_large_database(100)


def run_real_data_test():
    """Quick benchmark with real protein data - MEMORY OPTIMIZED"""
    if not ensure_real_data():
        return
    
    print("\n" + "="*80)
    print("🧬 QUICK BENCHMARK WITH REAL BIOLOGICAL DATA")
    print("="*80)

    
    # Load data
    print("\n📂 Loading real protein data...")
    sm = read_submat_file('../data/blosum62.mat')
    all_sequences = read_sequences_from_file('../data/real_proteins.txt')
    
    # LIMIT DATASET FOR MEMORY SAFETY
    if len(all_sequences) > 2000:
        sequences = all_sequences[:2000]
        print(f"⚠️  Large dataset detected ({len(all_sequences)} proteins)")
        print(f"   Using subset of {len(sequences)} proteins for memory efficiency")
    else:
        sequences = all_sequences
    
    query = sequences[0][:50]
    database = sequences[1:]
    
    print(f"✅ Loaded {len(database)} real human proteins")
    print(f"   Query: {len(query)} amino acids")
    print(f"   Avg length: {sum(len(s) for s in database)/len(database):.0f} AA")
    print()
    
    # Sequential
    print("⏱️  Testing Sequential implementation...")
    t1 = time.perf_counter()
    result_seq = align_query(query, database, sm, -8)
    time_seq = time.perf_counter() - t1
    print(f"   ✅ {time_seq:.4f}s - Score: {result_seq[1]}")
    
    # Parallel 2 cores
    print("⏱️  Testing Parallel (2 cores)...")
    t1 = time.perf_counter()
    result_par2 = align_query_parallel_pool(query, database, sm, -8, 2)
    time_par2 = time.perf_counter() - t1
    print(f"   ✅ {time_par2:.4f}s - Score: {result_par2[1]}")
    
    # Parallel 4 cores
    print("⏱️  Testing Parallel (4 cores)...")
    t1 = time.perf_counter()
    result_par4 = align_query_parallel_pool(query, database, sm, -8, 4)
    time_par4 = time.perf_counter() - t1
    print(f"   ✅ {time_par4:.4f}s - Score: {result_par4[1]}")
    
    # Results
    print()
    print("="*80)
    print("📊 RESULTS WITH REAL BIOLOGICAL DATA")
    print("="*80)
    print(f"\n{'Method':<20} {'Time (s)':<12} {'Speedup':<12} {'Efficiency'}")
    print("-"*80)
    print(f"{'Sequential':<20} {time_seq:<12.4f} {'1.00x':<12} {'100.0%'}")
    print(f"{'Parallel (2 cores)':<20} {time_par2:<12.4f} {f'{time_seq/time_par2:.2f}x':<12} {f'{(time_seq/time_par2)/2*100:.1f}%'}")
    print(f"{'Parallel (4 cores)':<20} {time_par4:<12.4f} {f'{time_seq/time_par4:.2f}x':<12} {f'{(time_seq/time_par4)/4*100:.1f}%'}")
    print("="*80)
    
    print(f"\n💡 Best speedup: {time_seq/time_par4:.2f}x with 4 cores")
    print(f"   Time saved: {((time_seq-time_par4)/time_seq)*100:.0f}%")
    print(f"   Best alignment score: {result_par4[1]}")
    print()

def run_all_tests():
    """Run complete project demonstration"""
    if not ensure_real_data():
        return
    
    print("\n" + "="*80)
    print("RUNNING COMPLETE PROJECT DEMONSTRATION")
    print("="*80)
    
    # Test 1: Sequential test
    print("\n[1/6] Testing sequential implementation...")
    from smith_waterman_sequential import test_smith_waterman
    test_smith_waterman()
    
    input("\nPress Enter to continue to real data quick test...")
    
    # Test 2: Real data quick test
    print("\n[2/6] Quick test with real biological data...")
    run_real_data_test()
    
    input("\nPress Enter to continue to profiling analysis...")
    
    # Test 3: Profiling
    print("\n[3/6] Running profiling analysis...")
    from profiling_analysis import profile_smith_waterman
    profile_smith_waterman()
    
    input("\nPress Enter to continue to comprehensive benchmark...")
    
    # Test 4: Benchmark
    print("\n[4/6] Running comprehensive benchmark...")
    from benchmark import run_comprehensive_benchmark
    run_comprehensive_benchmark()
    
    input("\nPress Enter to continue to scalability test...")
    
    # Test 5: Scalability
    print("\n[5/6] Running scalability test...")
    from benchmark import test_scalability
    test_scalability()
    
    input("\nPress Enter to generate visualizations...")
    
    # Test 6: Visualizations
    print("\n[6/6] Generating visualizations...")
    try:
        from visualize_results import generate_full_report
        generate_full_report()
    except ImportError:
        print("⚠️  matplotlib not installed. Skipping visualizations.")
        print("   Install with: pip install matplotlib")
    
    print("\n" + "="*80)
    print("COMPLETE PROJECT DEMONSTRATION FINISHED")
    print("="*80)
    print("\nAll results have been saved:")
    print("  📊 Profiling: ../results/profile_output.prof")
    print("  📈 Benchmark: ../results/benchmark_results.json")
    print("  📉 Scalability: ../results/scalability_results.json")
    print("  🖼️  Plots: ../results/plots/")
    print("\n💡 Use option 8 to regenerate visualizations anytime!")

def run_visualizations():
    """Generate matplotlib visualizations"""
    print("\n" + "="*80)
    print("GENERATE VISUALIZATIONS (MATPLOTLIB)")
    print("="*80)
    
    # Check if matplotlib is installed
    try:
        import matplotlib
    except ImportError:
        print("\n❌ Error: matplotlib is not installed!")
        print("\n📦 To install matplotlib:")
        print("   pip install matplotlib")
        print("\nOr if using venv:")
        print("   source venv/bin/activate")
        print("   pip install matplotlib")
        return
    
    # Check if results exist
    benchmark_exists = os.path.exists('../results/benchmark_results.json')
    scalability_exists = os.path.exists('../results/scalability_results.json')
    
    if not benchmark_exists and not scalability_exists:
        print("\n⚠️  No results found!")
        print("\n📝 To generate results first:")
        print("   1. Run option 3 (Comprehensive benchmark)")
        print("   2. Run option 4 (Scalability test)")
        print("   3. Then run this option again")
        
        # Offer to run tests now
        choice = input("\nDo you want to run the tests now? (y/n): ").strip().lower()
        if choice == 'y':
            print("\n" + "="*80)
            print("RUNNING COMPREHENSIVE TESTS")
            print("="*80)
            
            if not benchmark_exists:
                print("\n[1/2] Running benchmark...")
                from benchmark import run_comprehensive_benchmark
                run_comprehensive_benchmark()
            
            if not scalability_exists:
                print("\n[2/2] Running scalability test...")
                from benchmark import test_scalability
                test_scalability()
            
            print("\n✅ Tests completed!")
        else:
            return
    
    # Generate visualizations
    print("\n" + "-"*80)
    print("Select visualization type:")
    print("  1. Benchmark results only")
    print("  2. Scalability results only")
    print("  3. All visualizations (recommended)")
    print("-"*80)
    
    viz_choice = input("\nEnter choice (1-3): ").strip()
    
    try:
        if viz_choice == '1':
            if benchmark_exists:
                print("\n📊 Generating benchmark visualizations...")
                from visualize_results import plot_benchmark_results
                success = plot_benchmark_results()
                if success:
                    print("\n✅ Benchmark visualizations generated!")
                    print("   Location: ../results/plots/")
            else:
                print("\n❌ Benchmark results not found. Run option 3 first.")
        
        elif viz_choice == '2':
            if scalability_exists:
                print("\n📈 Generating scalability visualizations...")
                from visualize_results import plot_scalability_results
                success = plot_scalability_results()
                if success:
                    print("\n✅ Scalability visualizations generated!")
                    print("   Location: ../results/plots/")
            else:
                print("\n❌ Scalability results not found. Run option 4 first.")
        
        elif viz_choice == '3':
            print("\n📊 Generating all visualizations...")
            from visualize_results import generate_full_report
            generate_full_report()
        
        else:
            print("\n❌ Invalid choice")
            return
        
        # Offer to open plots folder
        if os.path.exists('../results/plots'):
            print("\n" + "="*80)
            print("📁 Generated files:")
            for file in sorted(os.listdir('../results/plots')):
                if file.endswith('.png'):
                    print(f"   ✓ {file}")
            
            open_choice = input("\nOpen plots folder? (y/n): ").strip().lower()
            if open_choice == 'y':
                import subprocess
                try:
                    subprocess.run(['xdg-open', '../results/plots/'])
                    print("✅ Opened plots folder!")
                except:
                    print("❌ Could not open folder automatically.")
                    print(f"   Please open manually: {os.path.abspath('../results/plots/')}")
    
    except Exception as e:
        print(f"\n❌ Error generating visualizations: {e}")
        import traceback
        traceback.print_exc()

def launch_streamlit():
    """Launch Streamlit web interface"""
    print("\n" + "="*80)
    print("LAUNCHING STREAMLIT WEB INTERFACE")
    print("="*80)
    
    print("\n🌐 Starting Streamlit server...")
    print("   The web interface will open in your browser")
    print("   URL: http://localhost:8501")
    print("\n⚠️  Press Ctrl+C to stop the server\n")
    
    import subprocess
    try:
        subprocess.run(['streamlit', 'run', 'app_streamlit.py'])
    except KeyboardInterrupt:
        print("\n\n✅ Streamlit server stopped")
    except FileNotFoundError:
        print("\n❌ Error: streamlit not installed!")
        print("   Install with: pip install streamlit")

def main():
    """Main function"""
    # Check if real data exists
    if os.path.exists('../data/human_proteins_200.fasta'):
        print("\n✅ Real protein dataset found: human_proteins_200.fasta")
    else:
        print("\n⚠️  Warning: human_proteins_200.fasta not found")
        print("   Some features may not work properly")
    
    while True:
        print_menu()
        
        try:
            choice = input("\nEnter your choice (0-9): ").strip()
            
            if choice == '0':
                print("\nExiting program. Goodbye!")
                sys.exit(0)
            elif choice == '1':
                run_sequential_test()
            elif choice == '2':
                run_profiling()
            elif choice == '3':
                run_benchmark()
            elif choice == '4':
                run_scalability()
            elif choice == '5':
                generate_database()
            elif choice == '6':
                run_all_tests()
            elif choice == '7':
                run_real_data_test()
            elif choice == '8':
                run_visualizations()            
            elif choice == '9':
                launch_streamlit()    
            else:
                print("\nInvalid choice. Please enter a number between 0 and 9.")
            
            input("\nPress Enter to return to main menu...")
            
        except KeyboardInterrupt:
            print("\n\nProgram interrupted. Exiting...")
            sys.exit(0)
        except Exception as e:
            print(f"\nAn error occurred: {e}")
            print("Please try again.")
            input("\nPress Enter to continue...")


if __name__ == "__main__":
    main()