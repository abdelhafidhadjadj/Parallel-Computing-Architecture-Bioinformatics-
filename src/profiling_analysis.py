"""
Profiling script for Smith-Waterman algorithm
Identify computational bottlenecks using cProfile
Author: Hadjadj Abdelhafidh
Master 2 Bioinformatics - USTHB
"""

import cProfile
import pstats
import io
import os
from smith_waterman_sequential import align_query, smith_waterman
from utils import read_submat_file, read_sequences_from_file


def profile_smith_waterman():
    """
    Profile the Smith-Waterman algorithm to identify bottlenecks
    """
    print("="*70)
    print("PROFILING SMITH-WATERMAN ALGORITHM")
    print("="*70)
    
    # Load data - use real data if available
    sm = read_submat_file("../data/blosum62.mat")
    
    if os.path.exists("../data/real_proteins.txt"):
        sequences = read_sequences_from_file("../data/real_proteins.txt")
        # Limit to first 100 sequences for profiling (faster)
        sequences = sequences[:100]
        print(f"\nUsing real protein data (limited to 100 sequences)")
    else:
        sequences = read_sequences_from_file("../data/sequences_database.txt")
        print(f"\nUsing test data")
    
    query = "HGWAGPHSWGQHWQ"
    gap_penalty = -8
    
    print(f"Query sequence: {query}")
    print(f"Number of database sequences: {len(sequences)}")
    print(f"Gap penalty: {gap_penalty}")
    
    # Create profiler
    profiler = cProfile.Profile()
    
    # Profile the alignment function
    print("\nStarting profiling...")
    profiler.enable()
    
    # Run the function
    result = align_query(query, sequences, sm, gap_penalty)
    
    profiler.disable()
    print("Profiling completed!")
    
    # Create string buffer to capture output
    s = io.StringIO()
    
    # Sort statistics by cumulative time
    print("\n" + "="*70)
    print("PROFILING RESULTS - Sorted by Cumulative Time")
    print("="*70)
    ps = pstats.Stats(profiler, stream=s).sort_stats('cumulative')
    ps.print_stats(20)  # Print top 20 functions
    print(s.getvalue())
    
    # Sort by total time
    s = io.StringIO()
    print("\n" + "="*70)
    print("PROFILING RESULTS - Sorted by Total Time")
    print("="*70)
    ps = pstats.Stats(profiler, stream=s).sort_stats('tottime')
    ps.print_stats(20)
    print(s.getvalue())
    
    # Sort by number of calls
    s = io.StringIO()
    print("\n" + "="*70)
    print("PROFILING RESULTS - Sorted by Number of Calls")
    print("="*70)
    ps = pstats.Stats(profiler, stream=s).sort_stats('ncalls')
    ps.print_stats(20)
    print(s.getvalue())
    
    # Save profiling data to file
    # Create results directory if it doesn't exist
    os.makedirs("../results", exist_ok=True)
    profiler.dump_stats("../results/profile_output.prof")
    print("\nProfiling data saved to: ../results/profile_output.prof")
    
    # Display results
    print("\n" + "="*70)
    print("ALIGNMENT RESULTS")
    print("="*70)
    print(f"Best alignment score: {result[1]}")
    print(f"\nBest matching sequence:")
    print(result[2][:100] + "..." if len(result[2]) > 100 else result[2])
    print(f"\nAlignment:")
    print(result[0][0])
    print(result[0][1])
    
    # Analysis and interpretation
    print("\n" + "="*70)
    print("BOTTLENECK ANALYSIS")
    print("="*70)
    print("""
Based on the profiling results, we can identify:

1. MAIN BOTTLENECKS:
   - smith_waterman() function: This is the most time-consuming function
   - The nested loops (O(m*n)) dominate the execution time
   - score_pos() is called m*n times for each sequence pair
   
2. PARALLELIZATION OPPORTUNITIES:
   - The align_query() function has a loop over all database sequences
   - Each iteration (alignment with one sequence) is INDEPENDENT
   - Perfect candidate for DATA PARALLELISM
   
3. RECOMMENDATION:
   - Use multiprocessing.Pool to parallelize the sequence loop
   - Each worker process aligns the query with different sequences
   - Expected speedup: near-linear with number of cores (for large databases)
   
4. MEMORY CONSIDERATIONS:
   - Each smith_waterman call creates two m*n matrices
   - Parallel version will use more memory (multiple processes)
   - For very long sequences, consider memory-efficient variants
    """)


if __name__ == "__main__":
    profile_smith_waterman()