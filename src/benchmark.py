"""
Performance Benchmark Script
Compare sequential vs parallel implementations
Measure speedup and efficiency
Author: Hadjadj Abdelhafidh
Master 2 Bioinformatics - USTHB
"""

import os
import time
import json
import multiprocessing
from smith_waterman_sequential import align_query
from smith_waterman_parallel_pool import (
    align_query_parallel_pool,
    align_query_parallel_pool_async,
    align_query_parallel_chunked
)
from smith_waterman_parallel_queue import align_query_parallel_queue
from utils import read_submat_file, read_sequences_from_file, generate_random_sequences, save_sequences_to_file


def measure_execution_time(implementation_func, query, sequences, sm, gap_penalty, 
                          num_processes=None, description=""):
    """
    Measure execution time of an implementation
    
    Args:
        implementation_func: Function to test
        query: Query sequence
        sequences: Database sequences
        sm: Substitution matrix
        gap_penalty: Gap penalty
        num_processes: Number of processes (for parallel versions)
        description: Description of the test
    
    Returns:
        dict: Results including time, score, speedup, efficiency
    """
    print(f"\n{description}")
    print("-" * 80)
    
    # Limit memory usage by capping processes
    if num_processes:
        num_processes = min(num_processes, 4)  # Max 4 processes to avoid memory issues
        print(f"Using {num_processes} processes (limited for memory efficiency)")
    
    start_time = time.perf_counter()
    
    if num_processes:
        result = implementation_func(query, sequences, sm, gap_penalty, num_processes)
    else:
        result = implementation_func(query, sequences, sm, gap_penalty)
    
    elapsed_time = time.perf_counter() - start_time
    
    print(f"Execution time: {elapsed_time:.4f} seconds")
    print(f"Best score: {result[1]}")
    
    return {
        'time': elapsed_time,
        'score': result[1],
        'result': result
    }

def calculate_metrics(sequential_time, parallel_time, num_cores):
    """
    Calculate speedup and efficiency
    
    Speedup = T_sequential / T_parallel
    Efficiency = Speedup / Number_of_cores
    
    Args:
        sequential_time (float): Sequential execution time
        parallel_time (float): Parallel execution time
        num_cores (int): Number of cores used
        
    Returns:
        dict: Dictionary with speedup and efficiency
    """
    speedup = sequential_time / parallel_time if parallel_time > 0 else 0
    efficiency = (speedup / num_cores) * 100 if num_cores > 0 else 0
    
    return {
        'speedup': speedup,
        'efficiency': efficiency,
        'speedup_formatted': f"{speedup:.2f}x",
        'efficiency_formatted': f"{efficiency:.2f}%"
    }


def run_comprehensive_benchmark():
    """
    Run comprehensive benchmark comparing all implementations
    Memory-optimized version for large datasets
    """
    print("="*80)
    print("COMPREHENSIVE PERFORMANCE BENCHMARK")
    print("Smith-Waterman Algorithm - Sequential vs Parallel")
    print("="*80)
    
    # Load data
    sm = read_submat_file("../data/blosum62.mat")
    
    # Load sequences with automatic limiting for memory
    if os.path.exists("../data/real_proteins.txt"):
        all_sequences = read_sequences_from_file("../data/real_proteins.txt")
        
        # Automatic dataset size selection based on total sequences
        if len(all_sequences) > 5000:
            sequences = all_sequences[:2000]  # Limit to 2000 for very large datasets
            print(f"\n⚠️  Large dataset detected ({len(all_sequences)} sequences)")
            print(f"   Using subset of {len(sequences)} sequences for memory efficiency")
        elif len(all_sequences) > 1000:
            sequences = all_sequences[:len(all_sequences)]  # Use all
        else:
            sequences = all_sequences
    else:
        sequences = read_sequences_from_file("../data/sequences_database.txt")
    
    # Query and database
    query = sequences[0] if len(sequences[0]) <= 100 else sequences[0][:50]
    database = sequences[1:]
    gap_penalty = -8
    
    # System info
    num_cores = multiprocessing.cpu_count()
    avg_length = sum(len(s) for s in database) / len(database)
    
    print(f"\nSystem Information:")
    print(f"  - Number of CPU cores: {num_cores}")
    print(f"  - Query length: {len(query)}")
    print(f"  - Number of sequences: {len(database)}")
    print(f"  - Average sequence length: {avg_length:.1f}")
    print(f"  - Gap penalty: {gap_penalty}")
    
    # Store results
    results = {}
    
    # TEST 1: Sequential
    results['sequential'] = measure_execution_time(
        align_query,
        query, database, sm, gap_penalty,
        description="TEST 1: Sequential Implementation"
    )
    
    seq_time = results['sequential']['time']
    
    # TEST 2: Parallel Pool.map (limited to 4 processes)
    num_proc = min(4, num_cores)
    results['parallel_pool'] = measure_execution_time(
        align_query_parallel_pool,
        query, database, sm, gap_penalty,
        num_processes=num_proc,
        description=f"TEST 2: Parallel Implementation (Pool.map - {num_proc} processes)"
    )
    
    # Calculate metrics
    speedup = seq_time / results['parallel_pool']['time']
    efficiency = (speedup / num_proc) * 100
    
    print(f"Speedup: {speedup:.2f}x")
    print(f"Efficiency: {efficiency:.2f}%")
    
    results['parallel_pool']['speedup'] = speedup
    results['parallel_pool']['efficiency'] = efficiency
    
    # TEST 3: Parallel Pool.map_async (only if memory allows)
    if len(database) <= 2000:  # Only test async for smaller datasets
        results['parallel_async'] = measure_execution_time(
            align_query_parallel_pool_async,
            query, database, sm, gap_penalty,
            num_processes=num_proc,
            description=f"TEST 3: Parallel Implementation (Pool.map_async - {num_proc} processes)"
        )
        
        speedup_async = seq_time / results['parallel_async']['time']
        efficiency_async = (speedup_async / num_proc) * 100
        
        print(f"Speedup: {speedup_async:.2f}x")
        print(f"Efficiency: {efficiency_async:.2f}%")
        
        results['parallel_async']['speedup'] = speedup_async
        results['parallel_async']['efficiency'] = efficiency_async
    else:
        print("\n⚠️  Skipping Pool.map_async test (dataset too large for memory)")
    
    # TEST 4: Parallel Chunked (only for smaller datasets)
    if len(database) <= 2000:
        results['parallel_chunked'] = measure_execution_time(
            align_query_parallel_chunked,
            query, database, sm, gap_penalty,
            num_processes=num_proc,
            description=f"TEST 4: Parallel Implementation (Chunked - {num_proc} processes)"
        )
        
        speedup_chunked = seq_time / results['parallel_chunked']['time']
        efficiency_chunked = (speedup_chunked / num_proc) * 100
        
        print(f"Speedup: {speedup_chunked:.2f}x")
        print(f"Efficiency: {efficiency_chunked:.2f}%")
        
        results['parallel_chunked']['speedup'] = speedup_chunked
        results['parallel_chunked']['efficiency'] = efficiency_chunked
    else:
        print("\n⚠️  Skipping Chunked test (dataset too large for memory)")
    
    # TEST 5: Parallel Queue (skip for large datasets - memory intensive)
    if len(database) <= 1000:
        results['parallel_queue'] = measure_execution_time(
            align_query_parallel_queue,
            query, database, sm, gap_penalty,
            num_processes=num_proc,
            description=f"TEST 5: Parallel Implementation (Queue - {num_proc} processes)"
        )
        
        speedup_queue = seq_time / results['parallel_queue']['time']
        efficiency_queue = (speedup_queue / num_proc) * 100
        
        print(f"Speedup: {speedup_queue:.2f}x")
        print(f"Efficiency: {efficiency_queue:.2f}%")
        
        results['parallel_queue']['speedup'] = speedup_queue
        results['parallel_queue']['efficiency'] = efficiency_queue
    else:
        print("\n⚠️  Skipping Queue test (dataset too large for memory)")
    
    # Summary
    print("\n" + "="*80)
    print("BENCHMARK SUMMARY")
    print("="*80)
    print(f"\n{'Implementation':<30} {'Time (s)':<12} {'Speedup':<10} {'Efficiency'}")
    print("-"*80)
    
    for name, data in results.items():
        impl_name = name.replace('_', ' ').title()
        time_val = data['time']
        speedup_val = data.get('speedup', 1.0)
        efficiency_val = data.get('efficiency', 100.0)
        
        print(f"{impl_name:<30} {time_val:<12.4f} {speedup_val:<10.2f}x {efficiency_val:.2f}%")
    
    # Save results
    os.makedirs("../results", exist_ok=True)
    
    # Prepare data for JSON (remove non-serializable result objects)
    results_json = {}
    for name, data in results.items():
        results_json[name] = {
            'time': data['time'],
            'score': data['score'],
            'speedup': data.get('speedup', 1.0),
            'efficiency': data.get('efficiency', 100.0)
        }
    
    with open("../results/benchmark_results.json", 'w') as f:
        json.dump({
            'num_sequences': len(database),
            'query_length': len(query),
            'avg_sequence_length': avg_length,
            'num_cores': num_cores,
            'results': results_json
        }, f, indent=4)
    
    print("\n✅ Results saved to: ../results/benchmark_results.json")

def test_scalability():
    """
    Test scalability with different numbers of cores
    Memory-optimized version
    """
    print("="*80)
    print("SCALABILITY TEST")
    print("Testing performance with different numbers of cores")
    print("="*80)
    
    # Load data
    sm = read_submat_file("../data/blosum62.mat")
    
    if os.path.exists("../data/real_proteins.txt"):
        all_sequences = read_sequences_from_file("../data/real_proteins.txt")
        # Use 2000 sequences for good balance
        sequences = all_sequences[:2000]
        print(f"\n📊 Using {len(sequences)} sequences for scalability test")
    else:
        sequences = read_sequences_from_file("../data/sequences_database.txt")
    
    query = sequences[0] if len(sequences[0]) <= 100 else sequences[0][:50]
    database = sequences[1:]
    gap_penalty = -8
    
    max_cores = min(multiprocessing.cpu_count(), 8)
    
    print(f"\nConfiguration:")
    print(f"  - Query length: {len(query)}")
    print(f"  - Database size: {len(database)} sequences")
    print(f"  - Testing cores: 2 to {max_cores}")  # Start from 2, not 1
    print(f"  - CPU cores available: {multiprocessing.cpu_count()}")
    
    # Sequential baseline
    print("\n" + "-"*80)
    print("Measuring sequential baseline...")
    print("-"*80)
    
    start_time = time.perf_counter()
    result_seq = align_query(query, database, sm, gap_penalty)
    seq_time = time.perf_counter() - start_time
    
    print(f"Sequential time: {seq_time:.4f} seconds")
    print(f"Best score: {result_seq[1]}")
    
    # Test with different numbers of cores (start from 2)
    results = []
    
    for num_cores in range(2, max_cores + 1):  # Changed: start from 2
        print(f"\n" + "-"*80)
        print(f"Testing with {num_cores} core(s)...")
        print("-"*80)
        
        start_time = time.perf_counter()
        result = align_query_parallel_pool(query, database, sm, gap_penalty, num_cores)
        elapsed_time = time.perf_counter() - start_time
        
        speedup = seq_time / elapsed_time
        efficiency = (speedup / num_cores) * 100
        
        print(f"Time: {elapsed_time:.4f} seconds")
        print(f"Speedup: {speedup:.2f}x")
        print(f"Efficiency: {efficiency:.2f}%")
        
        results.append({
            'cores': num_cores,
            'time': elapsed_time,
            'speedup': speedup,
            'efficiency': efficiency
        })
    
    # Summary
    print("\n" + "="*80)
    print("SCALABILITY SUMMARY")
    print("="*80)
    print(f"\n{'Cores':<10} {'Time (s)':<15} {'Speedup':<15} {'Efficiency'}")
    print("-"*80)
    print(f"{'Sequential':<10} {seq_time:<15.4f} {'1.00x':<15} {'100.00%'}")
    
    for r in results:
        print(f"{r['cores']:<10} {r['time']:<15.4f} {r['speedup']:<15.2f}x {r['efficiency']:.2f}%")
    
    # Find optimal configuration
    best = max(results, key=lambda x: x['speedup'])
    print("\n" + "="*80)
    print("💡 OPTIMAL CONFIGURATION")
    print("="*80)
    print(f"Best speedup: {best['speedup']:.2f}x with {best['cores']} cores")
    print(f"Time reduction: {((seq_time - best['time'])/seq_time)*100:.1f}%")
    print(f"Efficiency: {best['efficiency']:.1f}%")
    
    # Amdahl's Law analysis
    print("\n" + "="*80)
    print("📊 AMDAHL'S LAW ANALYSIS")
    print("="*80)
    
    # Calculate parallel fraction
    best_speedup = best['speedup']
    parallel_fraction = (best_speedup - 1) / (best['cores'] * best_speedup - 1)
    serial_fraction = 1 - parallel_fraction
    
    print(f"Estimated parallel fraction: {parallel_fraction*100:.1f}%")
    print(f"Estimated serial fraction: {serial_fraction*100:.1f}%")
    print(f"\nTheoretical maximum speedup (∞ cores): {1/serial_fraction:.2f}x")
    
    # Save results
    os.makedirs("../results", exist_ok=True)
    
    with open("../results/scalability_results.json", 'w') as f:
        json.dump({
            'num_sequences': len(database),
            'query_length': len(query),
            'sequential_time': seq_time,
            'max_cores': max_cores,
            'optimal_cores': best['cores'],
            'optimal_speedup': best['speedup'],
            'parallel_fraction': parallel_fraction,
            'serial_fraction': serial_fraction,
            'results': results
        }, f, indent=4)
    
    print("\n✅ Results saved to: ../results/scalability_results.json")

def generate_large_database(num_sequences=100):
    """
    Generate a large sequence database for testing
    
    Args:
        num_sequences: Number of sequences to generate
    """
    
    print(f"\nGenerating database with {num_sequences} random sequences...")
    
    # Generate sequences
    sequences = generate_random_sequences(
        num_sequences=num_sequences,
        min_length=50,
        max_length=500
    )
    
    # Save to file
    output_file = "../data/generated_database.txt"
    save_sequences_to_file(sequences, output_file)
    
    print(f"✅ Database generated successfully!")
    print(f"   Number of sequences: {len(sequences)}")
    print(f"   Average length: {sum(len(s) for s in sequences)/len(sequences):.0f} amino acids")
    print(f"   Saved to: {output_file}")


if __name__ == "__main__":
    # Run comprehensive benchmark
    run_comprehensive_benchmark()
    
    # Run scalability test
    test_scalability()
    
    # Option to generate larger database
    print("\n" + "="*80)
    response = input("Generate larger database for additional testing? (y/n): ")
    if response.lower() == 'y':
        num_seq = int(input("Number of sequences (default 100): ") or "100")
        generate_large_database(num_seq)