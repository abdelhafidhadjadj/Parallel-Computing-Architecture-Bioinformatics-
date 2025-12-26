"""
Smith-Waterman Algorithm - Parallel Implementation using multiprocessing.Pool
Data parallelism approach for database search
Author: Hadjadj Abdelhafidh
Master 2 Bioinformatics - USTHB
"""

from multiprocessing import Pool, cpu_count
from smith_waterman_sequential import smith_waterman, recover_align_local


def align_single_sequence(args):
    """
    Worker function to align query with a single sequence
    This function will be executed in parallel by multiple processes
    
    Args:
        args (tuple): (query, sequence, sm, g, seq_index)
        
    Returns:
        tuple: (alignment_result, score, sequence, seq_index)
    """
    query, seq, sm, g, seq_index = args
    
    # Perform Smith-Waterman alignment
    al = smith_waterman(query, seq, sm, g)
    
    return (al, al[2], seq, seq_index)


def align_query_parallel_pool(query, sequences, sm, g, num_processes=None):
    """
    Parallel version using multiprocessing.Pool
    
    Strategy: Data Parallelism (SIMD model)
    - Each process aligns the query with different database sequences
    - Pool.map() distributes the work automatically
    - Results are collected and the best alignment is selected
    
    Args:
        query (str): Query sequence
        sequences (list): List of database sequences
        sm (dict): Substitution matrix
        g (int): Gap penalty
        num_processes (int): Number of parallel processes (default: CPU count)
        
    Returns:
        tuple: (best_alignment, best_score, best_sequence)
    """
    if num_processes is None:
        num_processes = cpu_count()
    
    # Prepare arguments for each worker
    # Each tuple contains: (query, sequence, sm, g, index)
    args_list = [(query, seq, sm, g, i) for i, seq in enumerate(sequences)]
    
    # Create process pool and distribute work
    with Pool(processes=num_processes) as pool:
        # pool.map() blocks until all results are ready
        results = pool.map(align_single_sequence, args_list)
    
    # Find the best alignment from all results
    best_score = 0
    best_seq = None
    best_al = None
    
    for al, score, seq, idx in results:
        if score > best_score:
            best_score = score
            best_seq = seq
            best_al = al
    
    # Recover the actual alignment
    if best_al is not None:
        best_alin = recover_align_local(best_al[0], best_al[1], query, best_seq)
    else:
        best_alin = ["", ""]
    
    return best_alin, best_score, best_seq


def align_query_parallel_pool_async(query, sequences, sm, g, num_processes=None):
    """
    Parallel version using multiprocessing.Pool with async mapping
    
    This version uses map_async which doesn't block the main process
    Useful when you want to do other work while alignments are running
    
    Args:
        query (str): Query sequence
        sequences (list): List of database sequences
        sm (dict): Substitution matrix
        g (int): Gap penalty
        num_processes (int): Number of parallel processes
        
    Returns:
        tuple: (best_alignment, best_score, best_sequence)
    """
    if num_processes is None:
        num_processes = cpu_count()
    
    # Prepare arguments
    args_list = [(query, seq, sm, g, i) for i, seq in enumerate(sequences)]
    
    # Create pool
    pool = Pool(processes=num_processes)
    
    # Launch async computation (non-blocking)
    results_async = pool.map_async(align_single_sequence, args_list)
    
    # Here you could do other work...
    # print("Alignments running in background...")
    
    # Block and wait for results when needed
    results = results_async.get()
    
    pool.close()
    pool.join()
    
    # Find best alignment
    best_score = 0
    best_seq = None
    best_al = None
    
    for al, score, seq, idx in results:
        if score > best_score:
            best_score = score
            best_seq = seq
            best_al = al
    
    if best_al is not None:
        best_alin = recover_align_local(best_al[0], best_al[1], query, best_seq)
    else:
        best_alin = ["", ""]
    
    return best_alin, best_score, best_seq


def align_query_parallel_chunked(query, sequences, sm, g, num_processes=None, chunksize=1):
    """
    Parallel version with manual chunk size control
    
    The chunksize parameter controls how many sequences each worker
    processes before returning results. Larger chunks reduce overhead
    but may cause load imbalance.
    
    Args:
        query (str): Query sequence
        sequences (list): List of database sequences
        sm (dict): Substitution matrix
        g (int): Gap penalty
        num_processes (int): Number of parallel processes
        chunksize (int): Number of tasks per chunk
        
    Returns:
        tuple: (best_alignment, best_score, best_sequence)
    """
    if num_processes is None:
        num_processes = cpu_count()
    
    args_list = [(query, seq, sm, g, i) for i, seq in enumerate(sequences)]
    
    with Pool(processes=num_processes) as pool:
        # Use chunksize to control task distribution
        results = pool.map(align_single_sequence, args_list, chunksize=chunksize)
    
    # Find best alignment
    best_score = 0
    best_seq = None
    best_al = None
    
    for al, score, seq, idx in results:
        if score > best_score:
            best_score = score
            best_seq = seq
            best_al = al
    
    if best_al is not None:
        best_alin = recover_align_local(best_al[0], best_al[1], query, best_seq)
    else:
        best_alin = ["", ""]
    
    return best_alin, best_score, best_seq