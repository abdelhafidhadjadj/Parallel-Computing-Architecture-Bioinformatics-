"""
Smith-Waterman Algorithm - Parallel Implementation using Process and Queue
Producer-Consumer pattern with multiprocessing
Author: Hadjadj Abdelhafidh
Master 2 Bioinformatics - USTHB
"""

from multiprocessing import Process, Queue, Manager, cpu_count
from smith_waterman_sequential import smith_waterman, recover_align_local
import queue


def producer_task(sequence_queue, sequences):
    """
    Producer: Put sequences into the queue for workers to process
    
    Args:
        sequence_queue (Queue): Multiprocessing queue
        sequences (list): List of sequences to distribute
    """
    for idx, seq in enumerate(sequences):
        sequence_queue.put((seq, idx))
    
    # Signal end of sequences (one sentinel per worker)
    for _ in range(cpu_count()):
        sequence_queue.put(None)


def consumer_task(sequence_queue, result_dict, query, sm, g):
    """
    Consumer: Process sequences from queue and store results
    
    Args:
        sequence_queue (Queue): Queue containing sequences to process
        result_dict (dict): Shared dictionary for results
        query (str): Query sequence
        sm (dict): Substitution matrix
        g (int): Gap penalty
    """
    while True:
        try:
            # Get sequence from queue with timeout
            item = sequence_queue.get(timeout=0.1)
            
            # Check for sentinel (end signal)
            if item is None:
                break
            
            seq, idx = item
            
            # Perform alignment
            al = smith_waterman(query, seq, sm, g)
            
            # Store result in shared dictionary
            result_dict[idx] = {
                'alignment': al,
                'score': al[2],
                'sequence': seq
            }
            
        except queue.Empty:
            continue


def align_query_parallel_queue(query, sequences, sm, g, num_processes=None):
    """
    Parallel implementation using Producer-Consumer pattern
    
    Strategy:
    - One producer puts sequences into a queue
    - Multiple consumer processes take sequences from queue
    - Each consumer performs Smith-Waterman alignment
    - Results are stored in a shared dictionary
    
    Args:
        query (str): Query sequence
        sequences (list): List of database sequences
        sm (dict): Substitution matrix
        g (int): Gap penalty
        num_processes (int): Number of worker processes
        
    Returns:
        tuple: (best_alignment, best_score, best_sequence)
    """
    if num_processes is None:
        num_processes = cpu_count()
    
    # Create manager for shared objects
    manager = Manager()
    sequence_queue = manager.Queue()
    result_dict = manager.dict()
    
    # Create and start producer
    producer = Process(target=producer_task, args=(sequence_queue, sequences))
    producer.start()
    
    # Create and start consumers
    consumers = []
    for _ in range(num_processes):
        consumer = Process(
            target=consumer_task,
            args=(sequence_queue, result_dict, query, sm, g)
        )
        consumer.start()
        consumers.append(consumer)
    
    # Wait for all processes to complete
    producer.join()
    for consumer in consumers:
        consumer.join()
    
    # Find best alignment from results
    best_score = 0
    best_seq = None
    best_al = None
    
    for idx in result_dict:
        result = result_dict[idx]
        if result['score'] > best_score:
            best_score = result['score']
            best_seq = result['sequence']
            best_al = result['alignment']
    
    # Recover alignment
    if best_al is not None:
        best_alin = recover_align_local(best_al[0], best_al[1], query, best_seq)
    else:
        best_alin = ["", ""]
    
    return best_alin, best_score, best_seq


def worker_task_simple(sequences_chunk, query, sm, g, result_queue):
    """
    Simple worker that processes a chunk of sequences
    
    Args:
        sequences_chunk (list): Chunk of sequences to process
        query (str): Query sequence
        sm (dict): Substitution matrix
        g (int): Gap penalty
        result_queue (Queue): Queue to put results
    """
    local_best_score = 0
    local_best_seq = None
    local_best_al = None
    
    for seq in sequences_chunk:
        al = smith_waterman(query, seq, sm, g)
        if al[2] > local_best_score:
            local_best_score = al[2]
            local_best_seq = seq
            local_best_al = al
    
    # Put local best result in queue
    result_queue.put({
        'score': local_best_score,
        'sequence': local_best_seq,
        'alignment': local_best_al
    })


def align_query_parallel_simple(query, sequences, sm, g, num_processes=None):
    """
    Simplified parallel implementation
    Divide sequences into chunks and process each chunk in a separate process
    
    Args:
        query (str): Query sequence
        sequences (list): List of database sequences
        sm (dict): Substitution matrix
        g (int): Gap penalty
        num_processes (int): Number of processes
        
    Returns:
        tuple: (best_alignment, best_score, best_sequence)
    """
    if num_processes is None:
        num_processes = cpu_count()
    
    # Divide sequences into chunks
    chunk_size = len(sequences) // num_processes
    if chunk_size == 0:
        chunk_size = 1
    
    chunks = []
    for i in range(0, len(sequences), chunk_size):
        chunks.append(sequences[i:i + chunk_size])
    
    # Create result queue
    result_queue = Queue()
    
    # Create and start processes
    processes = []
    for chunk in chunks:
        if len(chunk) > 0:
            p = Process(
                target=worker_task_simple,
                args=(chunk, query, sm, g, result_queue)
            )
            p.start()
            processes.append(p)
    
    # Wait for all processes
    for p in processes:
        p.join()
    
    # Collect results and find best
    best_score = 0
    best_seq = None
    best_al = None
    
    while not result_queue.empty():
        result = result_queue.get()
        if result['score'] > best_score:
            best_score = result['score']
            best_seq = result['sequence']
            best_al = result['alignment']
    
    # Recover alignment
    if best_al is not None:
        best_alin = recover_align_local(best_al[0], best_al[1], query, best_seq)
    else:
        best_alin = ["", ""]
    
    return best_alin, best_score, best_seq