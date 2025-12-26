"""
Smith-Waterman Algorithm - Sequential Implementation
Local sequence alignment using dynamic programming
Author: Hadjadj Abdelhafidh
Master 2 Bioinformatics - USTHB
"""

from utils import score_pos, max3t, max_mat


def smith_waterman(seq1, seq2, sm, g):
    """
    Smith-Waterman algorithm for local sequence alignment
    
    This algorithm uses dynamic programming to find the optimal local alignment
    between two sequences. It creates two matrices:
    - S: Score matrix
    - T: Traceback matrix (stores the direction of optimal path)
    
    Time Complexity: O(m * n) where m = len(seq1), n = len(seq2)
    Space Complexity: O(m * n) for storing the matrices
    
    Args:
        seq1 (str): First sequence
        seq2 (str): Second sequence
        sm (dict): Substitution matrix (e.g., BLOSUM62)
        g (int): Gap penalty (negative value)
        
    Returns:
        tuple: (S, T, maxscore)
            - S: Score matrix
            - T: Traceback matrix
            - maxscore: Maximum alignment score
    """
    # Initialize matrices with first row and column as 0
    S = [[0]]
    T = [[0]]
    maxscore = 0
    
    # Initialize first row
    for j in range(1, len(seq2) + 1):
        S[0].append(0)
        T[0].append(0)
    
    # Initialize first column
    for i in range(1, len(seq1) + 1):
        S.append([0])
        T.append([0])
    
    # Fill the matrices using dynamic programming
    for i in range(len(seq1)):
        for j in range(len(seq2)):
            # Calculate three possible scores:
            # s1: diagonal (match/mismatch)
            # s2: from top (gap in seq2)
            # s3: from left (gap in seq1)
            s1 = S[i][j] + score_pos(seq1[i], seq2[j], sm, g)
            s2 = S[i][j+1] + g
            s3 = S[i+1][j] + g
            
            # Take maximum of the three scores or 0 (local alignment)
            b = max(s1, s2, s3)
            
            if b <= 0:
                # No positive score: restart alignment
                S[i+1].append(0)
                T[i+1].append(0)
            else:
                # Store score and traceback direction
                S[i+1].append(b)
                T[i+1].append(max3t(s1, s2, s3))
                
                # Update maximum score
                if b > maxscore:
                    maxscore = b
    
    return (S, T, maxscore)


def recover_align_local(S, T, seq1, seq2):
    """
    Recover the actual alignment from the traceback matrix
    
    Args:
        S (list): Score matrix from Smith-Waterman
        T (list): Traceback matrix from Smith-Waterman
        seq1 (str): First sequence
        seq2 (str): Second sequence
        
    Returns:
        list: Two aligned sequences with gaps represented as '-'
    """
    res = ["", ""]
    
    # Start from maximum score position
    i, j = max_mat(S)
    
    # Traceback until we hit a 0 score
    while T[i][j] > 0:
        if T[i][j] == 1:
            # Diagonal: match/mismatch
            res[0] = seq1[i-1] + res[0]
            res[1] = seq2[j-1] + res[1]
            i -= 1
            j -= 1
        elif T[i][j] == 3:
            # From left: gap in seq1
            res[0] = "-" + res[0]
            res[1] = seq2[j-1] + res[1]
            j -= 1
        elif T[i][j] == 2:
            # From top: gap in seq2
            res[0] = seq1[i-1] + res[0]
            res[1] = "-" + res[1]
            i -= 1
    
    return res


def align_query(query, sequences, sm, g):
    """
    Align a query sequence against a list of sequences
    Find the best matching sequence from the database
    
    This is the function that will be parallelized!
    
    Args:
        query (str): Query sequence
        sequences (list): List of database sequences
        sm (dict): Substitution matrix
        g (int): Gap penalty
        
    Returns:
        tuple: (best_alignment, best_score, best_sequence)
    """
    best_score = 0
    best_seq = None
    best_al = None
    
    # Sequential iteration through all sequences
    # This is the bottleneck that we will parallelize
    for seq in sequences:
        al = smith_waterman(query, seq, sm, g)
        if al[2] > best_score:
            best_score = al[2]
            best_seq = seq
            best_al = al
    
    if best_al is not None:
        best_alin = recover_align_local(best_al[0], best_al[1], query, best_seq)
    else:
        best_alin = ["", ""]
    
    return best_alin, best_score, best_seq


def test_smith_waterman():
    """
    Test function for Smith-Waterman algorithm
    """
    from utils import read_submat_file, print_mat
    
    # Read substitution matrix
    sm = read_submat_file("../data/blosum62.mat")
    
    # Test sequences
    seq1 = "HGWAG"
    seq2 = "PHSWG"
    
    # Run Smith-Waterman
    res = smith_waterman(seq1, seq2, sm, -8)
    S = res[0]
    T = res[1]
    
    print("Score of optimal alignment:", res[2])
    print("\nScore Matrix:")
    print_mat(S)
    print("\nTraceback Matrix:")
    print_mat(T)
    
    # Recover alignment
    alinL = recover_align_local(S, T, seq1, seq2)
    print("\nAlignment:")
    print(alinL[0])
    print(alinL[1])


if __name__ == "__main__":
    test_smith_waterman()