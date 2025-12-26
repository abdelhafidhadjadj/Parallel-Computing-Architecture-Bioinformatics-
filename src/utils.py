"""
Utility functions for sequence alignment project
Author: Hadjadj Abdelhafidh
Master 2 Bioinformatics - USTHB
"""

def read_submat_file(filename):
    """
    Read a substitution matrix file (like BLOSUM62)
    
    Args:
        filename (str): Path to substitution matrix file
        
    Returns:
        dict: Substitution matrix as nested dictionary
    """
    sm = {}
    with open(filename, 'r') as f:
        lines = f.readlines()
        
    # First line contains amino acid letters
    aa_letters = lines[0].split()
    
    # Read the matrix values
    for i in range(1, len(lines)):
        line = lines[i].split()
        aa1 = line[0]
        sm[aa1] = {}
        for j in range(len(aa_letters)):
            aa2 = aa_letters[j]
            sm[aa1][aa2] = int(line[j+1])
    
    return sm


def convert_fasta_to_simple(fasta_file, output_file):
    """
    Convert FASTA format to simple format (one sequence per line)
    
    FASTA format:
        >sp|P12345|PROT_HUMAN Protein name
        MKTAYIAKQRQISFVK...
        SHFSRQLEERLGLIEV...
        >sp|P67890|PROT2_HUMAN Protein name 2
        ARTKQTARKSTGGKAP...
    
    Simple format:
        MKTAYIAKQRQISFVKSHFSRQLEERLGLIEV...
        ARTKQTARKSTGGKAP...
    
    Args:
        fasta_file (str): Path to input FASTA file
        output_file (str): Path to output simple format file
        
    Returns:
        int: Number of sequences converted
    """
    sequences = []
    current_seq = ''
    
    # Read FASTA file
    with open(fasta_file, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                # New sequence header
                if current_seq:
                    sequences.append(current_seq)
                    current_seq = ''
            else:
                # Sequence data
                current_seq += line
        
        # Add last sequence
        if current_seq:
            sequences.append(current_seq)
    
    # Write to simple format
    with open(output_file, 'w') as f:
        for seq in sequences:
            f.write(seq + '\n')
    
    # Print statistics
    if sequences:
        lengths = [len(s) for s in sequences]
        print(f"✅ Conversion réussie!")
        print(f"   Nombre de séquences: {len(sequences)}")
        print(f"   Longueur moyenne: {sum(lengths)/len(lengths):.0f} acides aminés")
        print(f"   Plus courte: {min(lengths)} AA")
        print(f"   Plus longue: {max(lengths)} AA")
        print(f"   Fichier de sortie: {output_file}")
    
    return len(sequences)



def score_pos(aa1, aa2, sm, gap):
    """
    Calculate score for aligning two amino acids or gap
    
    Args:
        aa1 (str): First amino acid
        aa2 (str): Second amino acid
        sm (dict): Substitution matrix
        gap (int): Gap penalty
        
    Returns:
        int: Alignment score
    """
    if aa1 == "-" or aa2 == "-":
        return gap
    else:
        return sm[aa1][aa2]


def max3t(v1, v2, v3):
    """
    Return index of maximum value among three values
    
    Args:
        v1, v2, v3: Three values to compare
        
    Returns:
        int: 1 for v1, 2 for v2, 3 for v3
    """
    if v1 > v2:
        if v1 > v3:
            return 1
        else:
            return 3
    else:
        if v2 > v3:
            return 2
        else:
            return 3


def print_mat(mat):
    """
    Print a matrix in readable format
    
    Args:
        mat (list): 2D matrix to print
    """
    for row in mat:
        print(" ".join([str(cell).rjust(4) for cell in row]))


def max_mat(mat):
    """
    Find maximum value position in matrix
    
    Args:
        mat (list): 2D matrix
        
    Returns:
        tuple: (row, col) of maximum value
    """
    maxval = mat[0][0]
    maxrow = 0
    maxcol = 0
    
    for i in range(len(mat)):
        for j in range(len(mat[i])):
            if mat[i][j] > maxval:
                maxval = mat[i][j]
                maxrow = i
                maxcol = j
    
    return (maxrow, maxcol)


def read_sequences_from_file(filename):
    """
    Read sequences from a text file (one sequence per line)
    
    Args:
        filename (str): Path to sequences file
        
    Returns:
        list: List of sequences
    """
    sequences = []
    with open(filename, 'r') as f:
        for line in f:
            seq = line.strip()
            if seq:  # Skip empty lines
                sequences.append(seq)
    return sequences


def generate_random_sequences(num_sequences, min_length=50, max_length=200):
    """
    Generate random protein sequences for testing
    
    Args:
        num_sequences (int): Number of sequences to generate
        min_length (int): Minimum sequence length
        max_length (int): Maximum sequence length
        
    Returns:
        list: List of random sequences
    """
    import random
    amino_acids = "ARNDCEQGHILKMFPSTWYV"
    sequences = []
    
    for _ in range(num_sequences):
        length = random.randint(min_length, max_length)
        seq = ''.join(random.choice(amino_acids) for _ in range(length))
        sequences.append(seq)
    
    return sequences


def save_sequences_to_file(sequences, filename):
    """
    Save sequences to a text file
    
    Args:
        sequences (list): List of sequences
        filename (str): Output file path
    """
    with open(filename, 'w') as f:
        for seq in sequences:
            f.write(seq + '\n')