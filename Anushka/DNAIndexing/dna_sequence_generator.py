import random

def generate_dna_sequence(length=1000):
    """
    Generate a random DNA sequence of specified length.
    Includes A, T, C, G nucleotides and randomly sized sequences of N.
    
    Args:
        length: Total length of the sequence (default 100)
    
    Returns:
        A string containing the DNA sequence
    """
    # Define the nucleotides
    nucleotides = ['A', 'T', 'C', 'G']
    sequence = []
    
    position = 0
    while position < length:
        # Randomly decide whether to add a standard nucleotide or an N sequence
        if random.random() < 0.8:  # 80% chance of standard nucleotide
            sequence.append(random.choice(nucleotides))
            position += 1
        else:
            # Add a random-sized sequence of N (between 1 and 5 characters)
            n_length = random.randint(1, min(5, length - position))
            sequence.extend(['N'] * n_length)
            position += n_length
    
    # If we exceeded the length, trim it
    return ''.join(sequence[:length])


def generate_fasta_file(filename, num_chromosomes=22):
    """
    Generate a FASTA-like file with chromosome headers and sequences.
    
    Args:
        filename: Output file name
        num_chromosomes: Number of chromosomes to generate (default 2)
    """
    with open(filename, 'w') as f:
        for i in range(1, num_chromosomes + 1):
            # Write header
            f.write(f'>chromosome{i}\n')
            # Write sequence
            sequence = generate_dna_sequence(1000)
            f.write(sequence + '\n')
    
    print(f"Generated {filename} with {num_chromosomes} chromosomes")


if __name__ == '__main__':
    generate_fasta_file('dna_sequences.fasta', num_chromosomes=22)
