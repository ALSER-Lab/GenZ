import re

def analyze_dna_sequence(sequence):
    """
    Analyze a DNA sequence and extract statistics.
    
    Args:
        sequence: A string containing the DNA sequence.
    
    Returns:
        A dictionary with analysis results
    """
    analysis = {
        'A_count': sequence.count('A'),
        'T_count': sequence.count('T'),
        'C_count': sequence.count('C'),
        'G_count': sequence.count('G'),
        'N_sequences': []
    }
    
    # Find all N sequences and their locations
    for match in re.finditer(r'N+', sequence):
        analysis['N_sequences'].append({
            'start': match.start(),
            'end': match.end(),
            'size': match.end() - match.start(),
            'sequence': match.group()
        })
    
    return analysis


def read_fasta_file(filename):
    """
    Read a FASTA file and return a list of (header, sequence) tuples.
    
    Args:
        filename: Input FASTA file name
    
    Returns:
        List of (header, sequence) tuples
    """
    sequences = []
    current_header = None
    current_sequence = []
    
    with open(filename, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                # Save previous sequence if exists
                if current_header is not None:
                    sequences.append((current_header, ''.join(current_sequence)))
                current_header = line
                current_sequence = []
            else:
                current_sequence.append(line)
        
        # Don't forget the last sequence
        if current_header is not None:
            sequences.append((current_header, ''.join(current_sequence)))
    
    return sequences


def generate_analysis_report(input_file, output_file):
    """
    Read DNA sequences from input file and generate an analysis report.
    
    Args:
        input_file: Input FASTA file name
        output_file: Output analysis file name
    """
    sequences = read_fasta_file(input_file)
    
    with open(output_file, 'w') as f:
        for header, sequence in sequences:
            # Write chromosome header
            f.write(f'{header}\n')
            
            # Analyze the sequence
            analysis = analyze_dna_sequence(sequence)
            
            # Write nucleotide counts
            f.write(f'A count: {analysis["A_count"]}\n')
            f.write(f'T count: {analysis["T_count"]}\n')
            f.write(f'C count: {analysis["C_count"]}\n')
            f.write(f'G count: {analysis["G_count"]}\n')
            
            # Write N sequences information
            f.write(f'Number of N sequences: {len(analysis["N_sequences"])}\n')
            
            if analysis['N_sequences']:
                f.write('N sequences details:\n')
                for i, n_seq in enumerate(analysis['N_sequences'], 1):
                    f.write(f'  N sequence {i}: Location {n_seq["start"]}-{n_seq["end"]}, Size {n_seq["size"]}\n')
            
            # Add blank line between chromosomes
            f.write('\n')
    
    print(f"Analysis report generated: {output_file}")


if __name__ == '__main__':
    generate_analysis_report('dna_sequences.fasta', 'dna_analysis_report.txt')
