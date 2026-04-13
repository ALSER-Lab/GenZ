#!/usr/bin/env python3
"""Decompress FASTA sequence from 2-bit encoding back to original."""
"""Reconstruct genome from N-location annotations and cleaned sequence."""

from pathlib import Path

def create_reverse_hashtable():
    """Create reverse hashtable mapping byte values to 4-letter combinations."""
    bases = ['A', 'C', 'G', 'T']
    bit_map = {'A': '00', 'C': '01', 'G': '10', 'T': '11'}
    reverse_hashtable = {}
    for a in bases:
        for b in bases:
            for c in bases:
                for d in bases:
                    key = a + b + c + d
                    bits = bit_map[a] + bit_map[b] + bit_map[c] + bit_map[d]
                    value = int(bits, 2)
                    reverse_hashtable[value] = key
    return reverse_hashtable


def decompress_fasta(infile: Path, outfile: Path, reverse_hashtable):
    """Read compressed FASTA, decompress to original sequence."""
    with infile.open('rb') as f, outfile.open('w') as w:
        data = f.read()
        i = 0
        start_marker = b'ZX\n'
        end_marker = b'ZY\n'
        first_block = True
        while i < len(data):
            # Accumulate text until START
            text_start = i
            while i < len(data) - len(start_marker):
                if data[i:i+len(start_marker)] == start_marker:
                    break
                i += 1
            # Write accumulated text
            try:
                text = data[text_start:i].decode('utf-8')
            except UnicodeDecodeError:
                text = data[text_start:i].decode('utf-8', 'replace')
            if not first_block:
                w.write('\n')
            else:
                first_block = False
            w.write(text)

            if i >= len(data) - len(start_marker):
                break
            # Skip START
            i += len(start_marker)
            # Decompress until END
            seq_block = []
            while i < len(data) - len(end_marker):
                if data[i:i+len(end_marker)] == end_marker:
                    i += len(end_marker)
                    break
                byte = data[i]
                if byte in reverse_hashtable:
                    seq_block.append(reverse_hashtable[byte])
                i += 1
            # After ZY, read the padding count (as a line)
            pad_start = i
            while i < len(data) and data[i:i+1] != b'\n':
                i += 1
            pad_bytes = data[pad_start:i]
            try:
                pad = int(pad_bytes.decode('utf-8')) if pad_bytes else 0
            except Exception:
                pad = 0
            i += 1  # skip the newline
            # Join and remove padding
            seq_str = ''.join(seq_block)
            if pad > 0:
                seq_str = seq_str[:-pad]
            w.write(seq_str)


def process_fasta_N(infile: Path, outfile: Path) -> None:
	"""Read annotated FASTA, inject N-blocks at marked locations, write reconstructed genome."""
	with infile.open('r') as f, outfile.open('w') as w:
		lines = f.readlines()
		i = 0

		while i < len(lines):
			line = lines[i].rstrip('\n')

			# Check if this is a header line
			if line.startswith('>'):
				w.write(line + '\n')
				i += 1

				# Collect N-location annotations and sequence lines
				n_locations = []
				seq_lines = []

				while i < len(lines):
					line = lines[i].rstrip('\n')

					# Check if this is an N-location annotation
					if line.startswith('#'):
						# Parse format: #start,length
						parts = line[1:].strip().split(',')
						if len(parts) == 2:
							try:
								start = int(parts[0].strip())
								length = int(parts[1].strip())
								n_locations.append((start, length))
							except ValueError:
								pass
						i += 1
					elif line.startswith('>'):
						# Next header found, break and process accumulated data
						break
					else:
						# This is a sequence line
						seq_lines.append(line)
						i += 1

				# Reconstruct original sequence with N-blocks using merge approach
				print(f"\nHEADER: {lines[i-len(seq_lines)-len(n_locations)-1].strip() if seq_lines or n_locations else line}")
				print(f"N locations: {n_locations}")
				print(f"Cleaned sequence length: {len(''.join(seq_lines))}")
				print(f"Sum of N lengths: {sum(length for _, length in n_locations)}")

				cleaned_seq = ''.join(seq_lines)
				reconstructed = []
				seq_idx = 0
				n_idx = 0
				orig_len = len(cleaned_seq) + sum(length for _, length in n_locations)
				n_locations_sorted = sorted(n_locations)

				pos = 0
				error = False
				while pos < orig_len:
					if n_idx < len(n_locations_sorted) and pos == n_locations_sorted[n_idx][0]:
						# Insert N-block
						reconstructed.extend(['N'] * n_locations_sorted[n_idx][1])
						pos += n_locations_sorted[n_idx][1]
						n_idx += 1
					else:
						if seq_idx >= len(cleaned_seq):
							print(f"FIRST MISMATCH at position {pos} for header: {line}")
							error = True
							break
						reconstructed.append(cleaned_seq[seq_idx])
						seq_idx += 1
						pos += 1
				if not error and (seq_idx != len(cleaned_seq) or n_idx != len(n_locations_sorted)):
					print(f"Warning: Not all sequence or N annotations consumed. seq_idx={seq_idx}, cleaned_seq={len(cleaned_seq)}, n_idx={n_idx}, n_blocks={len(n_locations_sorted)}")
				# Join and write as 80-char lines
				full_seq = ''.join(reconstructed)
				for j in range(0, len(full_seq), 80):
					w.write(full_seq[j:j+80] + '\n')
			else:
				i += 1
                        

def main():
    import argparse

    parser = argparse.ArgumentParser(description='Decompress FASTA from 2-bit encoding.')
    parser.add_argument('input', nargs='?', default='/Users/anushkavenkatdas/Documents/GitHub/FASTA/Anushka/Compression/GCF_000001405.40_GRCh38.p14_genomic_File2.fna', help='Input compressed file')
    parser.add_argument('tempfile', nargs='?', default='/Users/anushkavenkatdas/Documents/GitHub/FASTA/Anushka/Compression/Regen_Genome_File1.fna', help='Output decompressed FASTA file')
    parser.add_argument('output', nargs='?', default='/Users/anushkavenkatdas/Documents/GitHub/FASTA/Anushka/Compression/Regen_Genome.fna', help='Output reconstructed genome file')
    args = parser.parse_args()

    infile = Path(args.input)
    tempfile = Path(args.tempfile)
    outfile = Path(args.output)

    reverse_hashtable = create_reverse_hashtable()
    decompress_fasta(infile, tempfile, reverse_hashtable)
    print(f'Wrote {tempfile}')
    
    process_fasta_N(tempfile, outfile)
    print(f'Wrote {outfile}')

if __name__ == '__main__':
    main()
