#!/usr/bin/env python3
"""Decompress FASTA sequence from 2-bit encoding back to original."""
"""Reconstruct genome from N-location annotations and cleaned sequence."""

from pathlib import Path

def process_fasta_decompress_N(infile: Path, outfile: Path) -> None:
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

				# Collect ambiguous base annotations and sequence lines
				annotations = []
				seq_lines = []

				while i < len(lines):
					line = lines[i].rstrip('\n')

					# Check if this is an ambiguous base annotation
					if line.startswith('#'):
						# Parse format: #char,start,length
						parts = line[1:].strip().split(',')
						if len(parts) == 3:
							char = parts[0].strip()
							try:
								start = int(parts[1].strip())
								length = int(parts[2].strip())
								annotations.append((char, start, length))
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

				# Reconstruct original sequence with ambiguous blocks using merge approach
				cleaned_seq = ''.join(seq_lines)
				reconstructed = []
				seq_idx = 0
				ann_idx = 0
				orig_len = len(cleaned_seq) + sum(length for _, _, length in annotations)
				annotations_sorted = sorted(annotations, key=lambda x: x[1])

				pos = 0
				error = False
				while pos < orig_len:
					if ann_idx < len(annotations_sorted) and pos == annotations_sorted[ann_idx][1]:
						# Insert ambiguous block
						char, _, length = annotations_sorted[ann_idx]
						reconstructed.extend([char] * length)
						pos += length
						ann_idx += 1
					else:
						if seq_idx >= len(cleaned_seq):
							print(f"FIRST MISMATCH at position {pos} for header: {line}")
							error = True
							break
						reconstructed.append(cleaned_seq[seq_idx])
						seq_idx += 1
						pos += 1
				if not error and (seq_idx != len(cleaned_seq) or ann_idx != len(annotations_sorted)):
					print(f"Warning: Not all sequence or ambiguous annotations consumed. seq_idx={seq_idx}, cleaned_seq={len(cleaned_seq)}, ann_idx={ann_idx}, n_blocks={len(annotations_sorted)}")
				# Join and write as 80-char lines
				full_seq = ''.join(reconstructed)
				for j in range(0, len(full_seq), 80):
					w.write(full_seq[j:j+80] + '\n')
			else:
				i += 1                        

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


def decompress_fasta(infile: Path, outfile: Path, reverse_hashtable, line_length=80):
    """Decompress FASTA: header, annotation(s), PAD and LEN, then binary block. Use only '>' as header and LEN to determine sequence length."""
    with infile.open('rb') as f, outfile.open('w') as w:
        def decode_bytes(byte_part):
            seq = ''
            for b in byte_part:
                seq += reverse_hashtable.get(b, '')
            return seq

        while True:
            line = f.readline()
            if not line:
                break
            # Header
            if line.startswith(b'>'):
                w.write(line.decode('utf-8').rstrip('\n') + '\n')
                # Write annotation lines immediately after header
                ann_lines = []
                while True:
                    pos = f.tell()
                    ann_line = f.readline()
                    if not ann_line:
                        break
                    if ann_line.startswith(b'#'):
                        ann_lines.append(ann_line.decode('utf-8').rstrip('\n'))
                    else:
                        f.seek(pos)
                        break
                for ann in ann_lines:
                    w.write(ann + '\n')
                # After header/annotations, expect PAD and LEN line
                pad_len_line = f.readline()
                if not pad_len_line or not pad_len_line.startswith(b'PAD='):
                    break
                pad = 0
                seq_len = None
                try:
                    # Example: PAD=2 LEN=12345\n
                    pad_len_str = pad_len_line.decode('utf-8').strip()
                    pad_part, len_part = pad_len_str.split()
                    pad = int(pad_part.split('=')[1])
                    seq_len = int(len_part.split('=')[1])
                except Exception:
                    pad = 0
                    seq_len = None
                # Read exactly the number of bytes needed to decode seq_len bases
                # Each byte encodes 4 bases
                if seq_len is not None:
                    num_bytes = (seq_len + 3) // 4
                    seq_bytes = f.read(num_bytes)
                    # Remove trailing newline if present
                    if seq_bytes and seq_bytes[-1] == 0x0A:
                        seq_bytes = seq_bytes[:-1]
                    seq = decode_bytes(seq_bytes)
                    seq = seq[:seq_len]
                    for i in range(0, len(seq), 80):
                        w.write(seq[i:i+80] + '\n')
                else:
                    # Fallback: read until next header if LEN is missing
                    seq_bytes = bytearray()
                    while True:
                        pos = f.tell()
                        next_line = f.readline()
                        if not next_line or next_line.startswith(b'>'):
                            if next_line:
                                f.seek(pos)
                            break
                        seq_bytes += next_line.rstrip(b'\n')
                    seq = decode_bytes(seq_bytes)
                    if pad > 0:
                        seq = seq[:-(pad)]
                    for i in range(0, len(seq), 80):
                        w.write(seq[i:i+80] + '\n')

def main():
    import argparse

    parser = argparse.ArgumentParser(description='Decompress FASTA from 2-bit encoding.')
    parser.add_argument('input', nargs='?', default='/Users/anushkavenkatdas/Documents/GitHub/FASTA/Anushka/Compression/GCF_000001405.40_GRCh38.p14_genomic_FileNM.fna', help='Input compressed file')
    parser.add_argument('tempfile', nargs='?', default='/Users/anushkavenkatdas/Documents/GitHub/FASTA/Anushka/Compression/Regen_Genome_File1.fna', help='Output decompressed FASTA file')
    parser.add_argument('output', nargs='?', default='/Users/anushkavenkatdas/Documents/GitHub/FASTA/Anushka/Compression/Regen_Genome.fna', help='Output reconstructed genome file')
    args = parser.parse_args()

    infile = Path(args.input)
    tempfile = Path(args.tempfile)
    outfile = Path(args.output)

    reverse_hashtable = create_reverse_hashtable()
    decompress_fasta(infile, tempfile, reverse_hashtable)
    print(f'Wrote {tempfile}')
    
    process_fasta_decompress_N(tempfile, outfile)
    print(f'Wrote {outfile}')

if __name__ == '__main__':
    main()
