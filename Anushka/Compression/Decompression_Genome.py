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
    """Decompress FASTA: use STAR and DONE as markers instead of ZX and ZY."""
    with infile.open('rb') as f, outfile.open('w') as w:
        def decode_bytes(byte_part, pad=0):
            seq = ''
            for b in byte_part:
                seq += reverse_hashtable.get(b, '')
            if pad > 0:
                seq = seq[:-pad]
            return seq

        while True:
            line = f.readline()
            if not line:
                break
            # Header
            if line.startswith(b'>NC_') or line.startswith(b'>NT_') or line.startswith(b'>NW_'):
                w.write(line.decode('utf-8').rstrip('\n') + '\n')
                # Write annotation lines immediately after header
                while True:
                    pos = f.tell()
                    ann_line = f.readline()
                    if not ann_line or not ann_line.startswith(b'#'):
                        if ann_line:
                            f.seek(pos)
                        break
                    w.write(ann_line.decode('utf-8').rstrip('\n') + '\n')
                continue
            # Sequence block start
            star_idx = line.find(b'STAR')
            if star_idx != -1:
                seq_bytes = bytearray()
                seq_bytes += line[star_idx+4:]
                done_idx = seq_bytes.find(b'DONE')
                while done_idx == -1:
                    next_line = f.readline()
                    if not next_line:
                        break
                    seq_bytes += next_line
                    done_idx = seq_bytes.find(b'DONE')
                if done_idx != -1:
                    seq_block = seq_bytes[:done_idx]
                    after_done = seq_bytes[done_idx+4:]
                    pad = 0
                    if b'PAD=' in after_done:
                        try:
                            pad_str = after_done.split(b'PAD=')[1].strip().decode('utf-8')
                            pad = int(pad_str)
                        except Exception:
                            pad = 0
                    # Decode this block and write as a single line
                    seq = decode_bytes(seq_block, pad)
                    w.write(seq + '\n')
                continue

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
    
    process_fasta_decompress_N(tempfile, outfile)
    print(f'Wrote {outfile}')

if __name__ == '__main__':
    main()
