#!/usr/bin/env python3
"""Extract N-runs in FASTA and write cleaned sequence with N location annotations."""
"""Compress FASTA sequence using 2-bit encoding for A,C,G,T combinations."""

from email import parser
from pathlib import Path
import tempfile

def normal_base(c: str) -> bool:
	"""Return True if character is an unambiguous base for output."""
	return c in 'ACGTacgt'


def is_n(c: str) -> bool:
	"""Return True if character is an ambiguous N base."""
	return c in 'Nn'

"""Extract N-runs in FASTA and write cleaned sequence with N location annotations."""
def process_fasta(infile: Path, outfile: Path) -> None:
	"""Read FASTA, extract N locations, and write filtered output."""
	with infile.open('r') as f, outfile.open('w') as w:
		header = None
		seq_parts = []

		def flush_block(header, seq_parts):
			if header is None:
				return
			seq = ''.join(s.strip() for s in seq_parts)
			n_locations = []
			i = 0
			while i < len(seq):
				if is_n(seq[i]):
					start = i
					while i < len(seq) and is_n(seq[i]):
						i += 1
					end = i
					length = end - start
					n_locations.append((start, length))
				else:
					i += 1

			w.write(header)
			if not header.endswith('\n'):
				w.write('\n')
			for st, en in n_locations:
				w.write(f"#{st},{en}\n")

			filtered = ''.join(c.upper() for c in seq if normal_base(c))
			for j in range(0, len(filtered), 80):
				w.write(filtered[j:j+80] + '\n')

		for line in f:
			if line.startswith('>'):
				if header is not None:
					flush_block(header, seq_parts)
				header = line.rstrip('\n')
				seq_parts = []
			else:
				seq_parts.append(line.strip())

		if header is not None:
			flush_block(header, seq_parts)


def create_hashtable():
    """Create hashtable mapping 4-letter combinations to byte values."""
    bases = ['A', 'C', 'G', 'T']
    bit_map = {'A': '00', 'C': '01', 'G': '10', 'T': '11'}
    hashtable = {}
    for a in bases:
        for b in bases:
            for c in bases:
                for d in bases:
                    key = a + b + c + d
                    bits = bit_map[a] + bit_map[b] + bit_map[c] + bit_map[d]
                    value = int(bits, 2)
                    hashtable[key] = value
    return hashtable

"""Compress FASTA sequence using 2-bit encoding for A,C,G,T combinations."""
def compress_fasta(infile: Path, outfile: Path, hashtable):
    """Read FASTA, compress ACTG sequences to 2-bit encoding."""
    with infile.open('r') as f, outfile.open('wb') as w:
        for line in f:
            if line.startswith('>') or line.startswith('#'):
                # Write header as UTF-8 bytes
                w.write(line.encode('utf-8'))
            else:
                seq = line.strip()
                compressed = []
                pad_counts = []
                # Process sequence in blocks of 4
                for i in range(0, len(seq), 4):
                    chunk = seq[i:i+4]
                    pad = 0
                    if len(chunk) < 4:
                        pad = 4 - len(chunk)
                        chunk += 'T' * pad
                    if all(c in 'ACGT' for c in chunk):
                        byte = hashtable[chunk]
                        compressed.append(byte)
                        pad_counts.append(pad)
                # Split compressed into blocks
                block_size = 1000  # bytes per block
                for j in range(0, len(compressed), block_size):
                    block = compressed[j:j+block_size]
                    block_pads = pad_counts[j:j+block_size]
                    w.write(b'ZX\n')
                    w.write(bytes(block))
                    w.write(b'ZY\n')
                    # Write padding count for the last chunk in this block
                    pad = block_pads[-1] if block_pads else 0
                    w.write(str(pad).encode('utf-8') + b'\n')

def main():
	import argparse

	parser = argparse.ArgumentParser(description='Extract N-runs from FASTA and remove Ns. and Compress FASTA with 2-bit encoding.')
	parser.add_argument('input', nargs='?', default='/Users/anushkavenkatdas/Documents/GitHub/FASTA/Anushka/Compression/GCF_000001405.40_GRCh38.p14_genomic.fna', help='Input FASTA file (default: test.fna)')
	parser.add_argument('tempfile', nargs='?', default='/Users/anushkavenkatdas/Documents/GitHub/FASTA/Anushka/Compression/GCF_000001405.40_GRCh38.p14_genomic_File1.fna', help='Output FASTA file (default: test_File1.fna)')
	parser.add_argument('output', nargs='?', default='/Users/anushkavenkatdas/Documents/GitHub/FASTA/Anushka/Compression/GCF_000001405.40_GRCh38.p14_genomic_File2.fna', help='Output compressed file')
	args = parser.parse_args()

	infile = Path(args.input)
	tempfile = Path(args.tempfile)
	outfile = Path(args.output)

	process_fasta(infile, tempfile)
	print(f'Wrote {tempfile}')
	hashtable = create_hashtable()
	compress_fasta(tempfile, outfile, hashtable)
	print(f'Wrote {outfile}')

if __name__ == '__main__':
	main()

