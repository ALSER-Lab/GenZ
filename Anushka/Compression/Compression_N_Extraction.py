#!/usr/bin/env python3
"""Extract N-runs in FASTA and write cleaned sequence with N location annotations."""

from pathlib import Path


def normal_base(c: str) -> bool:
	"""Return True if character is an unambiguous base for output."""
	return c in 'ACGTacgt'


def is_n(c: str) -> bool:
	"""Return True if character is an ambiguous N base."""
	return c in 'Nn'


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
			for j in range(0, len(filtered), 60):
				w.write(filtered[j:j+60] + '\n')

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


def main():
	import argparse

	parser = argparse.ArgumentParser(description='Extract N-runs from FASTA and remove Ns.')
	parser.add_argument('input', nargs='?', default='/Users/anushkavenkatdas/Documents/GitHub/FASTA/Anushka/Compression/GCF_000001405.40_GRCh38.p14_genomic.fna', help='Input FASTA file (default: test.fna)')
	parser.add_argument('output', nargs='?', default='/Users/anushkavenkatdas/Documents/GitHub/FASTA/Anushka/Compression/GCF_000001405.40_GRCh38.p14_genomic_File1.fna', help='Output FASTA file (default: test_File1.fna)')
	args = parser.parse_args()

	infile = Path(args.input)
	outfile = Path(args.output)

	process_fasta(infile, outfile)
	print(f'Wrote {outfile}')


if __name__ == '__main__':
	main()

