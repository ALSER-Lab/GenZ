#!/usr/bin/env python3
"""Reconstruct genome from N-location annotations and cleaned sequence."""

from pathlib import Path


def process_fasta_decompress(infile: Path, outfile: Path) -> None:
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

	parser = argparse.ArgumentParser(description='Decompress FASTA with N-blocks restored.')
	parser.add_argument('input', nargs='?', default='GCF_000001405.40_GRCh38.p14_genomic_File1.fna', help='Input annotated FASTA file')
	parser.add_argument('output', nargs='?', default='Regen_Genome.fna', help='Output reconstructed genome file')
	args = parser.parse_args()

	infile = Path(args.input)
	outfile = Path(args.output)

	process_fasta_decompress(infile, outfile)
	print(f'Wrote {outfile}')


if __name__ == '__main__':
	main()
