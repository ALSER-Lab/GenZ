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
