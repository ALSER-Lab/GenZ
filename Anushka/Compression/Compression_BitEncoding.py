#!/usr/bin/env python3
"""Compress FASTA sequence using 2-bit encoding for A,C,G,T combinations."""

from pathlib import Path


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

    parser = argparse.ArgumentParser(description='Compress FASTA with 2-bit encoding.')
    parser.add_argument('input', nargs='?', default='GCF_000001405.40_GRCh38.p14_genomic_File1.fna', help='Input FASTA file')
    parser.add_argument('output', nargs='?', default='GCF_000001405.40_GRCh38.p14_genomic_File2.fna', help='Output compressed file')
    args = parser.parse_args()

    infile = Path(args.input)
    outfile = Path(args.output)

    hashtable = create_hashtable()
    compress_fasta(infile, outfile, hashtable)
    print(f'Wrote {outfile}')


if __name__ == '__main__':
    main()
