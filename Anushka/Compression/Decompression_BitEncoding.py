#!/usr/bin/env python3
"""Decompress FASTA sequence from 2-bit encoding back to original."""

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


def main():
    import argparse

    parser = argparse.ArgumentParser(description='Decompress FASTA from 2-bit encoding.')
    parser.add_argument('input', nargs='?', default='GCF_000001405.40_GRCh38.p14_genomic_File2.fna', help='Input compressed file')
    parser.add_argument('output', nargs='?', default='Regen_Genome_File1.fna', help='Output decompressed FASTA file')
    args = parser.parse_args()

    infile = Path(args.input)
    outfile = Path(args.output)

    reverse_hashtable = create_reverse_hashtable()
    decompress_fasta(infile, outfile, reverse_hashtable)
    print(f'Wrote {outfile}')


if __name__ == '__main__':
    main()
