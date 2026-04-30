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
    parser.add_argument('output', nargs='?', default='/Users/anushkavenkatdas/Documents/GitHub/FASTA/Anushka/Compression/Regen_Genome_File1.fna', help='Output decompressed FASTA file')
    args = parser.parse_args()

    infile = Path(args.input)
    outfile = Path(args.output)

    reverse_hashtable = create_reverse_hashtable()
    decompress_fasta(infile, outfile, reverse_hashtable)
    print(f'Wrote {outfile}')


if __name__ == '__main__':
    main()
