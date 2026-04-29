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
    """Decompress FASTA: header, annotation(s), PAD, then binary block. Decode, trim padding, output 80-char lines."""
    with infile.open('rb') as f, outfile.open('w') as w:
        def decode_bytes(byte_part):
            seq = ''
            for b in byte_part:
                seq += reverse_hashtable.get(b, '')
            return seq

        def read_until_header(f):
            header_patterns = [b'>NC_', b'>NT_', b'>NW_']
            buf = bytearray()
            while True:
                b = f.read(1)
                if not b:
                    break
                buf.append(b[0])
                # Check for header pattern at the end of buffer
                for pat in header_patterns:
                    if buf[-len(pat):] == pat:
                        # Remove header from buffer, seek back
                        buf = buf[:-len(pat)]
                        f.seek(-len(pat), 1)
                        # If the last byte before the header is a newline, remove it
                        if buf and buf[-1] == 0x0A:
                            buf = buf[:-1]
                        return buf
            # If the last byte is a newline at EOF, remove it
            if buf and buf[-1] == 0x0A:
                buf = buf[:-1]
            return buf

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
                # After header/annotations, expect PAD line
                pad_line = f.readline()
                if not pad_line or not pad_line.startswith(b'PAD='):
                    break
                try:
                    pad = int(pad_line[4:].strip())
                except Exception:
                    pad = 0
                # Read all bytes until next header pattern or EOF
                seq_bytes = read_until_header(f)
                # Decode, trim padding, and write in 80-char lines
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
