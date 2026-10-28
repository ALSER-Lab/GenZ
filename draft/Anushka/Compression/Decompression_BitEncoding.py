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
    parser.add_argument('output', nargs='?', default='/Users/anushkavenkatdas/Documents/GitHub/FASTA/Anushka/Compression/Regen_Genome_File1.fna', help='Output decompressed FASTA file')
    args = parser.parse_args()

    infile = Path(args.input)
    outfile = Path(args.output)

    reverse_hashtable = create_reverse_hashtable()
    decompress_fasta(infile, outfile, reverse_hashtable)
    print(f'Wrote {outfile}')


if __name__ == '__main__':
    main()
