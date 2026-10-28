def encode_sequence(seq, hashtable):
    """Encode ACTG sequence into 2-bit bytes, return bytes and pad value for the whole sequence."""
    seq = seq.replace("\n", "").replace(" ", "")
    pad = (4 - (len(seq) % 4)) % 4
    if pad > 0:
        seq += 'T' * pad
    encoded = bytearray()
    for i in range(0, len(seq), 4):
        chunk = seq[i:i+4]
        encoded.append(hashtable[chunk])
    return bytes(encoded), pad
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
    """Compress FASTA: treat each sequence as one block, remove all markers and newlines, write PAD and LEN at the beginning of each sequence block."""
    with infile.open('r') as f, outfile.open('wb') as w:
        buffer = ''
        for line in f:
            line = line.rstrip('\n')
            if line.startswith('>') or line.startswith('#'):
                if buffer:
                    encoded, pad = encode_sequence(buffer, hashtable)
                    seq_len = len(buffer.replace('\n', '').replace(' ', ''))
                    # Write PAD and LEN tags at the beginning of the block
                    w.write(f'PAD={pad} LEN={seq_len}\n'.encode('utf-8'))
                    w.write(encoded)
                    w.write(b'\n')
                    buffer = ''
                w.write((line + '\n').encode('utf-8'))
            elif line.strip() == '':
                continue
            else:
                buffer += line
        # Flush any remaining buffer at EOF
        if buffer:
            encoded, pad = encode_sequence(buffer, hashtable)
            seq_len = len(buffer.replace('\n', '').replace(' ', ''))
            w.write(f'PAD={pad} LEN={seq_len}\n'.encode('utf-8'))
            w.write(encoded)
            w.write(b'\n')


def main():
    import argparse

    parser = argparse.ArgumentParser(description='Compress FASTA with 2-bit encoding.')
    parser.add_argument('input', nargs='?', default='GCF_000001405.40_GRCh38.p14_genomic_File1.fna', help='Input FASTA file')
    parser.add_argument('output', nargs='?', default='GCF_000001405.40_GRCh38.p14_genomic_FileNM.fna', help='Output compressed file')
    args = parser.parse_args()

    infile = Path(args.input)
    outfile = Path(args.output)

    hashtable = create_hashtable()
    compress_fasta(infile, outfile, hashtable)
    print(f'Wrote {outfile}')


if __name__ == '__main__':
    main()
