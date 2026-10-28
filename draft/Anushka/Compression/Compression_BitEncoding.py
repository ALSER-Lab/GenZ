def encode_sequence(seq, hashtable, line_length=80):
    """Encode ACTG sequence into 2-bit bytes, split into lines, return encoded_lines and pad_values."""
    # Remove whitespace just in case
    seq = seq.replace("\n", "").replace(" ", "")
    # Pad sequence to multiple of 4 for 2-bit encoding
    encoded_lines = []
    pad_values = []
    # Process in lines of line_length
    for i in range(0, len(seq), line_length):
        line_seq = seq[i:i+line_length]
        pad = (4 - (len(line_seq) % 4)) % 4
        if pad > 0:
            line_seq += 'T' * pad  # Pad with T (arbitrary valid base)
        encoded = bytearray()
        for j in range(0, len(line_seq), 4):
            chunk = line_seq[j:j+4]
            encoded.append(hashtable[chunk])
        encoded_lines.append(bytes(encoded))
        pad_values.append(pad)
    return encoded_lines, pad_values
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


def write_encoded_lines(outfile, encoded_lines, pad_values, line_length=80):
    """Write encoded lines to outfile with STAR/DONE markers and PAD tag if needed."""
    for encoded, pad in zip(encoded_lines, pad_values):
        # Write STAR marker
        outfile.write(b'STAR')
        # Write encoded ACTG bytes
        outfile.write(encoded)
        # Write DONE marker
        outfile.write(b'DONE')
        # Write PAD tag if needed
        if pad > 0:
            outfile.write(f' PAD={pad}'.encode('utf-8'))
        outfile.write(b'\n')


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
    parser.add_argument('output', nargs='?', default='GCF_000001405.40_GRCh38.p14_genomic_File2.fna', help='Output compressed file')
    args = parser.parse_args()

    infile = Path(args.input)
    outfile = Path(args.output)

    hashtable = create_hashtable()
    compress_fasta(infile, outfile, hashtable)
    print(f'Wrote {outfile}')


if __name__ == '__main__':
    main()
