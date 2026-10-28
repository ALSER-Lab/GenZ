import os
import struct

# DNA encoding (2 bit)
BASE = {
    'A': 0,
    'C': 1,
    'G': 2,
    'T': 3
}

# All IUPAC ambiguous bases to strip and record
AMBIGUOUS = set("NMRWSYKVHDB")


def read_fasta(filename):
    headers, all_seq_lines = [], []
    cur_lines = []

    with open(filename, "r") as f:
        for line in f:
            line = line.rstrip("\n").rstrip("\r")
            if not line:
                continue

            if line.startswith(">"):
                if cur_lines:
                    all_seq_lines.append(cur_lines)
                    cur_lines = []
                headers.append(line[1:])
            else:
                cur_lines.append(line)

        if cur_lines:
            all_seq_lines.append(cur_lines)

    return headers, all_seq_lines


def extract_ambiguous_regions(seq):
    """Extract runs of the same ambiguous base (including N).
    Returns list of (char, start, length) tuples.
    N is stored as char=None to keep its format (#start or #start,length).
    Other IUPAC bases use (#CHARstart or #CHARstart,length).
    """
    regions = []
    i = 0
    while i < len(seq):
        ch = seq[i]
        if ch in AMBIGUOUS:
            start = i
            while i < len(seq) and seq[i] == ch:
                i += 1
            length = i - start
            regions.append((None if ch == 'N' else ch, start, length))
        else:
            i += 1
    return regions


def remove_ambiguous(seq):
    """Remove all ambiguous bases, keeping only A, C, G, T."""
    return "".join(c for c in seq if c not in AMBIGUOUS)


def compress_dna(seq):
    seq = seq.upper()
    out = bytearray()

    i = 0
    n = len(seq)

    while i < n:
        val = 0
        for _ in range(4):
            val <<= 2
            if i < n:
                val |= BASE.get(seq[i], 0)
                i += 1
            else:
                val |= 0
        out.append(val)

    return out


if __name__ == "__main__":

    in_file = input("Enter FASTA file name: ").strip()

    if not os.path.isfile(in_file):
        print("File not found.")
        exit(1)

    out_file = in_file + ".compressed"

    headers, all_seq_lines = read_fasta(in_file)

    with open(out_file, "wb") as f:

        for i, (h, seq_lines) in enumerate(zip(headers, all_seq_lines)):
            seq_lines = [l.upper() for l in seq_lines]
            full_seq = "".join(seq_lines)

            line_width = len(seq_lines[0]) if seq_lines else 0

            regions = extract_ambiguous_regions(full_seq)
            clean_seq = remove_ambiguous(full_seq)

            compressed = compress_dna(clean_seq)

            # Full original header always
            f.write(f">{h}@{len(clean_seq)}@{line_width}\n".encode("latin1"))

            # Ambiguous region metadata lines:
            #   N:     #start        or  #start,length
            #   other: #CHARstart    or  #CHARstart,length
            for char, start, length in regions:
                if char is None:
                    if length == 1:
                        f.write(f"#{start}\n".encode("latin1"))
                    else:
                        f.write(f"#{start},{length}\n".encode("latin1"))
                else:
                    if length == 1:
                        f.write(f"#{char}{start}\n".encode("latin1"))
                    else:
                        f.write(f"#{char}{start},{length}\n".encode("latin1"))

            # Length-prefixed binary blob
            f.write(struct.pack(">I", len(compressed)))
            f.write(compressed)

            if i < len(headers) - 1:
                f.write(b"\n")

    print("Output file:", out_file)
    
