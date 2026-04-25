import os

# DNA encoding (2 bit)
BASE = {
    'A': 0,
    'C': 1,
    'G': 2,
    'T': 3
}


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


def extract_n_regions(seq):
    regions = []
    i = 0

    while i < len(seq):
        if seq[i] == "N":
            start = i
            while i < len(seq) and seq[i] == "N":
                i += 1
            regions.append((start, i - start))
        else:
            i += 1

    return regions


def remove_n(seq):
    return seq.replace("N", "")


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


def escape_latin1(byte_arr):
    out = bytearray()
    for b in byte_arr:
        if b == 0x5C:
            out += b'\x5c\x5c'
        elif b == 0x0A:
            out += b'\x5c\x6e'
        elif b == 0x0D:
            out += b'\x5c\x72'
        else:
            out.append(b)
    return out


if __name__ == "__main__":

    in_file = input("Enter FASTA file name: ").strip()

    if not os.path.isfile(in_file):
        print("File not found.")
        exit(1)

    out_file = in_file + ".compressed"

    headers, all_seq_lines = read_fasta(in_file)

    with open(out_file, "wb") as f:

        first = True

        for h, seq_lines in zip(headers, all_seq_lines):
            seq_lines = [l.upper() for l in seq_lines]
            full_seq = "".join(seq_lines)

            n_regions = extract_n_regions(full_seq)
            clean_seq = remove_n(full_seq)

            compressed = compress_dna(clean_seq)
            encoded = escape_latin1(compressed)

            if not first:
                f.write(b"\n")

            f.write(f">{h}\n".encode("latin1"))

            for start, length in n_regions:
                f.write(f"#{start},{length}\n".encode("latin1"))

            f.write(f"@{len(clean_seq)}\n".encode("latin1"))

            f.write(encoded)

            first = False

    print("Output file:", out_file)