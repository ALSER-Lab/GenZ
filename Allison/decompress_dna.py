import os

REV_BASE = ['A', 'C', 'G', 'T']


def read_compressed(filename):
    headers = []
    n_regions_list = []
    encoded_seqs = []
    clean_lengths = []

    with open(filename, "rb") as f:
        raw = f.read()

    lines = raw.split(b"\n")

    i = 0
    while i < len(lines):

        if not lines[i].startswith(b">"):
            i += 1
            continue

        header_line = lines[i][1:].decode("latin1")
        i += 1

        n_regions = []
        clean_len = None

        while i < len(lines) and lines[i].startswith(b"#"):
            start, length = map(int, lines[i][1:].split(b","))
            n_regions.append((start, length))
            i += 1

        if i < len(lines) and lines[i].startswith(b"@"):
            clean_len = int(lines[i][1:])
            i += 1

        encoded = lines[i]
        i += 1

        headers.append(header_line)
        n_regions_list.append(n_regions)
        encoded_seqs.append(encoded)
        clean_lengths.append(clean_len)

    return headers, n_regions_list, encoded_seqs, clean_lengths


def unescape(raw):
    out = bytearray()
    i = 0
    while i < len(raw):
        if raw[i] == 0x5C:
            i += 1
            if raw[i] == 0x5C:
                out.append(0x5C)
            elif raw[i] == 0x6E:
                out.append(0x0A)
            elif raw[i] == 0x72:
                out.append(0x0D)
        else:
            out.append(raw[i])
        i += 1
    return bytes(out)


def decompress_dna(byte_arr, clean_length):
    seq = []

    for b in byte_arr:
        for shift in [6, 4, 2, 0]:
            val = (b >> shift) & 0b11
            seq.append(REV_BASE[val])

    return "".join(seq[:clean_length])


def reinsert_n(seq, n_regions):
    result = []
    clean_idx = 0
    orig_idx = 0

    for n_start, n_len in sorted(n_regions):
        bases_needed = n_start - orig_idx
        result.append(seq[clean_idx: clean_idx + bases_needed])
        clean_idx += bases_needed
        orig_idx += bases_needed

        result.append("N" * n_len)
        orig_idx += n_len

    result.append(seq[clean_idx:])

    return "".join(result)


if __name__ == "__main__":

    in_file = input("Enter compressed file name: ").strip()

    if not os.path.isfile(in_file):
        print("File not found.")
        exit(1)

    if in_file.endswith(".compressed"):
        out_file = in_file[:-11] + ".decompressed"
    else:
        out_file = in_file + ".decompressed"

    headers, n_regions_list, encoded_seqs, clean_lengths = read_compressed(in_file)

    records = []
    for h, n_regions, encoded, clean_len in zip(
        headers, n_regions_list, encoded_seqs, clean_lengths
    ):
        byte_arr = unescape(encoded)

        seq = decompress_dna(byte_arr, clean_len)
        full_seq = reinsert_n(seq, n_regions)

        records.append(f">{h}\n{full_seq}")

    with open(out_file, "w") as f:
        f.write("\n".join(records))

    print("Output file:", out_file)