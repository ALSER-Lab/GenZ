import os
import struct

REV_BASE = ['A', 'C', 'G', 'T']

IUPAC_CHARS = set("MRWSYKVHDB")  # all ambiguous except N


def parse_region_line(line):
    """Parse a #... metadata line.
    Returns (char, start, length) where char is None for N regions.

    Formats:
      #start              -> N, length 1
      #start,length       -> N, length > 1
      #CHARstart          -> IUPAC char, length 1
      #CHARstart,length   -> IUPAC char, length > 1
    """
    content = line[1:].decode()

    if content[0].upper() in IUPAC_CHARS:
        char = content[0].upper()
        rest = content[1:].split(",")
        start = int(rest[0])
        length = int(rest[1]) if len(rest) > 1 else 1
    else:
        char = None  # N
        parts = content.split(",")
        start = int(parts[0])
        length = int(parts[1]) if len(parts) > 1 else 1

    return char, start, length


def read_compressed(filename):
    headers = []
    n_regions_list = []
    encoded_seqs = []
    clean_lengths = []
    line_widths = []

    with open(filename, "rb") as f:

        while True:
            header_raw = f.readline()
            if not header_raw:
                break

            header_raw = header_raw.rstrip(b"\r\n")
            if not header_raw.startswith(b">"):
                continue

            header_full = header_raw[1:].decode("latin1")

            parts = header_full.split("@")
            header_line = parts[0]
            clean_len = int(parts[1]) if len(parts) > 1 else None
            line_width = int(parts[2]) if len(parts) > 2 else 72

            regions = []
            while True:
                pos = f.tell()
                line = f.readline()
                if not line or not line.startswith(b"#"):
                    f.seek(pos)
                    break

                line = line.rstrip(b"\r\n")
                char, start, length = parse_region_line(line)
                regions.append((char, start, length))

            size_bytes = f.read(4)
            if len(size_bytes) < 4:
                break
            (blob_len,) = struct.unpack(">I", size_bytes)
            compressed = f.read(blob_len)

            headers.append(header_line)
            n_regions_list.append(regions)
            encoded_seqs.append(compressed)
            clean_lengths.append(clean_len)
            line_widths.append(line_width)

    return headers, n_regions_list, encoded_seqs, clean_lengths, line_widths


def decompress_dna(byte_arr, clean_length):
    seq = []

    for b in byte_arr:
        for shift in [6, 4, 2, 0]:
            val = (b >> shift) & 0b11
            seq.append(REV_BASE[val])

    return "".join(seq[:clean_length])


def reinsert_ambiguous(seq, regions):
    result = []
    clean_idx = 0
    orig_idx = 0

    for char, amb_start, amb_len in sorted(regions, key=lambda r: r[1]):
        bases_needed = amb_start - orig_idx
        result.append(seq[clean_idx: clean_idx + bases_needed])
        clean_idx += bases_needed
        orig_idx += bases_needed

        base_char = 'N' if char is None else char
        result.append(base_char * amb_len)
        orig_idx += amb_len

    result.append(seq[clean_idx:])

    return "".join(result)


def wrap_sequence(seq, width):
    return "\n".join(seq[i:i+width] for i in range(0, len(seq), width))


if __name__ == "__main__":

    in_file = input("Enter compressed file name: ").strip()

    if not os.path.isfile(in_file):
        print("File not found.")
        exit(1)

    if in_file.endswith(".compressed"):
        out_file = in_file[:-11] + ".decompressed"
    else:
        out_file = in_file + ".decompressed"

    headers, n_regions_list, encoded_seqs, clean_lengths, line_widths = read_compressed(in_file)

    records = []
    for h, regions, compressed, clean_len, line_width in zip(
        headers, n_regions_list, encoded_seqs, clean_lengths, line_widths
    ):
        seq = decompress_dna(compressed, clean_len)
        full_seq = reinsert_ambiguous(seq, regions)
        wrapped_seq = wrap_sequence(full_seq, line_width)
        records.append(f">{h}\n{wrapped_seq}")

    with open(out_file, "w", newline="\n") as f:
        f.write("\n".join(records) + "\n")

    print("Output file:", out_file)
