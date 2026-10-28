#!/usr/bin/env python3
"""Generate edge-case FASTA files for the genz round-trip tests."""
import os, random, sys

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
rng = random.Random(12345)
CHUNK = 4 * 1024 * 1024          # must match READ_CHUNK in main.c

def w(name, data):
    with open(os.path.join(out, name), "wb") as f:
        f.write(data)

def seq(n, alphabet=b"ACGT"):
    return bytes(rng.choice(alphabet) for _ in range(n))

def wrap(s, width=80, eol=b"\n"):
    return eol.join(s[i:i + width] for i in range(0, len(s), width)) + eol

def genome_like(n):
    """Soft-masked runs, N gaps and occasional IUPAC codes, like RefSeq assemblies."""
    parts, total = [], 0
    while total < n:
        kind = rng.random()
        L = rng.randint(50, 3000)
        if kind < 0.05:
            s = b"N" * L
        elif kind < 0.5:
            s = seq(L, b"acgt")
        else:
            s = bytearray(seq(L))
            for _ in range(rng.randint(0, 2)):
                s[rng.randrange(L)] = rng.choice(b"RYSWKMBDHV")
            s = bytes(s)
        parts.append(s); total += L
    return b"".join(parts)[:n]

w("empty.fa", b"")
w("only_newline.fa", b"\n")
w("header_only.fa", b">chr1 description\n")
w("header_no_eol.fa", b">chr1 description")
w("no_final_newline.fa", b">a\nACGTACGT\nACG")
w("simple.fa", b">chr1\n" + wrap(seq(1000)) + b">chr2\n" + wrap(seq(77)))
w("iupac_all.fa", b">iupac\nACGTURYSWKMBDHVN-.*acgturyswkmbdhvn\nNNNNNNNNNNnnnnnnRRRRyyyy\n")
w("softmask.fa", b">sm\n" + wrap(genome_like(50000), 60))
w("crlf.fa", b">c1\r\n" + wrap(genome_like(5000), 70, b"\r\n") + b">c2\r\n" + wrap(seq(300), 70, b"\r\n"))
w("mixed_eol.fa", b">m\r\nACGT\nAC\r\nGG\rTT\n\r\n\n>x\nA\r")
w("blank_lines.fa", b"\n\n>a\n\nACGT\n\n\nAC\n>b\n\n")
w("preamble.fa", b"; old-style comment\nACGTNN\n>after\nACGT\n")
w("irregular_width.fa", b">r\n" + b"".join(seq(rng.randint(0, 120)) + b"\n" for _ in range(500)))
w("protein.fa", b"".join(b">sp|P%05d|PROT\n" % i + wrap(seq(rng.randint(50, 900), b"ACDEFGHIKLMNPQRSTVWY"), 60) for i in range(300)))
w("binary.fa", bytes(rng.randrange(256) for _ in range(300000)))
w("rna.fa", b">rna\n" + wrap(seq(5000, b"ACGU")))
w("long_header.fa", b">" + b"x" * 1_000_000 + b"\nACGT\n")
w("too_long_header.fa", b">" + b"x" * (16 * 1024 * 1024 + 10) + b"\nACGT\n")

# a single-line chromosome far larger than the block size
w("single_line.fa", b">big\n" + genome_like(3_000_000) + b"\n")

# CR exactly at the read-chunk boundary, followed by LF in the next chunk
body = seq(CHUNK - 4 - 1)
w("cr_boundary_lf.fa", b">x\n" + body[:CHUNK - 4 - 1 - 1] + b"\r\nACGT\n")
# CR exactly at the boundary NOT followed by LF
w("cr_boundary_lone.fa", b">x\n" + body[:CHUNK - 4 - 1 - 1] + b"\rACGT\n")
# header spanning the chunk boundary, ending in CRLF across it
w("header_boundary.fa", b">x\n" + seq(CHUNK - 10) + b"\n>hdr spans the chunk boundary\r\nACGT\r\n")

# many tiny records: exercises the event-count block cut (> 1M events)
w("many_records.fa", b"".join(b">r%d\n%s\n" % (i, seq(rng.randint(1, 12))) for i in range(600000)))

# multi-record genome-like file (several blocks per record at 64K blocks)
w("genome_like.fa", b"".join(b">NC_%06d.1 Homo sapiens chromosome %d\n" % (i, i) + wrap(genome_like(rng.randint(10, 400000)))
                             for i in range(40)))
