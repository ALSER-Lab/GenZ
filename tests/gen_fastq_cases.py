#!/usr/bin/env python3
"""Generate FASTQ edge cases for the fastq-encode/fastq-decode tests."""
import os, random, sys

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
rng = random.Random(777)

def w(name, data):
    with open(os.path.join(out, name), "wb") as f:
        f.write(data)

def qual(n, lo=33, hi=74):
    return bytes(rng.randint(lo, hi) for _ in range(n))

def read(n, n_rate=0.01, iupac_rate=0.002):
    s = bytearray(rng.choices(b"ACGT", k=n))
    for i in range(n):
        r = rng.random()
        if r < n_rate: s[i] = ord("N")
        elif r < n_rate + iupac_rate: s[i] = rng.choice(b"RYSWKMBDHV")
    if n > 20 and rng.random() < 0.05:            # N run at a read end
        k = rng.randint(1, 15); s[:k] = b"N" * k
    return bytes(s)

def rec(h, s, q, plus=b"+", eol=b"\n"):
    return b"@" + h + eol + s + eol + plus + eol + q + eol

w("empty.fq", b"")
w("simple.fq", rec(b"r1 1:N:0", b"NNACGTRA", b"##FFFF:F") + rec(b"r2", b"ACGT", b"IIII", b"+r2"))

tricky = [
    rec(b"fake_tag_acgt ~4RA", b"ACGT", b"IIII"),            # header looks like a tag
    rec(b"fake_tag_r ~4RA", b"ACRT", b"IIII"),
    rec(b"bare ~", b"ACGT", b"IIII"),
    rec(b"invalid ~5", b"ACGT", b"IIII"),
    rec(b"invalid2 ~1AI", b"ACGT", b"IIII"),
    rec(b"two ~0RI ~0YI", b"ACGN", b"IIII"),
    rec(b"tilde~0RI", b"ACGT", b"IIII"),
    rec(b"trailing_space ", b"ACRT", b"IIII"),
    rec(b"allN", b"N" * 50, b"#" * 50),
    rec(b"allR", b"R" * 50, b"#" * 50),
    rec(b"empty", b"", b""),
    rec(b"lower", b"acgtnACGTn", b"IIIIIIIIII"),
    rec(b"punct", b"A.C-G*T%5=~", b"%~0=5!~%%9I"),
    rec(b"ctrl", b"AC\tG T\x01A\x7f", b"I\x01I\x7fI I\tI"),
    rec(b"mixedq", b"ACNNNNNNGT", b"II#$%&'(II"),
    rec(b"genuineN", b"NNACYTNRNNRRRRNy", b"IIIIIIIIIIIIIIII"),
    rec(b"dots", b"A" + b"." * 40 + b"C", b"I" * 42),
    rec(b"iupac", b"RYSWKMBDHVNU", b"ABCDEFGHIJKL"),
    rec(b"", b"ACGTN", b"IIII#"),                                # empty header
    rec(b"plus_repeat", b"ANA", b"I#I", b"+plus_repeat"),
    rec(b"utf8 \xc3\xa9", b"ANNA", b"I##I"),
]
w("tricky.fq", b"".join(tricky))
w("crlf.fq", b"".join(rec(b"c%d" % i, read(100), qual(100), eol=b"\r\n") for i in range(500)))
w("no_final_newline.fq", rec(b"a", b"ACNT", b"II#I") + b"@b\nNNAC\n+\n##II")
w("trailing_blank.fq", rec(b"a", b"ACNT", b"II#I") + b"\n\n\r\n")
w("illumina.fq", b"".join(rec(b"A00123:8:H7CJ3DSXX:1:1101:%d:%d 1:N:0:ACGTACGT" % (i, i * 7), read(150), qual(150, 35, 74))
                          for i in range(60000)))
w("long_reads.fq", b"".join(rec(b"read%d runid=x" % i, read(rng.randint(500, 60000), 0.02, 0.01),
                               qual_n) for i in range(60) for qual_n in [None] if False) or
  b"".join((lambda n: rec(b"read%d runid=x" % i, read(n, 0.02, 0.01), qual(n)))(rng.randint(500, 60000)) for i in range(60)))
w("huge_read.fq", rec(b"huge", read(6_000_000), qual(6_000_000)) + rec(b"tail", b"ANNA", b"I##I"))

# malformed inputs: must be rejected
w("bad_noplus.fq", b"@a\nACGT\nIIII\n@b\nACGT\n+\nIIII\n")
w("bad_lengths.fq", b"@a\nACGTN\n+\nIIII\n")
w("bad_truncated.fq", b"@a\nACGT\n+\nIIII\n@b\nACGT\n")
w("bad_header.fq", b">a\nACGT\n+\nIIII\n")

# randomized fuzz: alphabets and headers chosen to stress the tag grammar
alpha = b"ACGTNNNNRRYacgn.-*%~@0123456789 \t\x01\xff"
tails = [b"", b" ~", b" ~0RI", b" ~5", b" ~0*3RI", b" ~2*2yI3", b" ~0%41I", b" ~0%355", b" ~0RI ~", b" x~0RI", b" ~0*1RI", b" ", b" ~1R5Y7", b" ~0R%t", b" ~0%tI", b" ~0R@"]
fuzz = []
for i in range(100000):
    n = rng.randint(0, 40)
    if rng.random() < 0.3:      # long identical runs to exercise *count
        s = bytes([rng.choice(alpha)]) * n
    else:
        s = bytes(rng.choices(alpha, weights=[8] * 4 + [4] * 4 + [1] * (len(alpha) - 8), k=n))
    fuzz.append(rec(b"f%d" % i + rng.choice(tails), s, qual(n, 33, 126)))
w("fuzz.fq", b"".join(fuzz))

# every possible quality byte (33..126) on a removed base; '@' must never
# reach the header raw
allq = [b"@q%d\nACRGT\n+\nII%cII\n" % (q, q) for q in range(33, 127)]
allq.append(b"@allat\nRYSWK\n+\n@@@@@\n")
allq.append(b"@mixed\n" + b"R" * 94 + b"\n+\n" + bytes(range(33, 127)) + b"\n")
w("all_qualities.fq", b"".join(allq))
