#!/usr/bin/env python3
"""gen_bench_data.py DIR: realistic synthetic benchmark inputs.
  genome.fa     ~150 MB, 25 chromosome-sized records, 80 columns, ~50% soft-masked,
                N gaps, ~0.01% other IUPAC codes (like a RefSeq assembly)
  novaseq.fq    ~150 MB Illumina NovaSeq-like: 150 bp, 4 binned qualities, ~0.2% N
  ont.fq        ~150 MB nanopore-like: 1-60 kb reads, continuous qualities, 0.3% N,
                0.05% other IUPAC codes
Sequences are random, so they cannot be stored in less than 2 bits per base;
real genomes contain repeats that general-purpose compressors exploit a little."""
import os, sys
import numpy as np

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
rng = np.random.default_rng(2026)
ACGT = np.frombuffer(b"ACGT", dtype=np.uint8)

def bases(n):
    return ACGT[rng.integers(0, 4, n)]

def genome(path, total=150_000_000, nrec=25):
    sizes = rng.dirichlet(np.ones(nrec)) * total
    with open(path, "wb") as f:
        for i, n in enumerate(sizes.astype(int)):
            s = bases(n)
            # soft-masked stretches: alternating unmasked / masked runs, ~50% masked
            pos, low = 0, False
            while pos < n:
                L = int(rng.exponential(300)) + 20
                if low: s[pos:pos + L] += 32           # to lowercase
                pos += L; low = not low
            # N gaps
            for _ in range(max(1, n // 5_000_000)):
                p = rng.integers(0, n); L = rng.integers(1000, 50000); s[p:p + L] = ord("N")
            # rare IUPAC codes
            k = max(1, n // 10_000)
            idx = rng.integers(0, n, k); s[idx] = np.frombuffer(b"RYSWKMBDHV", np.uint8)[rng.integers(0, 10, k)]
            seq = s.tobytes()
            f.write(b">NC_%06d.1 Synthetic sapiens chromosome %d, assembly GRCs1\n" % (i + 1, i + 1))
            f.write(b"\n".join(seq[j:j + 80] for j in range(0, len(seq), 80)) + b"\n")

def novaseq(path, nreads=440_000, L=150):
    Q = np.frombuffer(b"F:,#", np.uint8)
    with open(path, "wb") as f:
        x, y, tile = 1000, 1000, 1101
        chunk = []
        for i in range(nreads):
            s = bases(L)
            q = np.full(L, ord("F"), np.uint8)
            for start in np.nonzero(rng.random(L) < 0.04)[0]:
                q[start:start + rng.integers(1, 7)] = Q[rng.integers(1, 4)]
            nmask = rng.random(L) < 0.002
            s[nmask] = ord("N"); q[nmask] = ord("#")
            x += int(rng.integers(1, 40))
            if x > 32000: x = 1000; y += int(rng.integers(1, 30))
            if y > 32000: y = 1000; tile += 1
            chunk.append(b"@A00123:456:HXXXXDSXY:1:%d:%d:%d 1:N:0:ACGTACGT+TGCATGCA\n%s\n+\n%s\n"
                         % (tile, x, y, s.tobytes(), q.tobytes()))
            if len(chunk) == 20000: f.write(b"".join(chunk)); chunk = []
        f.write(b"".join(chunk))

def ont(path, total=75_000_000):
    with open(path, "wb") as f:
        done, i = 0, 0
        while done < total:
            L = int(min(60000, max(1000, rng.lognormal(8.8, 0.8))))
            s = bases(L)
            # quality: slowly varying level plus noise, Phred+33 within 3..40
            level = np.cumsum(rng.normal(0, 0.6, L)) % 18 + 8
            q = np.clip(level + rng.normal(0, 3, L), 2, 40).astype(np.uint8) + 33
            r = rng.random(L)
            s[r < 0.003] = ord("N")
            iu = (r >= 0.003) & (r < 0.0035)
            s[iu] = np.frombuffer(b"RYSWKM", np.uint8)[rng.integers(0, 6, iu.sum())]
            u = rng.bytes(16).hex()                     # read id: a random UUID
            uid = ("%s-%s-%s-%s-%s" % (u[:8], u[8:12], u[12:16], u[16:20], u[20:])).encode()
            f.write(b"@%s runid=7f3e2a read=%d ch=%d start_time=2026-01-01T10:%02d:%02dZ\n%s\n+\n%s\n"
                    % (uid, i, int(rng.integers(1, 513)), i // 60 % 60, i % 60, s.tobytes(), q.tobytes()))
            done += L; i += 1

genome(os.path.join(out, "genome.fa"))
novaseq(os.path.join(out, "novaseq.fq"))
ont(os.path.join(out, "ont.fq"))
