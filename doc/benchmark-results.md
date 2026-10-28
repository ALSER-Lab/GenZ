# GenZ benchmark results

Measured on the build machine: 1 CPU core, 4 GB RAM, gzip 1.12. Inputs from
`tests/gen_bench_data.py` (synthetic, random sequence). Reproduce with `make bench`,
or run `tests/benchmark.py FILE...` on your own data.


Measured with version 1.9.0 (then named fazip), threads: 1, CPUs: 1, runs per measurement: 2 (fastest kept)

## genome.fa (151.9 MB)

| Tool | Size | Ratio | Compress | MB/s | CPU | Peak RSS | Decompress | MB/s | CPU | Peak RSS | Identical |
|---|---|---|---|---|---|---|---|---|---|---|---|
| GenZ | 38.15 MB | 25.1% | 0.15 s | 1039 | 0.15 s | 27 MiB | 0.10 s | 1485 | 0.10 s | 26 MiB | yes |
| gzip -6 | 50.20 MB | 33.1% | 26.91 s | 6 | 26.87 s | 18 MiB | 0.76 s | 199 | 0.76 s | 18 MiB | yes |
| gzip -1 | 57.21 MB | 37.7% | 2.02 s | 75 | 2.01 s | 18 MiB | 1.02 s | 150 | 1.01 s | 18 MiB | yes |

Text transform (fae/fad) for external compressors:

| Mode | Encode | Decode | Size change (incl. tags file) | Restores original |
|---|---|---|---|---|
| `fae` --keep-case | 0.27 s | 0.26 s | +1,373,975 bytes (+0.90%) | yes (byte for byte) |
| `fae` default (case-insensitive) | 0.26 s | 0.24 s | +63,748 bytes (+0.04%) | yes (sequence letters uppercased, all else exact) |
| `fae` --keep-case --tags | 0.28 s | 0.28 s | +1,374,032 bytes (+0.90%) | yes (byte for byte) |

## novaseq.fq (161.8 MB)

| Tool | Size | Ratio | Compress | MB/s | CPU | Peak RSS | Decompress | MB/s | CPU | Peak RSS | Identical |
|---|---|---|---|---|---|---|---|---|---|---|---|
| GenZ | 29.30 MB | 18.1% | 0.32 s | 502 | 0.32 s | 22 MiB | 0.18 s | 887 | 0.13 s | 24 MiB | yes |
| gzip -6 | 31.62 MB | 19.5% | 14.36 s | 11 | 14.26 s | 18 MiB | 0.66 s | 245 | 0.66 s | 18 MiB | yes |
| gzip -1 | 37.92 MB | 23.4% | 1.50 s | 108 | 1.49 s | 18 MiB | 0.79 s | 205 | 0.79 s | 18 MiB | yes |

Text transform (fqe/fqd) for external compressors:

| Mode | Encode | Decode | Size change (incl. tags file) | Restores original |
|---|---|---|---|---|
| `fqe` --keep-case | 0.18 s | 0.10 s | +0 bytes (+0.00%) | yes (byte for byte) |
| `fqe` default (case-insensitive) | 0.17 s | 0.11 s | +0 bytes (+0.00%) | yes (sequence letters uppercased, all else exact) |
| `fqe` --keep-case --tags | 0.17 s | 0.15 s | +36 bytes (+0.00%) | yes (byte for byte) |

## ont.fq (150.9 MB)

| Tool | Size | Ratio | Compress | MB/s | CPU | Peak RSS | Decompress | MB/s | CPU | Peak RSS | Identical |
|---|---|---|---|---|---|---|---|---|---|---|---|
| GenZ | 94.75 MB | 62.8% | 0.41 s | 365 | 0.41 s | 31 MiB | 0.36 s | 424 | 0.31 s | 32 MiB | yes |
| gzip -6 | 75.30 MB | 49.9% | 15.75 s | 10 | 15.69 s | 18 MiB | 1.05 s | 144 | 1.04 s | 18 MiB | yes |
| gzip -1 | 78.50 MB | 52.0% | 2.15 s | 70 | 2.13 s | 18 MiB | 1.10 s | 137 | 1.10 s | 18 MiB | yes |

Text transform (fqe/fqd) for external compressors:

| Mode | Encode | Decode | Size change (incl. tags file) | Restores original |
|---|---|---|---|---|
| `fqe` --keep-case | 0.33 s | 0.08 s | +145,973 bytes (+0.10%) | yes (byte for byte) |
| `fqe` default (case-insensitive) | 0.26 s | 0.11 s | +145,973 bytes (+0.10%) | yes (sequence letters uppercased, all else exact) |
| `fqe` --keep-case --tags | 0.25 s | 0.13 s | +153,397 bytes (+0.10%) | yes (byte for byte) |

**All round trips verified.**

## Notes

* **Every round trip was verified** with SHA-256 and `cmp` against the original file.
* **ONT qualities are where GenZ loses on size.**
  * Qualities are 78% of the GenZ archive for `ont.fq`. Nanopore qualities take 39 different values and rarely repeat, so run-length encoding stores 7.9 bits per value.
  * Their entropy is 4.6 bits per value (order 0), or 4.1 bits given the previous value.
  * gzip's Huffman stage captures part of that; GenZ has no entropy coder yet.
  * An order-1 entropy coder would shrink the ONT quality section from 74 MB to about 39 MB, for a total of about 39% versus gzip's 49.9%.
* **The sequences are random**, so 2 bits per base is the minimum. Real genomes contain repeats that gzip exploits a little; expect a somewhat smaller gap on real FASTA.
