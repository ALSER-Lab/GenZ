# FASTA Compression

Lossless FASTA compressor using 2-bit encoding for standard DNA bases:

`A=00`, `C=01`, `G=10`, `T=11`

Headers and ambiguous bases are preserved as metadata so the original FASTA sequence can be reconstructed.

## Main versions

### V14 — Pipeline redesign
File: `final2-v14.c`

Introduces the main architecture used by the later versions:

`Reader -> Chunk Queue -> Workers -> Ordered Writer`

- Reader: reads the FASTA file and divides it into chunks.
- Workers: compress chunks in parallel.
- Writer: restores chunk order and writes the compressed output.
- Uses a 4-base fast encoding path.

### V17 — SIMD optimization
File: `final-v17.c`

Keeps the V14 architecture and adds AVX2/SIMD acceleration:

- processes up to 32 A/C/G/T bases in parallel,
- improves vectorized 2-bit packing,
- keeps 8-base and 4-base scalar fallbacks.

### V20 — Chunk-size experiment
File: `final3-V20.c`

Keeps the V17 algorithm and makes chunk size configurable at runtime with `-c`.

Tested sizes included 1, 2, 4, 8, and 16 MB.  
On the evaluated systems, 1 MB gave a strong speed/memory balance, but the best setting can depend on the machine and dataset.

**Improvement vs original (Human dataset, 10 threads, 1 MB chunks):** 
V14: ~29.6× faster and ~94.4% lower peak RAM than the original.
V17: ~39.3× faster and ~97.2% lower peak RAM than the original.
V20: ~38.6× faster and ~97.2% lower peak RAM than the original.

### Comparison basis

The improvement values above use the **same Human dataset and 10-thread setting**.  
They are approximate because final benchmark values are reported using repeated runs/medians.

## Code structure

### V14

The current `final2-v14.c` can be read as five main sections:

| Section | Approx. lines | Purpose |
|---|---:|---|
| 1. Setup and data structures | 52–187 | Chunk size, lookup tables, chunk/piece/run structures, buffer helpers |
| 2. Worker compression | 189–308 | `process_chunk()` parses FASTA sequence data and packs A/C/G/T into 2-bit bytes |
| 3. Ordered writer | 310–482 | Joins compressed pieces, merges metadata runs, and writes records in the original order |
| 4. Thread pipeline and reader | 484–745 | Work queue, worker threads, writer thread, chunk reuse, and input reading |
| 5. CLI and program entry | 747–913 | Help page, argument parsing, thread setup, file opening, and `main()` |

### Extra code in V17

V17 keeps the same overall structure as V14 and mainly adds:

- **Lines 87–142:** AVX2 support and `pack32_avx2()` for parallel classification and packing.
- **Lines 307–333:** 32-base SIMD path inside `process_chunk()`.
- **Lines 335 onward:** portable 8-base and 4-base fallback paths.

### Extra code in V20

V20 keeps the V17 compression logic and mainly adds runtime chunk-size control:

- **Line 78:** `runtime_chunk_size`.
- **Lines 766–865:** reader uses the selected runtime chunk size.
- **Lines 875–934:** CLI support for `-c / --chunk-mb`.

## Build

Requirements on Linux/WSL:

- GCC
- pthreads
- make

Build V14, V17, and V20:

```bash
make
```

Or build one version:

```bash
make v14
make v17
make v20
```

Optional builds:

```bash
make original
make v21
```

## Usage

V14:

```bash
./compress_v14 -i input.fna -o output.mt -t 10
```

V17:

```bash
./compress_v17 -i input.fna -o output.mt -t 10
```

V20:

```bash
./compress_v20 -i input.fna -o output.mt -t 10 -c 1
```

Main options:

- `-i FILE` — input FASTA file
- `-o FILE` — compressed output
- `-t N` — number of worker threads
- `-c N` — chunk size in MB, V20 only
- `-h` / `--help` — help page

## Correctness and benchmarking

Check that two compressed outputs are byte-identical:

```bash
cmp -s output_v14.mt output_v17.mt \
&& echo "BYTE-IDENTICAL" \
|| echo "DIFFERENT"
```

Example timing command:

```bash
/usr/bin/time -f "wall=%e user=%U sys=%S mem=%MKB" \
./compress_v17 -i input.fna -o output.mt -t 10
```

For final comparisons, use the median of 3–5 runs.

Important: the best thread count and chunk size are device- and dataset-dependent.  
For WSL benchmarking, use the Linux filesystem (for example `~/bio_benchmark`) instead of `/mnt/c` to avoid Windows-filesystem I/O overhead.

## Other files

- `original.c` — original compressor
- `chrom_thread.c`, `chrom_thread.h` — support files for the original implementation
- `Compression_Genome_MT_V21_WindowsPortable.c` — portability/automatic-thread version
- `FASTA_Progress.docx` — development and results summary
- `screenshots.pdf` — selected benchmark results
- `FASTA_Compression_Decompression_Editable.pptx` — editable project figure
