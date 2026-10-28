# GenZ — features

*GenZ is named for its authors: high school students and first-year undergraduates.*

GenZ is a lossless, multithreaded tool for nucleotide FASTA and FASTQ files with full IUPAC support. It offers three ways to work with sequence data:

| Mode | Commands | Output | Use it when |
|---|---|---|---|
| Native compression | `compress`, `decompress`, `test`, `info` | `.genz` binary archive | You want GenZ itself to compress FASTA or FASTQ |
| FASTQ transform | `fastq-encode`, `fastq-decode` | Valid FASTQ, sequence lines only `ACGTN` | You compress FASTQ with a tool that does not handle other IUPAC codes |
| FASTA transform | `fasta-encode`, `fasta-decode` | Valid FASTA, sequence lines only `ACGTN` | You compress FASTA with such a tool |

**Native compression** is lossless: decompression restores the input byte for byte, including soft-masked (lowercase) bases, every IUPAC code, gaps and any other byte, headers, line layout, blank lines, LF or CRLF line endings and a missing final newline.

The **transforms** treat sequence letters case-insensitively by default: lowercase `a c g t n` are written as `A C G T N`, and decoding gives the input with sequence letters in uppercase. Everything else is restored exactly: every IUPAC code and other byte, headers, qualities, line layout and line endings. With `--keep-case`, lowercase is recorded too and decoding is byte for byte.

Tags are written into the header lines by default. For both transforms, `--tags FILE` is optional: it keeps the headers untouched and writes the tags to a separate file (see [Tags files](#5-tags-files-optional---tags-file)).

Version described: **1.0.0**.

**Name and compatibility.** Before it was renamed GenZ, the tool was called fazip (versions 1.0–1.10). GenZ 1.0.0 changes the command to `genz`, the archive extension to `.genz` and the file signature, and keeps reading what fazip wrote:

* `.faz` archives, with the old signature;
* tags files starting with `#fazip-…`;
* the old `FAZIP_NO_SIMD` variable (the new name is `GENZ_NO_SIMD`).

The container format itself is unchanged.

---

## 1. Command line

```
genz <command> [options] [FILE]
```

| Option | Applies to | Meaning |
|---|---|---|
| `-i, --input FILE` | all | Input file; `-` or omitted means standard input. A single positional `FILE` also works. |
| `-o, --output PATH` | all except `test`, `info` | Output file, or a directory to put a derived file name in (see below); `-` or omitted means standard output. |
| `--fasta`, `--fastq` | `compress` | Force the input type instead of detecting it from the first byte. |
| `--alphabet dna\|rna` | `compress`, `fastq-encode`, `fasta-encode` | Which bases are ordinary: A C G T (default) or A C G U. See [Alphabets](#alphabets). |
| `-t, --threads N` | all | Worker threads, 1–1024. The default is the number of online CPUs. |
| `-b, --block-size SIZE` | `compress` | Residues (FASTA) or bytes (FASTQ) per independent block, 64K–256M. The default is 4M. |
| `-m, --memory SIZE` | `fasta-encode`, `fasta-decode` | Approximate limit for data in flight. The default is a quarter of physical memory. |
| `--tags FILE` | `fastq-encode`, `fastq-decode`, `fasta-encode`, `fasta-decode` | Optional: keep tags in a separate file instead of the headers (the default). |
| `--keep-case` | `fastq-encode`, `fasta-encode` | Record lowercase too, so decoding is exact byte for byte. By default sequence letters are uppercased. |
| `--verify` | `fastq-encode`, `fasta-encode` | Decode every chunk again and compare it with the input before writing. |
| `-f, --force` | all | Overwrite an existing output; allow binary output to a terminal. |
| `-v, --verbose` / `-q, --quiet` | all | Statistics, throughput and a CPU breakdown (reader / workers / writer) on stderr / no warnings. |
| `-h, --help`, `help <command>`, `--version` | — | Help pages; a man page is in `doc/genz.1`. |

### Alphabets

`--alphabet` decides which characters stay in the sequence and which go to the tag (text transforms) or to the exception list (`.genz`):

| Alphabet | Stays in the sequence / packed at 2 bits | Goes to the tag / exceptions |
|---|---|---|
| `dna` (default) | `A C G T` (+ `N` in the text transforms) | everything else, including `U` |
| `rna` | `A C G U` (+ `N` in the text transforms) | everything else, including `T` |

* **Either mode restores any file exactly.** A DNA file encoded with `rna` simply gets every `T` recorded as a removed base, and vice versa.
* **The decoders need no option.**
  * For `.genz`, the alphabet is stored in the file header (flag bit 1), and `genz info` shows it.
  * Text-transform tags record the removed characters themselves.
* **Mismatch warning.** GenZ warns when the start of the input looks like the other alphabet (many `U` and no `T` in DNA mode, or the reverse).
* **It matters for size.** On a synthetic rRNA FASTA, `.genz` was 26.1% of the input with `--alphabet rna` versus 74.6% with `dna`. For an RNA FASTQ it was 62.6% versus 96.1%.

### Output files

`-o` takes a file path or a directory:

* **A file path.** `-o results/run1/reads.genz` writes exactly that file, and missing parent directories are created.
* **A directory.** `-o results/`, or any existing directory, writes into it with a name derived from the input file:

| Command | Input | Output in the directory |
|---|---|---|
| `compress` | `reads.fq` | `reads.fq.genz` |
| `decompress` | `reads.fq.genz` | `reads.fq` (no `.genz` suffix: `name.out`) |
| `fastq-encode`, `fasta-encode` | `reads.fq`, `genome.fa` | `reads.acgtn.fq`, `genome.acgtn.fa` |
| `fastq-decode`, `fasta-decode` | `reads.acgtn.fq` | `reads.fq` (no `.acgtn`: `reads.decoded.fq`) |
| `--tags DIR/` (encode / decode) | `reads.fq` / `reads.acgtn.fq` | `reads.fq.tags` |

A directory can't be combined with standard input, because there is no name to derive from. Existing outputs are never overwritten without `-f`.

Exit status is 0 on success, 1 on runtime errors (I/O, corrupt input, out of memory) and 2 on usage errors.

The environment variable `GENZ_NO_SIMD=1` disables the CPU-specific code paths (PCLMULQDQ CRC). Results are identical; it exists for troubleshooting.

---

## 2. Native compression (`.genz`)

### What is stored

The FASTA file is modelled as one stream of residues (every byte of every sequence line, with line terminators removed) plus a list of *line events* placed in that stream: a line break (LF or CRLF) or a header line. Replaying the events while copying residues reproduces the file exactly.

Each block of residues is encoded as follows:

* **A, C, G, T** (either case) are packed at 2 bits per base.
* **Lowercase stretches** are stored as alternating run lengths.
* **Everything else** (N, every IUPAC code, U, `-`, `*`, any byte) is stored as runs of (gap, length, byte).
* **Line breaks and headers** are stored as run-length-encoded events. A regular 80-column file costs a few bytes per block.
* **Fallback:** a block whose 2-bit form would be larger (for example protein) is stored verbatim. A warning is printed if most blocks are stored this way.

### Container format

The full byte-level specification is in `src/format.h`.

* **File header.** The file starts with an 8-byte magic number and a version.
* **Block frames.** Each block is one frame with a 20-byte header holding:
  * the frame type and mode;
  * the payload length and a CRC-32 of the payload;
  * the original length and a CRC-32 of the restored original bytes.
* **End record.** The file ends with the total original size, residue count, record count and block count.

### Integrity

* **Two checksums per block.** Every block's stored data and restored output are each checked against their CRC-32.
* **End-of-file totals are checked.** A truncated file, a dropped block or corruption is reported, and the command fails.
* **Reserved fields must be zero.** Even a flipped byte in an unused field is detected.
* **`genz test` verifies without writing.** It decodes everything and checks all checksums, producing no output.
* **`genz info` is fast.** It reads only the frame headers.

### Measured performance

The test file was a 254 MB synthetic genome with soft-masking, N gaps and IUPAC codes, run on a single core.

| | Compress | Decompress | Size | Matches input exactly |
|---|---|---|---|---|
| Original tool | 4.77 s | 0.72 s | 60.6 MB | no (lowercase and other bytes lost) |
| fazip 1.0 | 0.50 s | 0.28 s | 60.1 MB (1.92 bits/residue) | yes |
| fazip 1.8 | 0.21 s | 0.10 s | 60.1 MB (identical archive) | yes |

### FASTQ in `.genz`

`compress` detects FASTQ from a leading `@`, or you can force it with `--fastq`. Each block is a group of whole records (about one block size of bytes):

| Part | How it is stored |
|---|---|
| Bases | `A`, `C`, `G`, `T` packed 4 per byte (2 bits each) |
| N and every other non-ACGT base | Removed from the base stream **together with its quality score** and stored in an exception list: gap (kept bases since the previous one), run length, base, quality. Identical (base, quality) runs collapse to one entry. |
| Qualities of the kept bases | Run-length encoded: a single quality is 1 byte; a run is 1 byte (with the high bit set) plus its length. RLE never makes the data larger. |
| Read lengths | Run-length encoded (fixed-length runs cost a few bytes per block) |
| Headers | Split into fields (digit runs and other text) and coded against the previous header. Unchanged fields cost nothing, numeric fields store a difference, and new text is stored as is. A typical Illumina header takes a few bytes. |
| `+` lines | One flag when all are bare `+` or all repeat the header; otherwise stored |

**Lossless fallback.** A block that is not plain 4-line LF FASTQ (CRLF, a missing final newline, blank lines, a quality byte outside `!`–`~`), or that would not get smaller, is stored verbatim. Every file therefore restores byte for byte. FASTQ archives are format version 2; FASTA archives remain version 1, and both are read by the same commands.

Results on a 73.5 MB NovaSeq-like file (150 bp, four binned quality values, about 0.2% N):

| Tool | Size | Speed (one core) |
|---|---|---|
| **GenZ compress** | 13.2 MB (17.9%) | compress about 490 MB/s, decompress about 1.5 GB/s |
| gzip -6 | 14.3 MB (19.4%) | 19 MB/s |
| zstd -3 | 15.4 MB (21.0%) | 325 MB/s |
| zstd -19 | 12.2 MB (16.7%) | — |
| xz -6 | 12.1 MB (16.5%) | — |

Where the bytes go:

* **Bases are about 57% of the archive.** They are already at 2 bits each; random sequence cannot be stored in less.
* **Qualities average about 1 bit each** after run-length encoding.
* **There is no entropy coder.** Compressing a `.genz` FASTQ archive again with zstd -19 reached 13.3% in an earlier measurement. An entropy coder for the quality and header streams would be the next step to beat xz.

---

## 3. FASTQ transform (`fastq-encode` / `fastq-decode`, aliases `fqe` / `fqd`)

### Rules

* **Kept bases.** `A`, `C`, `G`, `T` and `N` stay in the sequence line.
* **Case.** By default, sequence letters are uppercased first: lowercase `a c g t n` stay in the read as `A C G T N`, and other lowercase letters are handled as their uppercase form (e.g. `r` as `R`). With `--keep-case`, lowercase letters are removed and recorded like any other byte, so decoding is exact.
* **Removed bytes.** Every other byte (IUPAC `R Y S W K M B D H V`, `U`, `.`, anything else) is removed from the sequence line together with its quality character. It is recorded in a tag.
* **Equal lengths.** Sequence and quality lines remain equal in length. Reads containing removed bytes become shorter, and a read made only of them becomes empty.
* **Unchanged parts.** Reads containing only `ACGTN` are copied unchanged. `+` lines, line endings and trailing blank lines are preserved.
* **Supported input.** Only 4-line FASTQ is supported. Malformed input is rejected with the record and line number.

### Tag syntax (no separators)

The tag is appended to the header after a space:

```
@<original header> ~<entry><entry>...
entry := [<gap>] group+
group := ['*' <count>] <base> <qual>
```

| Element | Meaning |
|---|---|
| `gap` | Number of kept bases since the previous removed base, in decimal. Omitted when 0, which is only possible at the start of the read. |
| `base` | The removed byte, exactly one symbol. |
| `qual` | Its quality, exactly one symbol. |
| `*count` | The same base and quality pair repeated `count` times. Used only when that is shorter than writing the pairs out. |

The tag never needs separators:

* A base can never be a digit, because digits are escaped in the base slot.
* The base always ends any number before it.
* After a quality, a digit starts the next entry, and anything else continues the current run of removed bases.

Examples:

| Sequence / quality | Stored | Tag |
|---|---|---|
| `NNACRTGY` / `##FFAF:F` | `NNACTG` / `##FFF:` | ` ~4RA2YF` |
| `RYACG` / `57III` | `ACG` / `III` | ` ~R5Y7` |
| `........ACGT` / `!!!!!!!!IIII` | `ACGT` / `IIII` | ` ~*8.!` |
| `ACRGT` / `II@II` | `ACGT` / `IIII` | ` ~2R%t` |
| `ACGTN` | unchanged | none |

### Escapes

| Byte | Base slot | Quality slot |
|---|---|---|
| `@` | `%t` | `%t` |
| `%` | `%p` | `%p` |
| digits, `*` | `%XX` | raw (the slot always holds one symbol) |
| outside `!`..`~` | `%XX` | `%XX` |
| everything else, including `~` and `>` | raw | raw |

The tag never contains `@` or whitespace, so tools that look for `@` to find records are not affected. Digit qualities (Q15–Q24) and `~` (Q93, common in PacBio HiFi) cost one character.

### Finding the tag

* **Where the decoder looks.** `fastq-decode` removes a tag only if it follows the **last** space of the header, starts with `~` and parses completely.
* **Tag-like headers.** If an original header already ends like that, `fastq-encode` appends an empty ` ~`, so the header survives exactly.
* **Read names are untouched.** The tag sits in the header comment, after the read name, so tools that only use the read name are unaffected.

### Tags file

Optional. See [Tags files](#5-tags-files-optional---tags-file).

### Measured cost and speed

* **Illumina-like data** (150 bp, 1% N, 0.2% other IUPAC): tagged reads gain about 7 header characters. The file grows by 0.33%, because removed bases and qualities leave the sequence and quality lines.
* **Ultralong reads** (2 Mbp, 1% IUPAC), on one thread:
  * encoding ran at 284–588 MB/s and decoding at 338–1,124 MB/s;
  * memory stayed flat at about 55 MiB;
  * the tag cost was 4.3 characters per removed base.

---

## 4. FASTA transform (`fasta-encode` / `fasta-decode`, aliases `fae` / `fad`)

### Rules

* **Kept bases.** `A`, `C`, `G`, `T` and `N` are kept.
* **Case.** By default, sequence letters are uppercased: lowercase (soft-masked) `a c g t n` become `A C G T N`, and other lowercase letters are handled as their uppercase form. No case information is kept. With `--keep-case`, the lowercase stretches are recorded in a third tag section, so decoding is exact.
* **Removed bytes.** Every other byte (IUPAC codes, `U`, `-`, `*`, a lone CR, …) is removed and recorded.
* **Line layout.** The original line layout is recorded. The encoded sequence is re-wrapped at the original width, or written as one line, always with LF.
* **Unchanged records.** A record whose sequence is a single LF-terminated line of `ACGTN` gets no tag and is copied (uppercased). Any other record gets a tag; a plain 80-column record gets just ` ~w80`.
* **Data before the first header** is copied unchanged, with a warning.

### Tag syntax (no separators)

```
><original header> ~<layout>[~<removed>[~<lowercase>]]
```

Empty trailing sections are omitted. The lowercase section is only written with `--keep-case`. An empty removed section followed by a lowercase section is written as `~~`.

**Layout**, `[r][n][e]` followed by one of three forms:

| Form | Meaning |
|---|---|
| `w<width>` | Lines of `width` bytes; the last line has 1–`width` bytes |
| *(nothing)* | The whole sequence on one line, or no line if it is empty |
| `<len><count>…` | Exact line list: `len` in digits, then the number of lines of that length in letters `a`–`j` (LF) or `A`–`J` (CRLF), standing for 0–9 |

The optional flags are:

* `r` — CRLF line endings.
* `n` — no final newline.
* `e` — the header ends the file with no newline.

Lengths count original bytes, including removed ones.

**Removed:** `[gap][*count]base…`, as in FASTQ but without qualities.

* `gap` counts kept bases only; line breaks are not counted.
* Escapes in the base slot are `%`→`%p`, `>`→`%g` and `@`→`%t`. Digits, `*`, `~` and non-printable bytes become `%XX`.

**Lowercase** (only with `--keep-case`): `<gap><len>` pairs over kept bases.

* `gap` is written with digits `0`–`9`, and `len` with letters `a`–`j` meaning 0–9. The change of alphabet marks where each number ends.
* The first gap is omitted when 0.

Example:

```
>chr1                         >chr1 ~w22~16RY8U-%2A              (default)
ACGTacgtNNNNnnnnRYacgT   ->   ACGTACGTNNNNNNNNACGTGG       >chr1 ~w22~16RY8U-%2A~4e4h   (--keep-case)
GGCCU-*                       CC
```

How to read this tag:

* **`w22`:** the original lines were 22 bytes wide.
* **`16RY`:** after 16 kept bases, `RY` was removed.
* **`8U-%2A`:** after 8 more kept bases, `U-*` was removed (`*` is written as `%2A`).
* **`4e`** (`--keep-case` only): after 4 kept bases come 4 lowercase bases.
* **`4h`** (`--keep-case` only): after 4 more come 7 lowercase bases.

By default this record decodes to `ACGTACGTNNNNNNNNRYACGT` / `GGCCU-*`: the same file with the lowercase letters in uppercase.

### Independent of line layout

`fasta-decode` rebuilds the lines from the tag and ignores how the encoded file is laid out. Because the gaps count bases only, the round trip survives a compressor that:

* joins each record onto one line (CoLoRd does this);
* re-wraps the lines at another width;
* converts LF to CRLF.

Records without a tag are written back as one LF-terminated line.

### Tags file

Optional. See [Tags files](#5-tags-files-optional---tags-file).

### No `>` or `@` in tags

The tag never contains `>`, `@` or whitespace. FASTA parsers that look for `>` are not affected.

### Memory and speed

* **One thread per record.** Each record is processed whole, because its tag must be written before its sequence. Different records run on different threads.
* **Memory cap.** `-m` limits the data in flight, and buffers of finished large records are released. With 50 Mbp records and `-m 64M`, peak memory was 154 MiB.
* **Speed.** See [Performance](#8-performance).
* **Tag size.**
  * On synthetic data with 0.03% IUPAC codes, the tag was about 1.5 KB per Mbp by default.
  * On real genomes, where IUPAC codes are rare, a chromosome's tag is usually just ` ~w80` plus a few entries.
  * With `--keep-case`, the lowercase stretches add about 1.2 KB per Mbp on this data. A real soft-masked human chromosome can reach a few MB of header.

---

## 5. Tags files (optional, `--tags FILE`)

By default, both transforms write each tag into the header line of its record. With `--tags FILE`, they leave every header exactly as it was and write the tags to a small text file instead. This suits compressors that limit header length; RENANO, for example, crashes on headers longer than about 256 characters.

```
#genz-fastq-tags 1              (#genz-fasta-tags 1 for FASTA)
0~658B:510Y633V1130K...          <skip>~<tag>, one line per tagged read or record
0~595S.875D(794H222DE641V<       skip = untagged ones since the previous tagged one
#records 300                     total reads or records, checked when decoding
```

* **Same tag text.** Each line holds the same tag as in header mode, without the leading space.
* **Decoding.** Pass the same file to `fastq-decode --tags` or `fasta-decode --tags`; headers are then ignored.
* **What gets rejected:**
  * a tags file belonging to another input, caught by the read or record count;
  * a truncated tags file;
  * a non-tags file;
  * a FASTQ tags file used for FASTA, or the reverse.
* **Keep it with the archive.** The tags file must be stored with the compressed data. It is plain text and small (32,785 bytes for the 6.5 MB nanopore test file), so any compressor shrinks it further.
* **Header disambiguation.** The empty ` ~` added to tag-like headers is not needed in this mode, so headers really are untouched.
* **Line layout.** For FASTA, the layout is recorded in the tags file as well, so a compressor that re-wraps lines still causes no harm.
* **Atomic writes.** The tags file is written atomically, like every other output.

---

## 6. Compatibility with external compressors

I built these tools from source and tested them on a nanopore-like FASTQ (300 reads of 1–20 kb, about 0.2% non-ACGTN IUPAC codes) and a multi-record soft-masked FASTA.

| Tool | Original file | With GenZ |
|---|---|---|
| **RENANO** | Silently changes every non-ACGTN base (6,417 of 6,417 altered, e.g. `B`→`A`) | Headers carrying tags crash RENANO (header limit about 256 characters). **With `--tags`: exact restore.** Archive plus tags file: 2,985,544 bytes (original 6,565,327). |
| **CoLoRd, FASTQ** | Refuses: "Only ACGTN symbols supported inside a read" | Exact restore with `-q org`. With the default lossy qualities, every sequence and header is restored exactly and only quality values differ, as CoLoRd intends. Long headers (2,000 characters) are fine. |
| **CoLoRd, FASTA** | Refuses (same error) | Exact restore, even though CoLoRd joins each record onto one line |
| **Spring** | Not tested here (its build needs downloads this environment could not reach) | Not tested |

Notes:

* **Spring.** Published evaluations report that Spring loses non-ACGTN IUPAC codes, which GenZ addresses. They also report that it drops text after `+` on the separator line; if your `+` lines repeat the read name, the restore cannot be exact. Without `-l`, Spring accepts reads of up to 511 bases.
* **RENANO reference mode.** It takes a PAF alignment file. Align the **encoded** reads, because `fastq-encode` changes them.
* **RENANO build.** Its Makefile places `-lz` before the sources, which fails with current linkers. Build with the library last: `g++ … *.cpp -o renano -lz`.
* **Quality scores.** In the FASTQ transform, the qualities of removed bases live in the tag, so they survive even a lossy-quality compressor.

---

## 7. Multithreading

All modes share one pipeline (`src/pipeline.c`):

```
reader (main thread) ──► ring of 2·T+2 reusable job slots ──► T workers ──► ordered writer thread
```

* **Even work.**
  * Native compression cuts the input into blocks of a fixed number of residues, regardless of record boundaries, so one 248 Mbp chromosome and ten million short reads parallelise equally well.
  * The FASTQ transform uses chunks of about 4 MiB cut on 4-line record boundaries.
  * The FASTA transform uses chunks of whole records.
* **No barriers.** An idle worker always takes the next job. The writer waits only for the job it must write next, while workers keep going behind it.
* **Overlap.** Reading, encoding and writing run at the same time.
* **Bounded memory.**
  * Job buffers are recycled, so the number of jobs in flight is bounded.
  * An optional byte budget caps the data in flight, used by the FASTA transform (`-m`). A single job larger than the budget still runs.
* **Determinism.** The output is identical for any thread count.

---

## 8. Performance

Measured on one core of the build machine, writing to `/dev/null`. "Reader" is the single reader thread's throughput; it is the ceiling that more worker threads approach.

| Mode | Data | fazip 1.7 | fazip 1.8 | Throughput | Reader ceiling | Per worker thread |
|---|---|---|---|---|---|---|
| compress | 254 MB FASTA | 0.54 s | 0.21 s | 1.2 GB/s | 4.2 GB/s | 1.8 GB/s |
| decompress | same | 0.21 s | 0.10 s | 2.6 GB/s | 25 GB/s | 2.8 GB/s |
| fastq-encode | 108 MB FASTQ | 0.09 s | 0.07 s | 1.6 GB/s | 5.4 GB/s | 2.7 GB/s |
| fastq-decode | same | 0.05 s | 0.05 s | 2.4 GB/s | 5.4 GB/s | 5.4 GB/s |
| fasta-encode | 254 MB FASTA | 0.32 s | 0.14 s | 1.8 GB/s | 6.4 GB/s | 2.5 GB/s |
| fasta-decode | same | 0.10 s | 0.09 s | 2.7 GB/s | 6.4 GB/s | 5.1 GB/s |

The changes in fazip 1.8:

* **CRC-32 with PCLMULQDQ** on x86-64 CPUs that have it: 12 GB/s instead of 2 GB/s.
  * The result is identical, verified against zlib on 12,200 inputs.
  * The CPU is detected at run time, with a portable fallback.
* **Native compression packs four ordinary bases per step.** Most of a genome takes this path. The compress worker became 3× faster, and the archive is byte-identical.
* **SSE2 scan for runs of A/C/G/T/N** in the FASTA and FASTQ transforms, with a scalar fallback.
* **Branchless uppercasing**, which the compiler vectorises.
* **Per-alphabet hot paths** (fazip 1.10.1).
  * The per-read scans and the FASTQ `.genz` encoder are compiled once for DNA and once for RNA, so the alphabet is a constant inside the loops.
  * The build aligns hot loops (`-falign-loops=64 -falign-jumps=32` when the compiler supports them).
  * Measured against fazip 1.9.0, every operation is within about ±2%, with byte-identical output. Before this, adding the alphabet option had made `fastq-encode` 20% slower and FASTQ compression up to 16% slower.

With several cores, throughput rises until it reaches the reader ceiling, the disk, or the program feeding the input. Decompressing gzip with `zcat` runs at only a few hundred MB/s on one core; use a parallel or faster decompressor such as `pigz -dc`, `igzip -dc` or `zstd -dc`. `-v` prints the CPU split between reader, workers and writer, so you can see which one limits a run.

### Compared with gzip

These are single-core results from `make bench` (full report in `doc/benchmark-results.md`). Every restored file was verified byte for byte with SHA-256 and `cmp`.

| Input | GenZ size | gzip -6 size | Compress: GenZ / gzip -6 | Decompress: GenZ / gzip |
|---|---|---|---|---|
| genome.fa, 152 MB, soft-masked | **25.1%** | 33.1% | 0.15 s / 26.9 s | 0.10 s / 0.76 s |
| novaseq.fq, 162 MB, binned qualities | **18.1%** | 19.5% | 0.32 s / 14.4 s | 0.18 s / 0.66 s |
| ont.fq, 151 MB, continuous qualities | 62.8% | **49.9%** | 0.41 s / 15.8 s | 0.36 s / 1.05 s |

* **Speed.** GenZ compresses 45–180× faster than gzip -6 and decompresses 3–8× faster.
* **Memory.** GenZ uses 22–32 MiB with one thread versus 18 MiB for gzip.
* **Size on unbinned qualities.** GenZ is larger than gzip on nanopore-style data: run-length encoding cannot shrink qualities that rarely repeat, and GenZ has no entropy coder yet (see `doc/benchmark-results.md`).

---

## 9. Reliability

* **Devices and pipes are written in place.** `/dev/null`, FIFOs and sockets are opened directly and never replaced; earlier versions would have renamed a temporary file over them.
* **Atomic output.** Regular output files are written to a temporary name and renamed on success. On failure or interruption (SIGINT, SIGTERM, SIGHUP), temporary files are removed, so no truncated output is ever left behind. This covers the tags file too.
* **Optional self-check.** `--verify` decodes every chunk of the FASTA/FASTQ transforms again and compares it with the input before anything is written.
* **Safety checks.** GenZ refuses to:
  * overwrite an existing file without `-f`;
  * use the same file for input and output;
  * write binary data to a terminal.
* **Clear errors.** Malformed input is rejected with the record number, and a message such as "sequence and quality lengths differ".

---

## 10. Testing

`make test` runs 886 tests; `make check` repeats them under AddressSanitizer with UndefinedBehaviorSanitizer and under ThreadSanitizer. All pass with no findings.

The test data includes:

* **Line and file structure:** empty files, a header at end of file without a newline, CRLF and mixed line endings, blank lines, data before the first header, irregular line widths, a 3 Mbp single-line chromosome and CR/LF pairs split across read chunks.
* **Sequence content:** every IUPAC code and soft-masking, protein and random binary data.
* **Scale:** 600,000 tiny records, a 6 Mbp FASTQ read, and FASTQ with every possible quality value.
* **Headers that already end in something tag-like.**
* **A 100,000-read fuzz set** biased towards the characters that matter to the tag grammar: digits, `*`, `%`, `~`, `@`, N runs and long repeats.
* **Both case modes:** exact restore with `--keep-case`; with the default, the result is compared with the input with its sequence letters uppercased, with and without `--tags`.
* **Re-wrap simulation:** every FASTA case is passed through a simulated compressor that joins lines, re-wraps at 60 columns or converts to CRLF before decoding.
* **`--tags` checks:** exact round trips with headers untouched for every FASTQ and FASTA case (including FASTA after joining lines), plus rejection of mismatched, truncated, foreign and wrong-kind tags files.
* **Devices and FIFOs:** writing to `/dev/null` keeps it a device, and output to a FIFO works.
* **Portable code paths:** the suite also passes with `GENZ_NO_SIMD=1`. The SIMD scan and uppercasing were checked against scalar code on 200,000 random inputs.
* **FASTQ in `.genz`:**
  * every FASTQ case round-trips at two thread counts and two block sizes, including the fallback cases;
  * forcing `--fasta` or `--fastq` on the other type still round-trips;
  * stdin auto-detection, `info` and `test` work;
  * corruption of a FASTQ archive is detected.
* **RNA alphabet:** every FASTA and FASTQ case, DNA ones included, round-trips through `compress`, `fqe` and `fae` with `--alphabet rna`. Encoded sequences contain only `ACGUN`. The tests also check that the RNA alphabet packs RNA smaller, the warnings fire in both directions, and invalid values are rejected.
* **Output paths:** derived names for every command, created directories, refusal of a directory with standard input, and no overwrite without `-f`.
* **Benchmark:** `make bench` generates FASTA, NovaSeq-like and ONT-like inputs and compares GenZ with gzip (plus pigz, zstd or xz when installed) on size, time, CPU and memory. It verifies every restored file with SHA-256 and `cmp`, including the text transforms in all three modes. `tests/benchmark.py FILE...` runs the same comparison on any files.
* **Corruption:** flipped bytes and truncations of `.genz` files are detected, and no partial output is left behind.

---

## 11. Design decisions backed by measurement

* **Decimal gaps instead of a denser number encoding.** A base-18 self-delimiting encoding saves 6–16% of raw tag characters. After zstd or xz compression the result ranges from 3% smaller to 9% larger, with no consistent gain, so readable decimal was kept.
* **Gaps instead of a position bit vector.** A bit vector was 2.8–4.4× larger raw and 2–11% larger after compression. It would only pay off when roughly 10% or more of the bases are removed.
* **Where the cost really is.** Compressed as their own stream, FASTQ tags cost within 16% (ultralong reads) to 39% (short reads) of a simple estimate of their information content. A general-purpose compressor applied to whole header lines pays much more, because tags on some lines break its matching of otherwise repetitive headers. Compressors that split headers into fields avoid this; `--tags` avoids it entirely.

---

## 12. Limits

* **Case is not kept by default.** The transforms return sequence letters in uppercase unless `--keep-case` is used, so a checksum of the restored file differs from the original when the input had lowercase. Soft-masking marks repeats and is used by some tools (BLAST filtering, some aligners and genome browsers). Native `.genz` compression always keeps case.
* **FASTA transform header length.** With `--keep-case`, soft-masked chromosomes can get headers of several MB. If your compressor limits header length, use `--tags`.
* **Line lengths in the encoded file.** The FASTQ transform shortens reads that contain removed bytes. The FASTA transform keeps the original width but may shorten the last line.
* **Multi-line FASTQ** is not supported.
* **Decode with the same mode.** A file encoded with `--tags` must be decoded with the same tags file. Decoding it without one leaves the sequences in their ACGTN-only form.
* **`.genz` header lines** are limited to 16 MiB each. Files written by the original tools cannot be read; convert them by decompressing with the original tool and compressing again.
