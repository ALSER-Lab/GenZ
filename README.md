# GenZ: A Lossless Multithreaded Compressor for DNA and RNA Sequence Files

GenZ is a command-line tool for lossless compression and decompression of FASTA FASTQ, and FASTR files. Native `.genz` compression preserves the original input byte for byte, including headers, sequence characters, lowercase bases, IUPAC ambiguity codes, gaps, quality scores, line wrapping, and line endings.

GenZ also provides **ACGTN-only compatibility transforms** for working with external sequence compressors that do not accept non-ACGTN characters. These transforms produce FASTA/FASTQ text, not `.genz` archives.


## Table of Contents

- [Getting Started](#started)
- [Key Idea](#idea)
- [Features](#features)
- [Using GenZ](#usage)
- [ACGTN-Only Compatibility Mode](#compat)
- [Directory Structure](#directory)
- [Testing](#testing)
- [Getting Help](#contact)

## <a name="started"></a>Getting Started

### Requirements

- A POSIX-compatible environment, a C11 compiler, `make`, and pthreads for building GenZ.
- `python3`, `bash`, and standard command-line utilities for the automated tests (`tests/run_tests.sh` uses GNU-style utilities); `cmp` for the file-comparison examples below.
- `unzip` if starting from the provided ZIP archive.

### Build from the source ZIP

The supplied archive is named `GenZ-main(1).zip`. From the directory containing that file, run:

```sh
unzip 'GenZ-main(1).zip'
cd GenZ-main
make clean
make
./genz help
```

If the archive has a different name, substitute its actual filename. **Run `make clean` before `make`** when using this archive: it includes a prebuilt `genz` executable, and a plain `make` might otherwise reuse it instead of compiling the current source. The build creates `./genz` in the project directory.

### First round trip

These commands create their own small FASTA input, so no example dataset is required:

```sh
printf '>seq1\nACGTRYNacgt\n' > example.fa
./genz compress -o example.genz example.fa
./genz test example.genz
./genz info example.genz
./genz decompress -o example.restored.fa example.genz
cmp example.fa example.restored.fa
```

If `cmp` prints nothing and exits successfully, the original and restored files are byte-for-byte identical. Use different output names or `-f` if an output already exists; GenZ does not overwrite existing files by default.

### Optional local installation

From the project directory, the Makefile can install the executable and manual page under a chosen prefix:

```sh
make install PREFIX="$HOME/.local"
"$HOME/.local/bin/genz" help
```

After installation, `genz` can be used without `./` if its installation directory is in your shell's `PATH`. All examples in this README use `./genz` and assume you are working from the project directory, so installation is not required.

## <a name="idea"></a>The Key Idea

FASTA and FASTQ contain DNA/RNA sequences together with information that must be preserved for exact reconstruction: headers, lowercase bases, ambiguity codes, line formatting, and, in FASTQ, quality scores. GenZ separates sequence content from this additional information and encodes them in a reversible form. In DNA mode, A, C, G, and T can be represented using two bits per base; in RNA mode, A, C, G, and U are the packed alphabet. Other characters and relevant formatting information are retained so that decompression restores the original bytes.

Data is processed in blocks with multiple threads. The native archive format includes checksums, which `decompress` and `test` use to detect corruption.

A separate compatibility mode transforms FASTA/FASTQ sequences to contain only ACGTN (or ACGUN in RNA mode), while recording the removed information in header tags or a separate tags file. A matching decode command reverses the transformation.

## <a name="features"></a>Features

- **Byte-exact native compression:** Preserves FASTA/FASTQ content, case, headers, quality scores, and line endings.
- **Multithreaded processing:** Supports `-t` to select 1–1024 worker threads; the default uses the available online CPUs.
- **IUPAC and additional characters:** Preserves ambiguity codes, `U`, gaps, lowercase sequence characters, and other bytes.
- **DNA/RNA modes:** Choose `--alphabet dna` (default) or `--alphabet rna` when compressing or encoding.
- **Automatic native input detection:** A file beginning with `@` is treated as FASTQ; otherwise the native compressor uses FASTA. Use `--fasta` or `--fastq` to override detection.
- **Integrity checking:** `test` verifies archive checksums without writing a restored file; `info` displays archive metadata.
- **ACGTN-only transforms:** `fastq-encode`/`fastq-decode` and `fasta-encode`/`fasta-decode` support reversible compatibility workflows.
- **File and stream I/O:** Use filenames, `-i`/`-o`, or standard input/output. File outputs are written through temporary files and renamed on success.

## <a name="usage"></a>Using GenZ

The command-line structure is:

```text
./genz <command> [options] [FILE]
```

Put the command **before** its options: `./genz compress --alphabet rna transcripts.fa` is valid; `./genz --alphabet rna compress transcripts.fa` is not.

| Command | Alias | Purpose |
| --- | --- | --- |
| `compress` | `c` | Compress FASTA/FASTQ into a `.genz` archive |
| `decompress` | `d` | Restore the original file from a `.genz` archive |
| `test` | `t` | Verify an archive without writing the original file |
| `info` | `i` | Display archive information |
| `fastq-encode` | `fqe` | Convert FASTQ to an ACGTN-only form with restoration tags |
| `fastq-decode` | `fqd` | Restore FASTQ after encoding |
| `fasta-encode` | `fae` | Convert FASTA to an ACGTN-only form with restoration tags |
| `fasta-decode` | `fad` | Restore FASTA after encoding |
| `help [COMMAND]` | — | Show general or command-specific help |
| `version` | — | Show the program version |

### Common options

| Option | Meaning |
| --- | --- |
| `-i, --input FILE` | Read from a file; `-` or omission means standard input |
| `-o, --output PATH` | Write to a file or output directory; `-` or omission means standard output |
| `-t, --threads N` | Worker threads, from 1 to 1024 (default: online CPUs) |
| `-f, --force` | Allow replacement of an existing output file |
| `-v, --verbose` | Show processing statistics |
| `-q, --quiet` | Suppress warnings |
| `-h, --help` | Show command help |

Check the exact options for a command with `./genz help compress`, `./genz help fastq-encode`, etc. Not every common option applies to every command (for example, `info` only accepts input and help options).

### Compression and decompression

```sh
# Compress a FASTA file using four worker threads.
./genz compress -t 4 -o example-4threads.genz example.fa

# Verify integrity and restore the file.
./genz test example-4threads.genz
./genz decompress -o example-4threads.restored.fa example-4threads.genz
cmp example.fa example-4threads.restored.fa

# Inspect archive information.
./genz info example-4threads.genz
```

The examples above assume that the output filenames do not already exist. For reruns, remove the earlier outputs or add `-f` to commands that write files.

Additional compression options:

- `--fasta` or `--fastq`: explicitly choose the native input format.
- `--alphabet dna|rna`: choose the packed alphabet (default: `dna`). The choice is stored in the archive, so decompression does not need it again.
- `-b, --block-size SIZE`: choose a block size from `64K` to `256M` (default: `1M`); the size is counted in residues for FASTA and bytes for FASTQ.

Examples using FASTQ, RNA, directories, and pipes:

```sh
# Create a small FASTQ example and compress it.
printf '@read1\nACGTRyN\n+\nIIIIIII\n' > reads.fastq
./genz compress -o reads.genz reads.fastq
./genz decompress -o reads.restored.fastq reads.genz
cmp reads.fastq reads.restored.fastq

# Compress in RNA mode.
./genz compress --alphabet rna -o rna.genz example.fa
./genz decompress -o rna.restored.fa rna.genz
cmp example.fa rna.restored.fa

# Write an archive into a directory and restore it from there.
./genz compress -o compressed/ example.fa
./genz decompress -o restored/ compressed/example.fa.genz
cmp example.fa restored/example.fa

# Use standard input and output.
cat example.fa | ./genz c > piped.genz
./genz d < piped.genz > piped.restored.fa
cmp example.fa piped.restored.fa
```

## <a name="compat"></a>ACGTN-Only Compatibility Mode

The compatibility commands do **not** compress a file into `.genz`. They rewrite FASTA or FASTQ sequence lines using only A, C, G, T, N (or A, C, G, U, N with `--alphabet rna`). Information needed to reconstruct the original file is stored either in compact header tags (default) or in a separate file (`--tags FILE`). These encoded files may then be passed through an external compressor, subject to that compressor's handling of headers, quality strings, and record layout.

Use `--keep-case` during encoding for a byte-for-byte round trip. Without it, sequence letters are restored in uppercase. FASTQ compatibility encoding expects four-line FASTQ records.

### Options for compatibility encoding

| Option | Purpose |
| --- | --- |
| `--alphabet dna|rna` | Choose ACGTN or ACGUN as the kept sequence alphabet |
| `--keep-case` | Preserve lowercase characters for exact restoration |
| `--verify` | Decode and compare each encoded chunk against the input before writing |
| `--tags FILE` | Save restoration tags separately rather than adding them to headers |
| `-m, --memory SIZE` | Limit approximate in-flight memory for `fasta-encode` only (default: about one quarter of physical memory) |

The decoding commands accept `--tags FILE` when a separate tags file was used for encoding. `fasta-decode` also supports `-m, --memory SIZE`.

### FASTQ example: header tags

```sh
./genz fastq-encode --keep-case --verify -o reads.acgtn.fastq reads.fastq
./genz fastq-decode -o reads.decoded.fastq reads.acgtn.fastq
cmp reads.fastq reads.decoded.fastq
```

### FASTQ example: separate tags file

```sh
./genz fastq-encode --keep-case --verify --tags reads.tags -o reads.tagged.fastq reads.fastq
./genz fastq-decode --tags reads.tags -o reads.untagged.fastq reads.tagged.fastq
cmp reads.fastq reads.untagged.fastq
```

### FASTA example: separate tags file

```sh
./genz fasta-encode --keep-case --verify --tags example.tags -o example.tagged.fa example.fa
./genz fasta-decode --tags example.tags -o example.untagged.fa example.tagged.fa
cmp example.fa example.untagged.fa
```

In an external-compressor workflow, compress the **encoded** file, decompress it using that external tool, and only then use the matching `*-decode` command. Keep any separate tags file alongside the external compressed data. The external tool must preserve the information required by the chosen transform for exact restoration.

## <a name="directory"></a>Directory Structure

Selected files and directories in the supplied source archive:

```text
GenZ-main/
├── Makefile             Build, test, and installation targets
├── README.md            Project documentation
├── FEATURES.md          Detailed features and file/tag formats
├── test_genz.sh         Round-trip checker for user-supplied files
├── src/                 C11 implementation and headers
├── doc/
│   └── genz.1           Command-line manual page
└── tests/
    ├── run_tests.sh     Automated test suite
    ├── gen_cases.py     FASTA test-data generator
    ├── gen_fastq_cases.py  FASTQ test-data generator
    └── check_*.py       Output-validation utilities
```

## <a name="testing"></a>Testing

The provided ZIP does not mark `tests/run_tests.sh` as executable. Fix its permission once from the project directory before using the Makefile's test target:

```sh
chmod +x tests/run_tests.sh
make test
```

`make test` builds the normal executable if needed and runs `tests/run_tests.sh`. It requires `python3`. The Makefile also provides `make asan` and `make tsan` to build sanitizer-enabled binaries, and `make check` to run the suite under those sanitizers; these additional builds require compatible compiler/runtime sanitizer support.

To test both native compression and compatibility transformations on your own **uncompressed** FASTA/FASTQ files, run from the project directory:

```sh
bash test_genz.sh example.fa reads.fastq
```

The script selects FASTA/FASTQ based on the extensions `.fa`, `.fna`, `.fasta`, `.fq`, or `.fastq`. It verifies round trips with `cmp` and writes its test outputs into a temporary `genz-test.*` directory in the project folder. It needs `bash`, `make`, and `cmp`.

## <a name="contact"></a>Getting Help

Run `./genz help` for the command list, or `./genz help <command>` for detailed options. See [FEATURES.md](FEATURES.md) for more information about the archive format and compatibility tags. The installed manual page is `genz(1)` (`doc/genz.1` in the source tree).
