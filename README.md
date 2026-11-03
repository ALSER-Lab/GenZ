# GenZ

GenZ is a fast, lossless, multithreaded compressor for DNA and RNA sequence files (FASTA and FASTQ).
Every file is restored byte for byte, including soft-masked (lowercase) bases, IUPAC codes, gaps, headers, line widths and line endings.

## Features
  * Lossless: decompression reproduces the input exactly. Every block carries two CRC-32 checksums, so damaged or truncated archives are reported instead of producing wrong output.
  * Fast and multithreaded: compression and decompression scale across all available CPU cores, and are many times faster than gzip.
  * Smaller than gzip on genome assemblies and Illumina reads. FASTA bases are packed at 2 bits per base; FASTQ headers, qualities and bases are each coded separately.
  * Full support for non-ACGT data: every IUPAC code (N R Y S W K M B D H V), gaps and any other byte are kept, where many tools drop or alter them.
  * DNA or RNA alphabets (`--alphabet dna|rna`), recorded in the archive so decompression needs no options.
  * ACGTN-only compatibility mode (`fastq-encode` / `fasta-encode`): moves every non-ACGTN base into a compact tag (in the header or a separate file), so that compressors that only accept A, C, G, T and N (e.g. Spring, RENANO, CoLoRd) can be used, then restores the original 

-----

## Installation

GenZ is written in C11 and has no dependencies beyond a C compiler and `make`.

```bash
git clone https://github.com/ALSER-Lab/GenZ.git
cd GenZ
make
./genz help
```

Optionally, run the test suite with `make check`.

-----

## Usage

```
genz <command> [options] [FILE]

Commands:
  compress,   c     compress a FASTA or FASTQ file to .genz
  decompress, d     restore the original FASTA or FASTQ file
  test,       t     decode a .genz file and verify every checksum
  info,       i     print summary statistics of a .genz file
  fastq-encode, fqe move non-ACGTN bases and their qualities of a FASTQ
                    file into the headers, for ACGTN-only FASTQ compressors
  fastq-decode, fqd restore the original FASTQ file
  fasta-encode, fae move non-ACGTN bytes of a FASTA file into the headers,
                    for ACGTN-only FASTA compressors
  fasta-decode, fad restore the original FASTA file
  help [COMMAND]    show help for a command
  version           print version information
```

Run `genz help <command>` for the full help of any command.

### Common options
```
  -i, --input FILE     input file ('-' or omitted: standard input)
  -o, --output PATH    output file, or a directory (existing or ending in
                       '/') where a name is derived from the input file;
                       missing directories are created ('-' or omitted:
                       standard output)
  -t, --threads N      worker threads (default: all CPU cores)
  -f, --force          overwrite existing output; allow binary output to a terminal
  -v, --verbose        report sizes, ratio and throughput on stderr
  -q, --quiet          suppress warnings
  -h, --help           show help
```

-----

## Compression

```
Usage: genz compress [options] [FILE]

  --fasta, --fastq       force the input type instead of detecting it
  --alphabet dna|rna     which four bases are packed at 2 bits: A C G T
                         (dna, default) or A C G U (rna); every other base
                         is stored as an exception
  -b, --block-size SIZE  residues (FASTA) or bytes (FASTQ) per block, with
                         optional K/M/G suffix, 64K-256M (default: 1M)
```

### Examples
```bash
# compress a genome with 16 threads
genz compress -t 16 -o GRCh38.genz GRCh38.fna

# compress reads into a directory (creates results/reads.fq.genz)
genz compress reads.fq -o results/

# compress from a pipe
zcat genome.fna.gz | genz c > genome.genz
```

## Decompression

`genz decompress` needs no options beyond input and output: the alphabet and file type are stored in the archive.

### Examples
```bash
genz decompress -o GRCh38.fna GRCh38.genz
genz decompress results/reads.fq.genz -o restored/   # creates restored/reads.fq

# check an archive without writing anything
genz test GRCh38.genz && echo intact

# show sizes, record counts and ratio
genz info GRCh38.genz
```

-----

## ACGTN-only compatibility mode

```
Usage: genz fastq-encode | fasta-encode [options] [FILE]

  --tags FILE          write the tags to FILE instead of the headers, which
                       stay untouched (for compressors that limit header length)
  --alphabet dna|rna   what stays in the sequence: A C G T N (dna, default)
                       or A C G U N (rna)
  --keep-case          keep lowercase exactly (by default sequence letters
                       are uppercased)
  --verify             decode every chunk again and compare it with the input
                       before writing
  -m, --memory SIZE    fasta-encode only: approximate memory limit, e.g. 2G

Usage: genz fastq-decode | fasta-decode [options] [FILE]

  --tags FILE          read the tags from FILE (if --tags was used to encode)
  -m, --memory SIZE    fasta-decode only: approximate memory limit
```

Without `--keep-case`, sequence letters are restored in uppercase; everything else is exact. Use `--keep-case` for a byte-for-byte round trip.

### Examples
```bash
# FASTQ: encode, compress with any ACGTN-only tool, then restore
genz fqe --keep-case --verify -o reads.acgtn.fq reads.fq
genz fqd -o reads.restored.fq reads.acgtn.fq

# FASTA, keeping the tags in a separate file so headers stay untouched
genz fae --keep-case --tags genome.tags -o genome.acgtn.fa genome.fa
genz fad --tags genome.tags -o genome.restored.fa genome.acgtn.fa
```

-----

## More information
  * [FEATURES.md](FEATURES.md): detailed description of every feature and the file format.
  * `man doc/genz.1`: manual page.

