# GenZ

**Fast, lossless compression for DNA and RNA sequence files.**

---

## What GenZ does

Sequencing produces enormous files. GenZ makes them smaller, quickly, without losing a single character.

It works with the two most common sequence file types:

* **FASTA**: genomes and reference sequences
* **FASTQ**: raw sequencing reads, with their quality scores

## Main features

**🧬 Nothing is lost.**
Every file comes back exactly as it was, character for character. Lowercase letters, line layout and unusual symbols are all preserved.

**🔤 Full support for ambiguous bases.**
Real sequence data contains more than A, C, G and T. GenZ handles every IUPAC code (N, R, Y, W, S and the rest), gaps and any other character, where many tools quietly drop or alter them.

**⚡ Very fast.**
GenZ compresses many times faster than gzip, and uses all the processor cores you give it.

**📦 Smaller files for genomes and Illumina reads.**
On genome files and Illumina-style reads, GenZ produces smaller files than gzip.

**🤝 Makes your files work with other compressors.**
Some popular compressors (such as Spring, RENANO and CoLoRd) only accept the letters A, C, G, T and N, and fail or silently change anything else. GenZ can tidy a file so these tools accept it, set the other characters aside, and put them back afterwards.

**🧪 DNA or RNA.**
Choose the alphabet that fits your data: DNA (A, C, G, T) or RNA (A, C, G, U).

**🗂️ Your choice of where the extra information goes.**
The characters GenZ sets aside can be stored inside the file itself (the default) or in a small separate file, for tools that are strict about the file's contents.

**🛡️ Safe by design.**
* GenZ checks its own work and reports any damage to a compressed file.
* It never leaves a half-written file behind if something goes wrong.
* It won't overwrite your files unless you ask it to.

**📁 Easy to use.**
Point GenZ at a file and a folder, and it names the output for you. It also works in pipelines with other command-line tools.

## How it compares with gzip

From tests on genome, Illumina and nanopore files:

| | Genome file | Illumina reads | Nanopore reads |
|---|---|---|---|
| **Speed** | ✅ much faster | ✅ much faster | ✅ much faster |
| **File size** | ✅ smaller | ✅ smaller | ❌ larger (being improved) |
| **Gets the original back exactly** | ✅ | ✅ | ✅ |

## Getting started

```
make                                                  # build GenZ
genz compress reads.fq -o results/                    # creates results/reads.fq.genz
genz decompress results/reads.fq.genz -o restored/   # restored/reads.fq, identical to the original
genz help                                             # see everything GenZ can do
```

## Help page

Type `genz help` (or `genz --help`) to see this page:

```
GenZ 1.0.0 - lossless, multithreaded FASTA/FASTQ compression

Usage:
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

Common options:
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

Examples:
  genz compress -t 16 -o GRCh38.genz GRCh38.fna
  genz decompress -o GRCh38.fna GRCh38.genz
  zcat genome.fna.gz | genz c > genome.genz
  genz test genome.genz && echo intact
  genz fqe --verify -o reads.acgtn.fq reads.fq  # then run any FASTQ compressor
  genz fae --verify -o genome.acgtn.fa genome.fa # then run any FASTA compressor
  genz fqe --tags reads.tags -o reads.acgtn.fq reads.fq   # headers untouched

Decompression reproduces the input byte for byte: soft-masked (lowercase)
bases, every IUPAC code (N R Y S W K M B D H V), gaps and any other byte,
header lines, line width, blank lines and LF/CRLF endings are all kept.

Run 'genz help <command>' for command-specific options.
```

### Options for each command

Type `genz help <command>` for the full help of one command. These are the options each command accepts.

**Options that work with every command**

| Option | What it does |
|---|---|
| `-i FILE` | The file to read (you can also just put the file name at the end) |
| `-o PATH` | Where to write the result: a file name or a folder. Without it, the result goes to the screen or the next program in a pipeline. |
| `-t N` | How many processor cores to use (default: all of them) |
| `-f` | Allow overwriting an existing file |
| `-v` | Show sizes, speed and timing when finished |
| `-q` | Hide warnings |
| `-h` | Show help |

**`compress`**: make a FASTA or FASTQ file smaller

| Option | What it does |
|---|---|
| `--alphabet dna` / `rna` | Whether your data is DNA (A C G T, the default) or RNA (A C G U) |
| `--fasta` / `--fastq` | Say what kind of file it is (normally detected automatically) |
| `-b SIZE` | How much data each piece of work holds (default: 4M; rarely needs changing) |

**`decompress`**: get the original file back

No extra options needed. GenZ remembers everything it needs inside the compressed file.

**`test`**: check that a compressed file is undamaged, without writing anything

**`info`**: show a summary of a compressed file (size, number of sequences, and so on)

**`fastq-encode`** and **`fasta-encode`**: prepare a file for other compressors

| Option | What it does |
|---|---|
| `--alphabet dna` / `rna` | Which letters stay in the sequence: A C G T N (default) or A C G U N |
| `--tags FILE` | Keep the set-aside characters in a separate file instead of the file itself |
| `--keep-case` | Keep lowercase letters exactly (by default they become uppercase) |
| `--verify` | Double-check the result before writing it |
| `-m SIZE` | `fasta-encode` only: limit how much memory is used, e.g. `2G` |

**`fastq-decode`** and **`fasta-decode`**: undo the preparation and get the original back

| Option | What it does |
|---|---|
| `--tags FILE` | Needed only if you used `--tags` when encoding: the same file |
| `-m SIZE` | `fasta-decode` only: limit how much memory is used |

## Learn more

* [FEATURES.md](FEATURES.md): the full description of every feature
* `genz help <command>`: help for any command

## Authors

*Add the team members' names here.*
