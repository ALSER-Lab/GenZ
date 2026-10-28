# Isaiah's Working Copy

Working copy of the multithreaded FASTA compressor and decompressor, based on Anushka's
`Compression_Genome_MT.c` and `Decompression_Genome_MT.c`. I use it to review, test and
improve the code.

## Files
- `Compression_Genome_MT.c`, `Decompression_Genome_MT.c`: the compressor and decompressor
- `chrom_thread.c`, `chrom_thread.h`: per-chromosome worker thread used by the compressor
- `output_util.h`: helper that opens an output file without overwriting an existing one
- `Makefile`: builds both programs on Linux or WSL
- `benchmark.ps1`: Windows PowerShell script that reports wall time, CPU time, CPU use and peak RAM
- `small.fasta`: tiny test file

## Changes from the original
- Decompressor: replaced the POSIX-only `open_memstream` with `tmpfile()` (the approach
  `chrom_thread.c` already uses), so it also builds on Windows with llvm-mingw.
- Added `-o <file>` to both programs. An existing file is never overwritten: `out.cmp`
  becomes `out_1.cmp` and a note is printed. `-o -` writes to stdout.
- Added a Makefile and `benchmark.ps1`.

## Build and run on Linux or WSL
```
make
./Compression_Genome_MT -i <input.fasta> -t <threads> -o <output.cmp>
./Decompression_Genome_MT -i <output.cmp> -t <threads> -o <restored.fasta>
```
Without `-o`, output goes to stdout, so the original style still works:
`./Compression_Genome_MT -i <input> -t <threads> > <output>`

Time and peak memory (install the tool once with `sudo apt install time`):
```
/usr/bin/time -v ./Compression_Genome_MT -i <input> -t <threads> -o <output.cmp>
```

## Build and run on Windows (PowerShell)
Tested with llvm-mingw (clang 22.1.8, POSIX threads), where `gcc` is clang.
```
cd C:\Users\kosmi\vscode_code\FASTA\Isaiah
Set-ExecutionPolicy -Scope Process -ExecutionPolicy Bypass

gcc -o Compression_Genome_MT.exe Compression_Genome_MT.c chrom_thread.c -lpthread
gcc -o Decompression_Genome_MT.exe Decompression_Genome_MT.c -lpthread

.\benchmark.ps1 -ExePath .\Compression_Genome_MT.exe -Args "-i small.fasta -t 2" -OutFile small.cmp
.\benchmark.ps1 -ExePath .\Decompression_Genome_MT.exe -Args "-i small.cmp -t 2" -OutFile small_out.fasta
cmd /c "findstr /v ^> small.fasta small_out.fasta"
```
The last line prints the sequence letters of both files so they can be compared by eye.

Optional, on the full human genome (about 3 GB, download it separately, it is not in this repo):
```
.\benchmark.ps1 -ExePath .\Compression_Genome_MT.exe -Args "-i GCF_000001405.40_GRCh38.p14_genomic.fna -t 25" -OutFile CompressedFile
.\benchmark.ps1 -ExePath .\Decompression_Genome_MT.exe -Args "-i CompressedFile -t 25" -OutFile DecompressedFile
```

Do not redirect binary output with `>` in PowerShell, because it can corrupt the file.
`benchmark.ps1` avoids this, and so does `-o`. The `-o` option has only been tested on
Linux and WSL so far.

## Status
- Round trip checked on `small.fasta` and on `Anushka/DNAIndexing/dna_sequences.fasta`
  (sequence letters identical) on Linux and WSL, and on `small.fasta` on Windows.
- Full human genome (GRCh38.p14), Ubuntu VM with 4 cores and 15 GB RAM, `-t 25`:
  compression and decompression both finished with exit status 0.
  Compression took about 1m27s (peak RAM about 4.8 GB), decompression about 5m14s
  (peak RAM about 5.5 GB). The compressed file was about 748 MB.
- A byte-level comparison of the restored full genome against the original has not been
  completed yet.

## Known limitations
- Bases are converted to uppercase during compression, so lowercase (soft-masked) letters
  in the input come back as uppercase.
- The restored FASTA is rewrapped to 80 characters per line. A plain byte comparison
  (`cmp`, `fc`) can report differences even when the sequence letters are identical, so
  compare the sequence letters and keep the uppercase point above in mind.