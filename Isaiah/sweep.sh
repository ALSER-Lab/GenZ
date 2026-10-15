#!/bin/bash
# sweep.sh: thread-count sweep for the FASTA compressor and decompressor (Linux / WSL).
#
# Usage:
#   bash sweep.sh <input.fasta> [thread counts...]
#   bash sweep.sh ~/data/genome.fna 1 10 25
#
# Optional settings (put them before the command):
#   REPEATS=5      run every configuration this many times (default 1)
#   SKIP_VERIFY=1  skip the final correctness check
#   WORK=<folder>  where outputs and results go (default ~/sweep_work)
#
# It uses the programs in the same folder as this script (build them first with make).
# Output is written with > (stdout mode), so each run overwrites the same temp files
# and the disk does not fill up.

INPUT="$1"
shift
THREADS="${*:-1 10 25}"
REPEATS="${REPEATS:-1}"
WORK="${WORK:-$HOME/sweep_work}"
HERE="$(cd "$(dirname "$0")" && pwd)"
COMP="$HERE/Compression_Genome_MT"
DECOMP="$HERE/Decompression_Genome_MT"

if [ -z "$INPUT" ] || [ ! -f "$INPUT" ]; then
    echo "Usage: bash sweep.sh <input.fasta> [thread counts...]"
    echo "Input file not found: '$INPUT'"
    exit 1
fi
if [ ! -x "$COMP" ] || [ ! -x "$DECOMP" ]; then
    echo "Programs not found next to this script. Run make first."
    exit 1
fi
if [ ! -x /usr/bin/time ]; then
    echo "/usr/bin/time not found. Install it with: sudo apt install time"
    exit 1
fi

mkdir -p "$WORK"
CSV="$WORK/results.csv"
OUTCMP="$WORK/out.cmp"
RESTORED="$WORK/restored.fasta"

# Record the machine, because any time comparison needs it.
{
    echo "date:        $(date)"
    echo "input:       $INPUT ($(stat -c %s "$INPUT") bytes)"
    echo "cores:       $(nproc)"
    echo "cpu:         $(lscpu | grep 'Model name' | sed 's/.*: *//')"
    echo "ram:         $(free -h | awk '/^Mem:/ {print $2}')"
    echo "os:          $(grep PRETTY_NAME /etc/os-release | cut -d= -f2 | tr -d '"')"
    echo "compiler:    $(gcc --version | head -1)"
} | tee "$WORK/machine.txt"
echo

INSIZE=$(stat -c %s "$INPUT")
echo "program,threads,run,time_m:ss,seconds,cpu_pct,peak_kb,out_bytes,ratio,exit,md5" > "$CSV"

# Run one command under /usr/bin/time -v and append a row to the CSV.
# $1 program label, $2 threads, $3 run number, $4 output file, rest: the command
run_timed() {
    local label="$1" t="$2" run="$3" outfile="$4"
    shift 4
    local log="$WORK/time.log"
    /usr/bin/time -v -o "$log" "$@" > "$outfile"
    local wraw wall cpu rss status md5 bytes ratio
    wraw=$(awk -F': ' '/Elapsed \(wall clock\)/ {print $2}' "$log")
    wall=$(awk -F': ' '/Elapsed \(wall clock\)/ {
        n = split($2, p, ":");
        if (n == 3) s = p[1] * 3600 + p[2] * 60 + p[3]; else s = p[1] * 60 + p[2];
        printf "%.2f", s }' "$log")
    cpu=$(awk -F': ' '/Percent of CPU/ {gsub(/%/, "", $2); print $2}' "$log")
    rss=$(awk -F': ' '/Maximum resident/ {print $2}' "$log")
    status=$(awk -F': ' '/Exit status/ {print $2}' "$log")
    md5=$(md5sum "$outfile" | cut -c1-8)
    bytes=$(stat -c %s "$outfile")
    if [ "$label" = "compress" ]; then
        ratio=$(awk -v a="$INSIZE" -v b="$bytes" 'BEGIN { if (b > 0) printf "%.4f", a / b; else print "-" }')
    else
        ratio="-"
    fi
    echo "$label,$t,$run,$wraw,$wall,$cpu,$rss,$bytes,$ratio,$status,$md5" | tee -a "$CSV"
}

echo "=== compression ==="
for t in $THREADS; do
    for r in $(seq 1 "$REPEATS"); do
        run_timed compress "$t" "$r" "$OUTCMP" "$COMP" -i "$INPUT" -t "$t"
    done
done

echo
echo "=== decompression (uses the last compressed output) ==="
for t in $THREADS; do
    for r in $(seq 1 "$REPEATS"); do
        run_timed decompress "$t" "$r" "$RESTORED" "$DECOMP" -i "$OUTCMP" -t "$t"
    done
done

echo
echo "=== results ==="
column -t -s, "$CSV" 2>/dev/null || cat "$CSV"
echo
echo "Compressed file md5 values (all compress rows should match, whatever the thread count):"
awk -F, '$1 == "compress" {print $11}' "$CSV" | sort | uniq -c

if [ -z "$SKIP_VERIFY" ]; then
    echo
    echo "=== correctness check: input vs restored ==="
    cmp -s "$INPUT" "$RESTORED" && echo "plain byte comparison:         IDENTICAL" \
        || echo "plain byte comparison:         differs (expected if the input has lowercase letters, Windows line endings or other line wrapping)"
    if diff -q <(grep '>' "$INPUT" | tr -d '\r') <(grep '>' "$RESTORED" | tr -d '\r') > /dev/null; then
        echo "header lines:                  IDENTICAL"
    else
        echo "header lines:                  DIFFER"
    fi
    if cmp -s <(grep -v '>' "$INPUT" | tr -d '\r\n') <(grep -v '>' "$RESTORED" | tr -d '\r\n'); then
        echo "sequence letters (exact case): IDENTICAL"
    else
        echo "sequence letters (exact case): differ"
    fi
    if cmp -s <(grep -v '>' "$INPUT" | tr -d '\r\n' | tr 'a-z' 'A-Z') <(grep -v '>' "$RESTORED" | tr -d '\r\n'); then
        echo "sequence letters (ignoring case): IDENTICAL"
    else
        echo "sequence letters (ignoring case): DIFFER  <-- investigate"
    fi
fi

echo
echo "Saved: $CSV and $WORK/machine.txt"