#!/usr/bin/env bash
# Round-trip, integrity and CLI tests for genz.  Usage: run_tests.sh [path/to/genz]
set -u
BIN=${1:-./genz}
HERE=$(cd "$(dirname "$0")" && pwd)
# refuse to test a binary that is older than the sources it was built from
if [ -n "$(find "$HERE/../src" -newer "$BIN" -name '*.[ch]' 2>/dev/null | head -1)" ]; then
    echo "error: $BIN is older than the sources; rebuild it first (make)" >&2
    exit 2
fi
TMP=$HERE/tmp
CASES=$TMP/cases
mkdir -p "$TMP"
[ -f "$CASES/genome_like.fa" ] || python3 "$HERE/gen_cases.py" "$CASES"
FQ=$TMP/fastq
[ -f "$FQ/huge_read.fq" ] || python3 "$HERE/gen_fastq_cases.py" "$FQ"

pass=0; fail=0
ok()  { pass=$((pass+1)); }
bad() { fail=$((fail+1)); echo "FAIL: $*"; }

# 1. byte-exact round trip for every case, thread count and block size
for f in "$CASES"/*.fa; do
    name=$(basename "$f")
    [ "$name" = too_long_header.fa ] && continue
    for t in 1 2 3 8; do
        for b in 64K 4M; do
            if "$BIN" compress -q -f -t $t -b $b -i "$f" -o "$TMP/x.genz" &&
               "$BIN" decompress -q -f -t $t -i "$TMP/x.genz" -o "$TMP/x.out" &&
               cmp -s "$f" "$TMP/x.out"; then ok; else bad "round trip $name t=$t b=$b"; fi
        done
    done
done

# 2. streaming through pipes
f=$CASES/genome_like.fa
if cat "$f" | "$BIN" c -t 4 -b 64K | "$BIN" d -t 3 | cmp -s - "$f"; then ok; else bad "stdin/stdout pipe"; fi

# 3. test / info
"$BIN" c -f -q -b 64K "$f" -o "$TMP/g.genz"
if "$BIN" test -q "$TMP/g.genz"; then ok; else bad "test on intact file"; fi
recs=$(grep -c '^>' "$f")
if "$BIN" info "$TMP/g.genz" | grep -q "records: *$recs\$"; then ok; else bad "info record count"; fi
if "$BIN" info - < "$TMP/g.genz" >/dev/null; then ok; else bad "info from stdin"; fi

# 4. corruption and truncation are detected
size=$(stat -c %s "$TMP/g.genz")
for off in 30 1000 $((size/2)) $((size-40)); do
    cp "$TMP/g.genz" "$TMP/c.genz"; rm -f "$TMP/c.out"
    printf '\x5a' | dd of="$TMP/c.genz" bs=1 seek=$off conv=notrunc status=none
    if cmp -s "$TMP/g.genz" "$TMP/c.genz"; then
        printf '\x00' | dd of="$TMP/c.genz" bs=1 seek=$off conv=notrunc status=none
    fi
    if "$BIN" test -q "$TMP/c.genz" 2>/dev/null; then bad "corruption at $off not detected"; else ok; fi
    if "$BIN" d -q -f "$TMP/c.genz" -o "$TMP/c.out" 2>/dev/null; then bad "decompress accepted corruption at $off"; else ok; fi
    [ -e "$TMP/c.out" ] && bad "partial output left after failure at $off" || ok
done
for cut in 10 100 $((size/3)) $((size-1)); do
    head -c $cut "$TMP/g.genz" > "$TMP/t.genz"
    if "$BIN" test -q "$TMP/t.genz" 2>/dev/null; then bad "truncation at $cut not detected"; else ok; fi
done
if "$BIN" d -q "$f" >/dev/null 2>&1; then bad "plain FASTA accepted as .genz"; else ok; fi

# 5. CLI behaviour
"$BIN" --help | grep -q "Usage:" && ok || bad "--help"
"$BIN" help compress | grep -q -- "--block-size" && ok || bad "help compress"
"$BIN" c -h | grep -q -- "--threads" && ok || bad "c -h"
"$BIN" --version | grep -q "GenZ" && ok || bad "--version"
"$BIN" bogus 2>/dev/null; [ $? -eq 2 ] && ok || bad "unknown command exit code"
"$BIN" c -t 0 "$f" 2>/dev/null; [ $? -eq 2 ] && ok || bad "-t 0 rejected"
"$BIN" c -b 1K "$f" 2>/dev/null; [ $? -eq 2 ] && ok || bad "-b 1K rejected"
"$BIN" c -q "$f" -o "$TMP/g.genz" 2>/dev/null && bad "overwrote without -f" || ok
"$BIN" c -q "$CASES/too_long_header.fa" -o "$TMP/h.genz" 2>/dev/null && bad "oversized header accepted" || ok
[ -e "$TMP/h.genz" ] && bad "output left after failed compress" || ok
ls "$TMP"/*.tmp.* >/dev/null 2>&1 && bad "temporary files left behind" || ok

# 6. FASTQ: byte-exact round trip, ACGT-only output, --verify
for f in "$FQ"/*.fq; do
    name=$(basename "$f")
    case $name in bad_*) continue;; esac
    for t in 1 3 8; do
        if "$BIN" fqe -q -f --keep-case --verify -t $t "$f" -o "$TMP/e.fq" &&
           "$BIN" fqd -q -f -t $t "$TMP/e.fq" -o "$TMP/d.fq" &&
           cmp -s "$f" "$TMP/d.fq"; then ok; else bad "fastq round trip $name t=$t"; fi
    done
    if python3 "$HERE/check_encoded.py" "$f" "$TMP/e.fq" >/dev/null; then ok; else bad "encoded $name has non-ACGT sequence"; fi
done
if cat "$FQ/illumina.fq" | "$BIN" fqe --keep-case -t 4 | "$BIN" fqd -t 2 | cmp -s - "$FQ/illumina.fq"; then ok; else bad "fastq pipe"; fi
# a header that already ends in a tag-like suffix must survive
"$BIN" fqe "$FQ/tricky.fq" | grep -q '^@fake_tag_acgt ~4RA ~$' && ok || bad "empty tag for tag-like header"
"$BIN" fqe --keep-case "$FQ/tricky.fq" | grep -q '^@genuineN ~4YI2RI2\*4RI1yI$' && ok || bad "minimal tag for genuineN (--keep-case)"
"$BIN" fqe "$FQ/tricky.fq" | grep -q '^@genuineN ~4YI2RI2\*4RI1YI$' && ok || bad "minimal tag for genuineN (default)"
"$BIN" fqe "$FQ/tricky.fq" | grep -A1 '^@lower' | tail -1 | grep -q '^ACGTNACGTN$' && ok || bad "lowercase acgtn kept as ACGTN by default"
"$BIN" fqe "$FQ/tricky.fq" | grep -q '^@dots ~1\*40\.I$' && ok || bad "run tag for dots"
for f in "$FQ"/bad_*.fq; do
    rm -f "$TMP/b.fq"
    "$BIN" fqe -q "$f" -o "$TMP/b.fq" 2>/dev/null && bad "malformed $(basename "$f") accepted" || ok
    [ -e "$TMP/b.fq" ] && bad "output left for $(basename "$f")" || ok
done
"$BIN" fqe "$FQ/bad_lengths.fq" 2>&1 >/dev/null | grep -q "record 1 (line 1): sequence and quality lengths differ" && ok || bad "error message"
printf '@a ~5RI\nAC\n+\nII\n' | "$BIN" fqd -q >/dev/null 2>&1 && bad "inconsistent tag accepted" || ok
"$BIN" fqe "$FQ/all_qualities.fq" | grep -q '^@q64 ~2R%t$' && ok || bad "'@' quality escaped as %t"
"$BIN" fqe "$FQ/all_qualities.fq" | grep -q '^@q37 ~2R%p$' && ok || bad "'%' quality escaped as %p"
"$BIN" fqe "$FQ/all_qualities.fq" | grep -q '^@allat ~R%tY%tS%tW%tK%t$' && ok || bad "all-@ read"
"$BIN" fqe "$FQ/tricky.fq" | grep -q '^@allR ~\*50R#$' && ok || bad "leading gap 0 omitted"
[ "$(printf '@a ~0R5\nAC\n+\nII\n' | "$BIN" fqd)" = "$(printf '@a\nRAC\n+\n5II')" ] && ok || bad "explicit gap 0 still decodes"
[ "$(printf '@a ~1%%40%%t\nAC\n+\nII\n' | "$BIN" fqd)" = "$(printf '@a\nA@C\n+\nI@I')" ] && ok || bad "%40 and %t both decode to @"
"$BIN" help fastq-encode | grep -q "~4RA2YF" && ok || bad "help fastq-encode"
"$BIN" fqd --verify x 2>/dev/null; [ $? -eq 2 ] && ok || bad "--verify only for fqe"

# 7. FASTA text mode: byte-exact round trip, ACGTN-only output, no '>' in tags
for f in "$CASES"/*.fa; do
    name=$(basename "$f")
    for t in 1 3 8; do
        if "$BIN" fae -q -f --keep-case --verify -t $t "$f" -o "$TMP/e.fa" &&
           "$BIN" fad -q -f -t $t "$TMP/e.fa" -o "$TMP/d.fa" &&
           cmp -s "$f" "$TMP/d.fa"; then ok; else bad "fasta text round trip $name t=$t"; fi
    done
    if python3 "$HERE/check_fasta_encoded.py" "$f" "$TMP/e.fa" >/dev/null 2>"$TMP/chk.err"; then ok
    else bad "fasta-encode output check $name: $(tail -1 "$TMP/chk.err")"; fi
    # a compressor that re-wraps lines or changes line endings must not matter
    case $name in binary.fa|preamble.fa|only_newline.fa|blank_lines.fa|empty.fa) continue;; esac
    for mode in join w60 crlf; do
        python3 "$HERE/rewrap.py" $mode "$TMP/e.fa" "$TMP/rw.fa"
        if "$BIN" fad -q -f "$TMP/rw.fa" -o "$TMP/d.fa" && cmp -s "$f" "$TMP/d.fa"; then ok
        else bad "fasta text round trip after re-wrap ($mode) $name"; fi
    done
done
f=$CASES/genome_like.fa
if "$BIN" fae -q --keep-case -t 4 -m 1M "$f" | "$BIN" fad -q -t 2 -m 1M | cmp -s - "$f"; then ok; else bad "fasta text pipe with tiny -m"; fi
printf '>a\nACGTRacgt\n>b x ~w80\nACGT\n>c ~4e\nAAAAA\n>d\nACGTACGTAC\nACG\n>e\nACGT' > "$TMP/amb.fa"
"$BIN" fae --keep-case "$TMP/amb.fa" > "$TMP/amb.e"
[ "$(head -1 "$TMP/amb.e")" = ">a ~~4R~4e" ] && ok || bad "fasta tag example (got $(head -1 "$TMP/amb.e"))"
[ "$("$BIN" fae "$TMP/amb.fa" | head -1)" = ">a ~~4R" ] && ok || bad "fasta default drops lowercase section"
grep -q '^>b x ~w80 ~$' "$TMP/amb.e" && ok || bad "fasta empty tag for tag-like header"
grep -q '^>d ~w10$' "$TMP/amb.e" && ok || bad "fasta width-only tag"
grep -q '^>e ~n$' "$TMP/amb.e" && ok || bad "fasta missing final newline flag"
"$BIN" fad "$TMP/amb.e" | cmp -s - "$TMP/amb.fa" && ok || bad "fasta tag-like headers round trip"
printf '>a ~~9R\nAC\n' | "$BIN" fad -q >/dev/null 2>&1 && bad "fasta inconsistent tag accepted" || ok
printf '>a ~q\nAC\n' | "$BIN" fad -q | grep -q '~q' && ok || bad "invalid fasta tag left alone"
"$BIN" help fasta-encode | grep -q -- "--memory" && ok || bad "help fasta-encode"
"$BIN" fae -m 0 x 2>/dev/null; [ $? -eq 2 ] && ok || bad "-m 0 rejected"
"$BIN" fqe -m 1G x 2>/dev/null; [ $? -eq 2 ] && ok || bad "-m only for fasta text mode"

# 8. FASTQ tags file (--tags): headers untouched, exact round trip, mismatches caught
for f in "$FQ"/*.fq; do
    name=$(basename "$f")
    case $name in bad_*) continue;; esac
    for t in 1 3; do
        rm -f "$TMP/t.tags"
        if "$BIN" fqe -q -f --keep-case --verify --tags "$TMP/t.tags" -t $t "$f" -o "$TMP/e.fq" &&
           "$BIN" fqd -q -f --tags "$TMP/t.tags" -t $t "$TMP/e.fq" -o "$TMP/d.fq" &&
           cmp -s "$f" "$TMP/d.fq"; then ok; else bad "fastq --tags round trip $name t=$t"; fi
    done
    if [ "$(awk 'NR%4==1' "$f" | md5sum)" = "$(awk 'NR%4==1' "$TMP/e.fq" | md5sum)" ]; then ok
    else bad "fastq --tags changed headers in $name"; fi
done
"$BIN" fqe -q -f --tags "$TMP/a.tags" "$FQ/illumina.fq" -o "$TMP/a.fq"
"$BIN" fqe -q -f --tags "$TMP/b.tags" "$FQ/long_reads.fq" -o "$TMP/b.fq"
"$BIN" fqd -q --tags "$TMP/b.tags" "$TMP/a.fq" > /dev/null 2>&1 && bad "wrong tags file accepted" || ok
head -n 5 "$TMP/a.tags" > "$TMP/c.tags"
"$BIN" fqd -q --tags "$TMP/c.tags" "$TMP/a.fq" > /dev/null 2>&1 && bad "truncated tags file accepted" || ok
"$BIN" fqd -q --tags "$FQ/simple.fq" "$TMP/a.fq" > /dev/null 2>&1 && bad "non-tags file accepted" || ok
"$BIN" compress --tags x y 2>/dev/null; [ $? -eq 2 ] && ok || bad "--tags not for compress"

# 9. FASTA tags file (--tags): headers untouched, exact round trip, re-wrap safe
for f in "$CASES"/*.fa; do
    name=$(basename "$f")
    for t in 1 3; do
        rm -f "$TMP/f.tags"
        if "$BIN" fae -q -f --keep-case --verify --tags "$TMP/f.tags" -t $t "$f" -o "$TMP/e.fa" &&
           "$BIN" fad -q -f --tags "$TMP/f.tags" -t $t "$TMP/e.fa" -o "$TMP/d.fa" &&
           cmp -s "$f" "$TMP/d.fa"; then ok; else bad "fasta --tags round trip $name t=$t"; fi
    done
    if [ "$(grep -a '^>' "$f" | tr -d '\r' | md5sum)" = "$(grep -a '^>' "$TMP/e.fa" | tr -d '\r' | md5sum)" ]; then ok
    else bad "fasta --tags changed headers in $name"; fi
    case $name in binary.fa|preamble.fa|only_newline.fa|blank_lines.fa|empty.fa) continue;; esac
    python3 "$HERE/rewrap.py" join "$TMP/e.fa" "$TMP/rw.fa"
    if "$BIN" fad -q -f --tags "$TMP/f.tags" "$TMP/rw.fa" -o "$TMP/d.fa" && cmp -s "$f" "$TMP/d.fa"; then ok
    else bad "fasta --tags round trip after joining lines $name"; fi
done
"$BIN" fae -q -f --tags "$TMP/g1.tags" "$CASES/genome_like.fa" -o "$TMP/g1.fa"
"$BIN" fae -q -f --tags "$TMP/g2.tags" "$CASES/softmask.fa" -o "$TMP/g2.fa"
"$BIN" fad -q --tags "$TMP/g2.tags" "$TMP/g1.fa" > /dev/null 2>&1 && bad "wrong fasta tags file accepted" || ok
"$BIN" fad -q --tags "$TMP/a.tags" "$TMP/g1.fa" > /dev/null 2>&1 && bad "fastq tags file accepted for fasta" || ok
"$BIN" fqd -q --tags "$TMP/g1.tags" "$TMP/a.fq" > /dev/null 2>&1 && bad "fasta tags file accepted for fastq" || ok
[ "$("$BIN" fae "$CASES/simple.fa" | head -1)" = ">chr1 ~w80" ] && ok || bad "default still writes the tag into the header"
# 10. Default (case-insensitive) mode: decode gives the input with sequence
#     letters uppercased; headers, qualities and everything else exact
for f in "$FQ"/*.fq; do
    name=$(basename "$f")
    case $name in bad_*) continue;; esac
    python3 "$HERE/upper.py" fastq "$f" "$TMP/u.fq"
    for tags in "" "--tags $TMP/u.tags"; do
        if "$BIN" fqe -q -f --verify $tags -t 3 "$f" -o "$TMP/e.fq" &&
           "$BIN" fqd -q -f $tags -t 2 "$TMP/e.fq" -o "$TMP/d.fq" &&
           cmp -s "$TMP/u.fq" "$TMP/d.fq"; then ok; else bad "fastq default mode $name ${tags:+(--tags)}"; fi
    done
    python3 "$HERE/check_encoded.py" "$TMP/u.fq" "$TMP/e.fq" >/dev/null 2>&1 && ok || bad "fastq default output check $name"
done
for f in "$CASES"/*.fa; do
    name=$(basename "$f")
    python3 "$HERE/upper.py" fasta "$f" "$TMP/u.fa"
    for tags in "" "--tags $TMP/u.tags"; do
        if "$BIN" fae -q -f --verify $tags -t 3 "$f" -o "$TMP/e.fa" &&
           "$BIN" fad -q -f $tags -t 2 "$TMP/e.fa" -o "$TMP/d.fa" &&
           cmp -s "$TMP/u.fa" "$TMP/d.fa"; then ok; else bad "fasta default mode $name ${tags:+(--tags)}"; fi
    done
    "$BIN" fae -q -f "$f" -o "$TMP/e.fa"
    if [ -z "$(grep -a '^>' "$TMP/e.fa" | grep -a -E ' ~[^ ~]*~[^ ~]*~[^ ~]+$')" ]; then ok
    else bad "fasta default mode wrote a lowercase section for $name"; fi
done
"$BIN" fad --keep-case x 2>/dev/null; [ $? -eq 2 ] && ok || bad "--keep-case only for encoders"

# 11. Writing to a device or FIFO must not replace it (temp + rename is for regular files)
NULLDEV=/dev/null
"$BIN" c -q -t 2 "$CASES/simple.fa" -o $NULLDEV && [ -c $NULLDEV ] && ok || bad "-o /dev/null replaced the device"
"$BIN" fae -q "$CASES/simple.fa" -o $NULLDEV && [ -c $NULLDEV ] && ok || bad "fae -o /dev/null replaced the device"
rm -f "$TMP/fifo"; mkfifo "$TMP/fifo"
cat "$TMP/fifo" > "$TMP/fifo.out" & reader=$!
"$BIN" fae -q --keep-case "$CASES/simple.fa" -o "$TMP/fifo"; wait $reader
[ -p "$TMP/fifo" ] && "$BIN" fad -q "$TMP/fifo.out" | cmp -s - "$CASES/simple.fa" && ok || bad "writing to a FIFO"
rm -f "$TMP/fifo" "$TMP/fifo.out"

# 12. FASTQ in .genz (2-bit bases, quality RLE, N and other bytes as exceptions)
for f in "$FQ"/*.fq; do
    name=$(basename "$f")
    for t in 1 3; do
        for b in 64K 4M; do
            if "$BIN" c -q -f -t $t -b $b "$f" -o "$TMP/q.genz" &&
               "$BIN" d -q -f -t $t "$TMP/q.genz" -o "$TMP/q.out" && cmp -s "$f" "$TMP/q.out"; then ok
            else bad "fastq .genz round trip $name t=$t b=$b"; fi
        done
    done
done
f=$FQ/illumina.fq
"$BIN" c -q -f "$f" -o "$TMP/q.genz"
"$BIN" info "$TMP/q.genz" | grep -q "content: *FASTQ" && ok || bad "info shows FASTQ"
"$BIN" info "$TMP/q.genz" | grep -q "records: *60000$" && ok || bad "info FASTQ record count"
"$BIN" test -q "$TMP/q.genz" && ok || bad "test on FASTQ archive"
[ "$(wc -c < "$TMP/q.genz")" -lt "$(wc -c < "$f")" ] && ok || bad "FASTQ archive is smaller than input"
size=$(stat -c %s "$TMP/q.genz")
for off in 40 $((size/3)) $((size/2)) $((size-60)); do
    cp "$TMP/q.genz" "$TMP/qc.genz"
    printf '\x5a' | dd of="$TMP/qc.genz" bs=1 seek=$off conv=notrunc status=none
    cmp -s "$TMP/q.genz" "$TMP/qc.genz" && printf '\x00' | dd of="$TMP/qc.genz" bs=1 seek=$off conv=notrunc status=none
    "$BIN" test -q "$TMP/qc.genz" 2>/dev/null && bad "FASTQ archive corruption at $off not detected" || ok
done
cat "$f" | "$BIN" c -t 2 | "$BIN" d -t 3 | cmp -s - "$f" && ok || bad "FASTQ .genz through pipes (auto-detect on stdin)"
"$BIN" c -q -f --fasta "$f" -o "$TMP/q2.genz" && "$BIN" d -q "$TMP/q2.genz" | cmp -s - "$f" && ok || bad "--fasta forced on FASTQ"
"$BIN" c -q -f --fastq "$CASES/genome_like.fa" -o "$TMP/q3.genz" 2>/dev/null && "$BIN" d -q "$TMP/q3.genz" | cmp -s - "$CASES/genome_like.fa" && ok || bad "--fastq forced on FASTA"
"$BIN" info "$TMP/q2.genz" | grep -q "content: *FASTA" && ok || bad "--fasta archive is FASTA"
"$BIN" d --fastq x 2>/dev/null; [ $? -eq 2 ] && ok || bad "--fastq only for compress"

# 13. -o as a directory: derived names, created directories
O=$TMP/outdir; rm -rf "$O"
cp "$FQ/simple.fq" "$TMP/reads.fq"; cp "$CASES/simple.fa" "$TMP/genome.fa"
"$BIN" c -q "$TMP/reads.fq" -o "$O/a/b/" && [ -f "$O/a/b/reads.fq.genz" ] && ok || bad "-o dir/ for compress"
"$BIN" d -q "$O/a/b/reads.fq.genz" -o "$O/r/" && cmp -s "$O/r/reads.fq" "$TMP/reads.fq" && ok || bad "-o dir/ for decompress"
"$BIN" fqe -q "$TMP/reads.fq" -o "$O/e/" --tags "$O/e/" && [ -f "$O/e/reads.acgtn.fq" ] && [ -f "$O/e/reads.fq.tags" ] && ok || bad "fqe -o dir/ --tags dir/"
"$BIN" fqd -q "$O/e/reads.acgtn.fq" -o "$O/d/" --tags "$O/e/" && cmp -s "$O/d/reads.fq" "$TMP/reads.fq" && ok || bad "fqd -o dir/ --tags dir/"
"$BIN" fae -q "$TMP/genome.fa" -o "$O/e" && [ -f "$O/e/genome.acgtn.fa" ] && ok || bad "fae -o existing dir"
"$BIN" fad -q "$O/e/genome.acgtn.fa" -o "$O/d" && cmp -s "$O/d/genome.fa" "$TMP/genome.fa" && ok || bad "fad -o existing dir"
"$BIN" c -q "$TMP/genome.fa" -o "$O/x/y/named.genz" && [ -f "$O/x/y/named.genz" ] && ok || bad "-o path with missing parents"
"$BIN" c -q -o "$O/" < "$TMP/genome.fa" 2>/dev/null && bad "dir output from stdin accepted" || ok
"$BIN" c -q "$TMP/reads.fq" -o "$O/a/b/" 2>/dev/null && bad "existing derived output overwritten without -f" || ok

# 14. RNA alphabet: A C G U N stay, T and everything else go to the tag;
#     every input must still restore exactly (DNA inputs too: T becomes a tag entry)
awk 'NR%4==2 {gsub(/T/,"U"); gsub(/t/,"u")} {print}' "$FQ/illumina.fq" > "$TMP/rna.fq"
for f in "$CASES"/*.fa "$FQ"/*.fq "$TMP/rna.fq"; do
    name=$(basename "$f")
    case $name in bad_*) continue;; esac
    if [ "$name" != too_long_header.fa ]; then     # .genz limits one header to 16 MiB
        "$BIN" c -q -f --alphabet rna -t 2 "$f" -o "$TMP/r.genz" 2>/dev/null &&
            "$BIN" d -q -f "$TMP/r.genz" -o "$TMP/r.out" && cmp -s "$f" "$TMP/r.out" && ok || bad "rna .genz round trip $name"
    fi
    case $name in
        *.fq) enc=fqe; dec=fqd; chk=check_encoded.py ;;
        *)    enc=fae; dec=fad; chk=check_fasta_encoded.py ;;
    esac
    if "$BIN" $enc -q -f --alphabet rna --keep-case --verify "$f" -o "$TMP/r.enc" 2>/dev/null &&
       "$BIN" $dec -q -f "$TMP/r.enc" -o "$TMP/r.out" && cmp -s "$f" "$TMP/r.out"; then ok
    else bad "$enc --alphabet rna round trip $name"; fi
    python3 "$HERE/$chk" "$f" "$TMP/r.enc" rna >/dev/null 2>&1 && ok || bad "$enc --alphabet rna output not ACGUN-only for $name"
done
"$BIN" c -q -f --alphabet rna "$CASES/rna.fa" -o "$TMP/r1.genz"
"$BIN" c -q -f "$CASES/rna.fa" -o "$TMP/r2.genz" 2>/dev/null
[ "$(wc -c < "$TMP/r1.genz")" -lt "$(wc -c < "$TMP/r2.genz")" ] && ok || bad "rna alphabet packs RNA smaller"
"$BIN" info "$TMP/r1.genz" | grep -q "RNA alphabet" && ok || bad "info shows RNA alphabet"
"$BIN" c -f "$CASES/rna.fa" -o /dev/null 2>&1 | grep -q "looks like RNA" && ok || bad "warning for RNA packed as DNA"
"$BIN" fae --alphabet rna "$CASES/simple.fa" 2>&1 >/dev/null | grep -q "looks like DNA" && ok || bad "warning for DNA encoded as RNA"
[ "$("$BIN" fqe --alphabet rna "$TMP/rna.fq" | awk 'NR%4==2' | tr -d 'ACGUN\n' | wc -c)" -eq 0 ] && ok || bad "fqe rna keeps U"
"$BIN" c --alphabet xna x 2>/dev/null; [ $? -eq 2 ] && ok || bad "invalid alphabet rejected"
"$BIN" d --alphabet rna x 2>/dev/null; [ $? -eq 2 ] && ok || bad "--alphabet not accepted by decoders"

# 15. GenZ name: new signature, and files written as fazip (before the rename) still read
"$BIN" c -q -f "$FQ/illumina.fq" -o "$TMP/n.genz"
[ "$(head -c 4 "$TMP/n.genz" | od -An -c | tr -d ' ')" = "211GNZ" ] && ok || bad "new GNZ signature"
cp "$TMP/n.genz" "$TMP/legacy.faz"
printf 'FAZ' | dd of="$TMP/legacy.faz" bs=1 seek=1 conv=notrunc status=none
"$BIN" d -q "$TMP/legacy.faz" | cmp -s - "$FQ/illumina.fq" && ok || bad "legacy .faz signature read"
"$BIN" info "$TMP/legacy.faz" | grep -q "FASTQ" && ok || bad "info on legacy archive"
cp "$TMP/legacy.faz" "$TMP/reads.fq.faz"; rm -rf "$TMP/lg"
"$BIN" d -q "$TMP/reads.fq.faz" -o "$TMP/lg/" && [ -f "$TMP/lg/reads.fq" ] && ok || bad "legacy .faz extension stripped"
"$BIN" d -q "$TMP/n.genz" -o "$TMP/lg/" && [ -f "$TMP/lg/n" ] && ok || bad ".genz extension stripped"
"$BIN" fqe -q -f --tags "$TMP/new.tags" "$FQ/illumina.fq" -o "$TMP/lt.fq"
head -1 "$TMP/new.tags" | grep -q '^#genz-fastq-tags 1$' && ok || bad "new tags magic"
sed '1s/^#genz-/#fazip-/' "$TMP/new.tags" > "$TMP/old.tags"
"$BIN" fqd -q --tags "$TMP/old.tags" "$TMP/lt.fq" | cmp -s - "$FQ/illumina.fq" && ok || bad "legacy #fazip- tags file read"
printf '#other-tags 1\n#records 0\n' > "$TMP/bad.tags"
"$BIN" fqd -q --tags "$TMP/bad.tags" "$TMP/lt.fq" > /dev/null 2>&1 && bad "foreign tags file accepted" || ok
: > "$TMP/empty.tags"
"$BIN" fqd -q --tags "$TMP/empty.tags" "$TMP/lt.fq" > /dev/null 2>&1 && bad "empty tags file accepted" || ok
FAZIP_NO_SIMD=1 "$BIN" t -q "$TMP/n.genz" && ok || bad "legacy FAZIP_NO_SIMD still works"
"$BIN" --version | grep -q "^GenZ 1\.0\.0 " && ok || bad "version string"

echo "passed: $pass  failed: $fail"
[ $fail -eq 0 ]
