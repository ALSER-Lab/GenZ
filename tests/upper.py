#!/usr/bin/env python3
"""upper.py fasta|fastq IN OUT: the expected decode result in the default
(case-insensitive) mode: letters in sequence lines uppercased, nothing else
changed (headers, '+' lines, qualities and data before the first header)."""
import sys
kind, src, dst = sys.argv[1:4]
data = open(src, "rb").read()
lines = data.split(b"\n")
if kind == "fastq":
    lines = [l.upper() if i % 4 == 1 else l for i, l in enumerate(lines)]
else:
    started, out = False, []
    for l in lines:
        if l.startswith(b">"):
            started = True
            out.append(l)
        else:
            out.append(l.upper() if started else l)
    lines = out
open(dst, "wb").write(b"\n".join(lines))
