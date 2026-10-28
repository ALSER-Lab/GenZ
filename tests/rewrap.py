#!/usr/bin/env python3
"""rewrap.py MODE IN OUT: imitate a FASTA compressor that does not keep the
line layout.  MODE: join (one line per record), w60 (wrap at 60), crlf (CRLF
line endings).  Data before the first header is left alone."""
import sys
mode, src, dst = sys.argv[1:4]
data = open(src, "rb").read()
lines = data.split(b"\n")
if lines and lines[-1] == b"":
    lines.pop()
out, seq, started = [], [], False
def flush():
    s = b"".join(x.rstrip(b"\r") for x in seq)
    if mode == "w60":
        out.extend(s[i:i + 60] for i in range(0, len(s), 60))
    elif s or seq:
        out.append(s)
    seq.clear()
for ln in lines:
    if ln.startswith(b">"):
        if started: flush()
        started = True
        out.append(ln.rstrip(b"\r"))
    elif started:
        seq.append(ln)
    else:
        out.append(ln)
if started: flush()
eol = b"\r\n" if mode == "crlf" else b"\n"
open(dst, "wb").write(eol.join(out) + eol)
