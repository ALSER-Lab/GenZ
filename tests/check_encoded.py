#!/usr/bin/env python3
"""check_encoded.py ORIG ENC [rna]: encoded sequences are ACGTN-only, sequence and
quality lengths match, plus lines unchanged and ACGTN bases/qualities kept in
order; prints the number of bytes added to headers."""
import sys
def lines(path):
    return open(path, "rb").read().split(b"\n")
o, e = lines(sys.argv[1]), lines(sys.argv[2])
assert len(o) == len(e)
added = 0
keep = set(b"ACGUN") if len(sys.argv) > 3 and sys.argv[3] == "rna" else set(b"ACGTN")
for i in range(0, len(o) - 3, 4):
    if not o[i].startswith(b"@"):
        break
    s, q = e[i + 1].rstrip(b"\r"), e[i + 3].rstrip(b"\r")
    os_, oq = o[i + 1].rstrip(b"\r"), o[i + 3].rstrip(b"\r")
    assert set(s) <= keep, i
    assert len(s) == len(q), i
    assert e[i + 2] == o[i + 2], i
    kept = [k for k in range(len(os_)) if os_[k] in keep]
    assert s == bytes(os_[k] for k in kept) and q == bytes(oq[k] for k in kept), i
    oh, eh = o[i].rstrip(b"\r"), e[i].rstrip(b"\r")
    assert eh.startswith(oh) and b"@" not in eh[len(oh):], (i, eh)   # no '@' in the tag
    added += len(e[i]) - len(o[i])
print(added)
