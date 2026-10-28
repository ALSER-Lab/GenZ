#!/usr/bin/env python3
"""check_fasta_encoded.py ORIG ENC [rna]: sequence lines of the encoded file contain
only ACGTN, headers are the original headers plus a tag without '>' or
whitespace, and the record count is unchanged.  Prints added header bytes."""
import sys

def records(path):
    data = open(path, "rb").read()
    lines = data.split(b"\n")
    recs, pre, cur = [], [], None
    for ln in lines:
        if ln.startswith(b">"):
            cur = [ln.rstrip(b"\r"), []]
            recs.append(cur)
        elif cur is None:
            pre.append(ln)
        else:
            cur[1].append(ln)
    return pre, recs

KEEP = set(b"ACGUN") if len(sys.argv) > 3 and sys.argv[3] == "rna" else set(b"ACGTN")
po, ro = records(sys.argv[1])
pe, re_ = records(sys.argv[2])
assert po == pe, "preamble changed"
assert len(ro) == len(re_), (len(ro), len(re_))
added = 0
for (ho, bo), (he, be) in zip(ro, re_):
    assert he.startswith(ho), (ho[:40], he[:40])
    tag = he[len(ho):]
    assert b">" not in tag and b" " not in tag[1:] and b"\t" not in tag, tag[:60]
    for ln in be:
        ln = ln[:-1] if ln.endswith(b"\r") else ln
        assert set(ln) <= KEEP, (ho[:40], ln[:60])
    added += len(tag)
print(added)
