#!/usr/bin/env python3
"""benchmark.py [--genz PATH] [--threads N] FILE...

Compares genz with gzip (and pigz / zstd / xz when installed) on each FILE:
compressed size, wall and CPU time, peak memory, and whether decompression
gives back the original file byte for byte (SHA-256 and cmp).  Also checks the
genz transforms (fastq-encode/decode or fasta-encode/decode) for an exact
round trip with --keep-case, with the default case-insensitive mode, and with
--tags.  Prints a Markdown report.  Run it on your own data and machines."""
import argparse, hashlib, os, resource, shutil, subprocess, sys, tempfile, time

def run(cmd, stdin=None, stdout=None):
    """Runs cmd; returns (wall s, cpu s, peak RSS MiB)."""
    t0 = time.time()
    p = subprocess.Popen(cmd, stdin=stdin, stdout=stdout, stderr=subprocess.PIPE)
    _, status, ru = os.wait4(p.pid, 0)
    wall = time.time() - t0
    err = p.stderr.read().decode(errors="replace"); p.stderr.close()
    if os.waitstatus_to_exitcode(status) != 0:
        raise RuntimeError(f"{' '.join(cmd)} failed: {err.strip()}")
    return wall, ru.ru_utime + ru.ru_stime, ru.ru_maxrss / 1024

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()

def same(a, b):
    return subprocess.run(["cmp", "-s", a, b]).returncode == 0

def best_of(n, fn):
    """Runs fn n times; keeps the fastest wall time (CPU and memory from that run)."""
    return min((fn() for _ in range(n)), key=lambda r: r[0])

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="+")
    ap.add_argument("--genz", default=os.path.join(os.path.dirname(__file__), "..", "genz"))
    ap.add_argument("--threads", type=int, default=1, help="threads for genz/pigz/zstd (default 1)")
    ap.add_argument("--repeat", type=int, default=2, help="runs per measurement, fastest kept")
    ap.add_argument("--xz", action="store_true", help="also measure xz -6 (slow)")
    a = ap.parse_args()
    fz, T = os.path.abspath(a.genz), str(a.threads)
    tools = [("genz", [fz, "c", "-q", "-f", "-t", T, "-o", "{out}", "{in}"],
                       [fz, "d", "-q", "-f", "-t", T, "-o", "{out}", "{in}"], ".genz", False),
             ("gzip -6", ["gzip", "-6", "-c"], ["gzip", "-d", "-c"], ".gz", True),
             ("gzip -1", ["gzip", "-1", "-c"], ["gzip", "-d", "-c"], ".gz", True)]
    if shutil.which("pigz"):
        tools.append((f"pigz -6 -p{T}", ["pigz", "-6", "-p", T, "-c"], ["pigz", "-d", "-p", T, "-c"], ".gz", True))
    if shutil.which("zstd"):
        tools.append(("zstd -3", ["zstd", "-3", "-q", "-T" + T, "-c"], ["zstd", "-d", "-q", "-c"], ".zst", True))
    if a.xz and shutil.which("xz"):
        tools.append(("xz -6", ["xz", "-6", "-T" + T, "-c"], ["xz", "-d", "-c"], ".xz", True))

    tmp = tempfile.mkdtemp(prefix="genz-bench-")
    print(f"# genz benchmark\n\ngenz: `{subprocess.run([fz, '--version'], capture_output=True, text=True).stdout.strip()}`, "
          f"threads: {T}, CPUs: {os.cpu_count()}, runs per measurement: {a.repeat} (fastest kept)\n")
    ok_all = True
    for path in a.files:
        size = os.path.getsize(path)
        digest = sha256(path)
        print(f"## {os.path.basename(path)} ({size / 1e6:.1f} MB)\n")
        print("| Tool | Size | Ratio | Compress | MB/s | CPU | Peak RSS | Decompress | MB/s | CPU | Peak RSS | Identical |")
        print("|---|---|---|---|---|---|---|---|---|---|---|---|")
        for name, ccmd, dcmd, ext, pipe in tools:
            comp = os.path.join(tmp, "c" + ext); back = os.path.join(tmp, "back")
            if pipe:
                def c():
                    with open(path, "rb") as i, open(comp, "wb") as o: return run(ccmd, i, o)
                def d():
                    with open(comp, "rb") as i, open(back, "wb") as o: return run(dcmd, i, o)
            else:
                c = lambda: run([x.replace("{in}", path).replace("{out}", comp) for x in ccmd])
                d = lambda: run([x.replace("{in}", comp).replace("{out}", back) for x in dcmd])
            cw, cc, cm = best_of(a.repeat, c)
            dw, dc, dm = best_of(a.repeat, d)
            csize = os.path.getsize(comp)
            ident = same(path, back) and sha256(back) == digest
            ok_all &= ident
            print(f"| {name} | {csize / 1e6:.2f} MB | {100 * csize / size:.1f}% | {cw:.2f} s | {size / cw / 1e6:.0f} | "
                  f"{cc:.2f} s | {cm:.0f} MiB | {dw:.2f} s | {size / dw / 1e6:.0f} | {dc:.2f} s | {dm:.0f} MiB | "
                  f"{'yes' if ident else '**NO**'} |")
            for f in (comp, back):
                if os.path.exists(f): os.remove(f)
        # transforms
        fastq = open(path, "rb").read(1) == b"@"
        enc, dec, kind = (("fqe", "fqd", "fastq") if fastq else ("fae", "fad", "fasta"))
        rows = []
        for label, extra, expect_exact in (("--keep-case", ["--keep-case"], True),
                                           ("default (case-insensitive)", [], False),
                                           ("--keep-case --tags", ["--keep-case", "--tags", os.path.join(tmp, "t.tags")], True)):
            e = os.path.join(tmp, "enc"); b = os.path.join(tmp, "back")
            tags = [x for x in extra if x.endswith(".tags")]
            ew, _, _ = run([fz, enc, "-q", "-f", "-t", T, *extra, "-o", e, path])
            dw, _, _ = run([fz, dec, "-q", "-f", "-t", T, *(["--tags", tags[0]] if tags else []), "-o", b, e])
            if expect_exact:
                ident = same(path, b) and sha256(b) == digest
                verdict = "yes (byte for byte)" if ident else "**NO**"
            else:
                up = os.path.join(tmp, "upper")
                subprocess.run([sys.executable, os.path.join(os.path.dirname(__file__), "upper.py"), kind, path, up], check=True)
                ident = same(up, b)
                verdict = ("yes (sequence letters uppercased, all else exact)" if ident else "**NO**")
            ok_all &= ident
            extra_bytes = os.path.getsize(e) - size + (os.path.getsize(tags[0]) if tags else 0)
            rows.append(f"| `{enc}` {label} | {ew:.2f} s | {dw:.2f} s | {extra_bytes:+,} bytes ({100 * extra_bytes / size:+.2f}%) | {verdict} |")
        print(f"\nText transform ({enc}/{dec}) for external compressors:\n")
        print("| Mode | Encode | Decode | Size change (incl. tags file) | Restores original |")
        print("|---|---|---|---|---|")
        print("\n".join(rows) + "\n")
    shutil.rmtree(tmp)
    print("**All round trips verified.**" if ok_all else "**SOME ROUND TRIPS FAILED.**")
    return 0 if ok_all else 1

if __name__ == "__main__":
    sys.exit(main())
