#!/usr/bin/env python3
"""THROWAWAY: best-of-N (first round discarded) wall, user, peak RSS and PairHMM seconds per kernel.
    summarize.py OUT   (speed.sh's directory)"""
import re, sys, pathlib, statistics
out = pathlib.Path(sys.argv[1])
def parse(err):
    t = err.read_text(errors="replace")
    g = lambda p: (m := re.search(p, t)) and m.group(1)
    if g(r"Elapsed \(wall clock\) time.*: (\S+)"):  # GNU time -v
        parts = [float(x) for x in g(r"Elapsed \(wall clock\) time.*: (\S+)").split(":")]
        wall = sum(p * 60 ** i for i, p in enumerate(reversed(parts)))
        user = float(g(r"User time \(seconds\): (\S+)")); rss = int(g(r"Maximum resident set size \(kbytes\): (\d+)")) / 1024
    else:  # BSD time -l
        m = re.search(r"([\d.]+) real\s+([\d.]+) user", t); wall, user = float(m.group(1)), float(m.group(2))
        rss = int(g(r"(\d+)\s+maximum resident set size")) / 2**20
    hmm = float(g(r"PAIRHMM_TIMING seconds=(\S+)") or "nan")
    fg = g(r"PAIRHMM_TIMING .*?(fgkl=.*)") or ""
    return wall, user, rss, hmm, fg
print("| Kernel | Wall s (best) | Wall s (median) | User s (best) | Peak RSS MiB (max) | PairHMM s (best) | runs | detail |")
print("|---|---|---|---|---|---|---|---|")
for k in sorted(p for p in out.iterdir() if p.is_dir()):
    rows = []
    for err in sorted(k.glob("r*.err")):
        if err.name == "r1.err":
            continue
        try:
            rows.append(parse(err))
        except Exception as e:
            print(f"<!-- {err}: {e} -->")
    if not rows:
        continue
    w = [r[0] for r in rows]
    print(f"| {k.name} | {min(w):.1f} | {statistics.median(w):.1f} | {min(r[1] for r in rows):.1f} | {max(r[2] for r in rows):.0f} | {min(r[3] for r in rows):.2f} | {len(rows)} | {rows[0][4]} |")
