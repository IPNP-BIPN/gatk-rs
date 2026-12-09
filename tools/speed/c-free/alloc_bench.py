#!/usr/bin/env python3
"""Interleaved allocator bench: rounds x variants x tools, first round discarded, best of the rest.

    alloc_bench.py --bins DIR --data DIR --out results.tsv [--rounds 6] [--tool NAME ...]

DIR holds one binary per variant, named <binary>.<variant> (gatk-rs.alloc-mi, MarkDuplicates.alloc-sys).
"""
import argparse
import os
import pathlib
import platform
import subprocess
import tempfile

VARIANTS = ["alloc-mi", "alloc-sys", "alloc-talc", "alloc-rusty", "alloc-numa", "alloc-dl"]


def tools(data, out):
    bam = f"{data}/NA12878.chr20.bam"
    return {
        "PrintReads": ["gatk-rs", "PrintReads", "-I", bam, "-O", f"{out}/pr.bam"],
        "MarkDuplicates": ["MarkDuplicates", f"I={bam}", f"O={out}/md.bam", f"M={out}/md.txt"],
    }


def timed(argv):
    """(wall s, user s, sys s, peak RSS MB) of one run, or None if it failed."""
    linux = platform.system() == "Linux"
    fmt = ["-f", "%e %U %S %M"] if linux else ["-l"]
    with tempfile.NamedTemporaryFile("r", suffix=".time") as t:
        run = subprocess.run(["/usr/bin/time", *fmt, "-o", t.name, *argv],
                             stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
        if run.returncode != 0:
            print("FAILED", argv[0], run.stderr[-500:])
            return None
        text = t.read()
    if linux:
        wall, user, sys_, rss_kb = text.split()[-4:]
        return float(wall), float(user), float(sys_), int(rss_kb) / 1024
    first = text.split("\n")[0].split()
    rss = next(int(l.split()[0]) for l in text.splitlines() if "maximum resident" in l)
    return float(first[0]), float(first[2]), float(first[4]), rss / 2**20


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bins", required=True)
    ap.add_argument("--data", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--rounds", type=int, default=6)
    ap.add_argument("--tool", action="append")
    ap.add_argument("--variant", action="append")
    a = ap.parse_args()
    scratch = tempfile.mkdtemp(prefix="allocbench")
    table = tools(a.data, scratch)
    names = a.tool or list(table)
    variants = a.variant or VARIANTS
    rows = []
    with open(a.out, "w") as raw:
        raw.write("round\ttool\tvariant\twall\tuser\tsys\trss_mb\n")
        for r in range(a.rounds):
            for name in names:
                for v in variants:
                    argv = table[name]
                    binary = pathlib.Path(a.bins) / f"{argv[0]}.{v}"
                    if not binary.exists():
                        continue
                    got = timed([str(binary), *argv[1:]])
                    if got:
                        raw.write(f"{r}\t{name}\t{v}\t" + "\t".join(f"{x:.2f}" for x in got) + "\n")
                        raw.flush()
                        rows.append((r, name, v, *got))
    print(f"{platform.system()} {platform.machine()} cores={os.cpu_count()}; best of rounds 2-{a.rounds}")
    print("tool\tvariant\twall\tuser\tsys\trss_mb\twall_range")
    for name in names:
        for v in variants:
            kept = [x for x in rows if x[1] == name and x[2] == v and x[0] > 0]
            if not kept:
                continue
            best = min(kept, key=lambda x: x[3])
            walls = sorted(x[3] for x in kept)
            print(f"{name}\t{v}\t{best[3]:.2f}\t{best[4]:.2f}\t{best[5]:.2f}\t{best[6]:.0f}\t{walls[0]:.2f}-{walls[-1]:.2f}")


if __name__ == "__main__":
    main()
