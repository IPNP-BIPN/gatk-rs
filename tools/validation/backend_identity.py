#!/usr/bin/env python3
"""The default PairHMM's backends and CPUs must write the same VCF (.github/workflows/pairhmm-cross-cpu.yml).

    python3 tools/validation/backend_identity.py DIR...

Each DIR holds `<Tool>.<backend>.vcf.gz` files from one runner. For each tool, every file is
compared with the first, byte for byte once decompressed, except the header lines that name a
command line or a path (`##GATKCommandLine`, `##source`, `##reference`). Exit status 1 on any
difference, after printing the first differing records of each.
"""

import gzip
import sys
from collections import defaultdict
from pathlib import Path

# Header lines that carry the run's own command line or the runner's paths.
IGNORED = ("##GATKCommandLine", "##source", "##reference")


def lines(path):
    with gzip.open(path, "rt") as handle:
        return [line for line in handle if not line.startswith(IGNORED)]


def first_differences(a, b, limit=5):
    """The first `limit` differing lines, as (line number, a's line, b's line)."""
    found = []
    for i in range(max(len(a), len(b))):
        left = a[i] if i < len(a) else "<end>\n"
        right = b[i] if i < len(b) else "<end>\n"
        if left != right:
            found.append((i + 1, left, right))
            if len(found) == limit:
                break
    return found


def main(dirs):
    by_tool = defaultdict(list)
    for d in map(Path, dirs):
        for path in sorted(d.glob("*.vcf.gz")):
            tool, backend = path.name.split(".")[:2]
            by_tool[tool].append((f"{d.name}/{backend}", path))
    if not by_tool:
        print("no VCF found")
        return 1
    failed = False
    for tool, runs in sorted(by_tool.items()):
        (base_name, base_path), rest = runs[0], runs[1:]
        base = lines(base_path)
        records = sum(1 for line in base if not line.startswith("#"))
        print(f"{tool}: {len(runs)} runs, {records} records, against {base_name}")
        for name, path in rest:
            diff = first_differences(base, lines(path))
            if not diff:
                print(f"  {name}: identical")
                continue
            failed = True
            print(f"  {name}: DIFFERS")
            for number, left, right in diff:
                print(f"    line {number}\n      {base_name}: {left.rstrip()}\n      {name}: {right.rstrip()}")
    covered = {name.split("/")[1] for runs in by_tool.values() for name, _ in runs}
    if "avx512" not in covered:
        print("AVX-512 not run: no x86 runner of this run had it")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
