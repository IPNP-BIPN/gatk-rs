#!/usr/bin/env python3
"""Turn a --pair-hmm-results-file into harness.c input: one batch per region.

usage: results_to_vectors.py RESULTS... > vectors.txt

The results file holds one line per pair, read-major, each "hap read quals ins del gcp lk" with the
qualities phred+33. A region ends where a read's haplotypes are not the previous read's.
"""
import sys


def main(paths):
    out = sys.stdout
    phred = lambda s: "".join("%02x" % (ord(ch) - 33) for ch in s)
    regions = []  # (haps, [reads])
    for path in paths:
        current, haps = None, []
        reads_haps = []
        with open(path) as lines:
            for line in lines:
                f = line.split()
                if len(f) != 7:
                    continue
                read = "R %s %s %s %s %s" % (f[1], phred(f[2]), phred(f[3]), phred(f[4]), phred(f[5]))
                if read != current or f[0] in haps:
                    if current is not None:
                        reads_haps.append((current, haps))
                    current, haps = read, []
                haps.append(f[0])
        if current is not None:
            reads_haps.append((current, haps))
        for read, haps in reads_haps:
            if regions and regions[-1][0] == haps:
                regions[-1][1].append(read)
            else:
                regions.append((haps, [read]))
    for haps, reads in regions:
        out.write("B %d %d\n" % (len(reads), len(haps)))
        out.write("".join(r + "\n" for r in reads))
        out.write("".join("H %s\n" % h for h in haps))


if __name__ == "__main__":
    main(sys.argv[1:])
