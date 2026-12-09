#!/usr/bin/env python3
"""THROWAWAY: every difference between two single-sample VCFs, field by field.

    vcf_compare.py BASE.vcf.gz OTHER.vcf.gz [--happy-base DIR --happy-other DIR] [--trace FILE]

Records match on CHROM, POS, REF, ALT. Listed: sites on one side only, then every shared site
where QUAL, FILTER, any FORMAT field (GT, GQ, PL, AD, DP, ...) or any INFO key differs. With hap.py
directories, each listed site carries its GIAB decision on both sides (truth BD, query BD/BVT).
With a pairhmm trace (GATK_RS_PAIRHMM_TRACE), each site gets the nearest batch at or before it:
the region's largest |delta log10 likelihood| and how many reads changed their best haplotype.
"""
import argparse, bisect, collections, gzip, re


def records(path):
    out = {}
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            info = dict(kv.split("=", 1) if "=" in kv else (kv, "") for kv in c[7].split(";")) if c[7] != "." else {}
            fmt = dict(zip(c[8].split(":"), c[9].split(":"))) if len(c) > 9 else {}
            out[(c[0], int(c[1]), c[3], c[4])] = {"QUAL": c[5], "FILTER": c[6], "FORMAT": fmt, "INFO": info}
    return out


def happy(directory):
    status = {}
    if not directory:
        return status
    with gzip.open(f"{directory}/happy.vcf.gz", "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            keys = c[8].split(":")
            t, q = dict(zip(keys, c[9].split(":"))), dict(zip(keys, c[10].split(":")))
            status[(c[0], int(c[1]))] = f"T:{t.get('BD', '.')} Q:{q.get('BD', '.')}/{q.get('BVT', '.')}"
    return status


def trace(path):
    batches = []
    if not path:
        return batches
    for line in open(path):
        if line.startswith("BATCH"):
            f = line.rstrip("\n").split("\t")
            pos = int(f[1].split(":")[1])
            kv = dict(x.split("=") for x in f[2:])
            batches.append((pos, kv))
    batches.sort(key=lambda b: b[0])
    return batches


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("base"); p.add_argument("other")
    p.add_argument("--happy-base"); p.add_argument("--happy-other"); p.add_argument("--trace")
    o = p.parse_args()
    a, b = records(o.base), records(o.other)
    ha, hb = happy(o.happy_base), happy(o.happy_other)
    tr = trace(o.trace); starts = [t[0] for t in tr]
    both = sorted(a.keys() & b.keys())
    counts = collections.Counter()
    rows = []
    for k in both:
        x, y = a[k], b[k]
        diffs = []
        for f in ("QUAL", "FILTER"):
            if x[f] != y[f]:
                diffs.append(f"{f} {x[f]}->{y[f]}")
        for f in sorted(set(x["FORMAT"]) | set(y["FORMAT"])):
            if x["FORMAT"].get(f) != y["FORMAT"].get(f):
                diffs.append(f"{f} {x['FORMAT'].get(f)}->{y['FORMAT'].get(f)}")
        for f in sorted(set(x["INFO"]) | set(y["INFO"])):
            if x["INFO"].get(f) != y["INFO"].get(f):
                diffs.append(f"INFO.{f} {x['INFO'].get(f)}->{y['INFO'].get(f)}")
        for d in diffs:
            counts[d.split(" ")[0]] += 1
        if diffs:
            rows.append((k, "both", diffs))
    for k in sorted(a.keys() - b.keys()):
        rows.append((k, "base only", [f"GT {a[k]['FORMAT'].get('GT')} QUAL {a[k]['QUAL']}"]))
    for k in sorted(b.keys() - a.keys()):
        rows.append((k, "other only", [f"GT {b[k]['FORMAT'].get('GT')} QUAL {b[k]['QUAL']}"]))
    print(f"records: base {len(a)}, other {len(b)}, shared {len(both)}, base only {len(a.keys() - b.keys())}, other only {len(b.keys() - a.keys())}, shared sites with any difference {sum(1 for r in rows if r[1] == 'both')}")
    print("field differences at shared sites: " + (", ".join(f"{f} {n}" for f, n in sorted(counts.items())) or "none"))
    if rows:
        print("\n| Site | Where | Differences | GIAB base | GIAB other | PairHMM batch at or before |")
        print("|---|---|---|---|---|---|")
    for k, where, diffs in sorted(rows, key=lambda r: (r[0][0], r[0][1])):
        t = "."
        if tr:
            i = bisect.bisect_right(starts, k[1]) - 1
            if i >= 0:
                kv = tr[i][1]
                t = f"@{tr[i][0]} max|d|={kv.get('max_abs_dlog10')} flips={kv.get('argmax_flips')}/{kv.get('reads')}"
        print(f"| {k[0]}:{k[1]} {k[2]}>{k[3]} | {where} | {'; '.join(diffs)} | {ha.get(k[:2], '.')} | {hb.get(k[:2], '.')} | {t} |")


if __name__ == "__main__":
    main()
