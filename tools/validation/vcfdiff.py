#!/usr/bin/env python3
"""Field-level divergence between two VCFs (or VQSR .tranches files), as JSON.

    vcfdiff.py A.vcf.gz B.vcf.gz [--json out.json]

Records are matched on CHROM, POS, REF and ALT; header lines are not compared, because they carry
command lines, dates and paths. For every matched record this counts which fields differ and keeps
the largest absolute difference of every numeric field: QUAL, each INFO key, and each FORMAT key
per sample, element by element for lists such as PL and AD. A genotype (GT) that differs and a site
present on one side only are counted on their own, because they are not "last digits".

A .tranches file is compared cell by cell on the rows both sides have.
"""

import argparse
import gzip
import json
import math
import sys


def num(text):
    try:
        v = float(text)
    except ValueError:
        return None
    return v if math.isfinite(v) else None


def max_delta(a, b):
    """Largest |a_i - b_i| over the elements of two comma-separated values; None if not numeric."""
    xs, ys = a.split(","), b.split(",")
    if len(xs) != len(ys):
        return None
    best = 0.0
    for x, y in zip(xs, ys):
        if x == y:
            continue
        nx, ny = num(x), num(y)
        if nx is None or ny is None:
            return None
        best = max(best, abs(nx - ny))
    return best


class Field:
    def __init__(self):
        self.compared = self.differ = self.non_numeric = 0
        self.max_abs = 0.0
        self.example = None

    def add(self, a, b, where):
        self.compared += 1
        if a == b:
            return
        self.differ += 1
        d = max_delta(a, b)
        if d is None:
            self.non_numeric += 1
        elif d > self.max_abs:
            self.max_abs = d
            self.example = f"{where}: {a} vs {b}"
        if self.example is None:
            self.example = f"{where}: {a} vs {b}"

    def summary(self):
        return {k: v for k, v in vars(self).items() if v or k in ("compared", "differ")}


def records(path):
    opener = gzip.open if open(path, "rb").read(2) == b"\x1f\x8b" else open
    with opener(path, "rt") as f:
        samples = []
        for line in f:
            if line.startswith("##"):
                continue
            cols = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                samples = cols[9:]
                continue
            yield (cols[0], int(cols[1]), cols[3], cols[4]), cols, samples


def info_map(text):
    if text == ".":
        return {}
    out = {}
    for item in text.split(";"):
        k, _, v = item.partition("=")
        out[k] = v if _ else "<flag>"
    return out


def compare_vcf(a_path, b_path):
    a = {k: (c, s) for k, c, s in records(a_path)}
    fields = {}
    only_b, identical, gt_differ, n_b = [], 0, 0, 0
    sites_with_any_difference = 0

    def field(name):
        return fields.setdefault(name, Field())

    for key, cb, samples in records(b_path):
        n_b += 1
        if key not in a:
            only_b.append(key)
            continue
        ca, _ = a.pop(key)
        if ca == cb:
            identical += 1
            continue
        sites_with_any_difference += 1
        where = f"{key[0]}:{key[1]} {key[2]}>{key[3]}"
        field("QUAL").add(ca[5], cb[5], where)
        field("FILTER").add(ca[6], cb[6], where)
        ia, ib = info_map(ca[7]), info_map(cb[7])
        for k in sorted(set(ia) | set(ib)):
            field(f"INFO/{k}").add(ia.get(k, "<absent>"), ib.get(k, "<absent>"), where)
        if len(ca) > 9:
            fa, fb = ca[8].split(":"), cb[8].split(":")
            for i, sample in enumerate(samples):
                va = dict(zip(fa, ca[9 + i].split(":")))
                vb = dict(zip(fb, cb[9 + i].split(":")))
                for k in sorted(set(va) | set(vb)):
                    x, y = va.get(k, "<absent>"), vb.get(k, "<absent>")
                    if k == "GT":
                        gt_differ += x.replace("|", "/") != y.replace("|", "/")
                    field(f"FORMAT/{k}").add(x, y, f"{where} {sample}")
    only_a = list(a)
    return {
        "records_a": len(only_a) + n_b - len(only_b),
        "records_b": n_b,
        "only_in_a": len(only_a),
        "only_in_b": len(only_b),
        "identical_records": identical,
        "records_with_a_difference": sites_with_any_difference,
        "genotypes_differ": gt_differ,
        "examples_only_in_a": [f"{c}:{p} {r}>{x}" for c, p, r, x in only_a[:5]],
        "examples_only_in_b": [f"{c}:{p} {r}>{x}" for c, p, r, x in only_b[:5]],
        "fields": {k: v.summary() for k, v in sorted(fields.items()) if v.differ},
    }


def compare_tranches(a_path, b_path):
    def rows(path):
        lines = [l.strip() for l in open(path) if l.strip() and not l.startswith("#")]
        head = lines[0].split(",")
        return head, {r.split(",")[0]: r.split(",") for r in lines[1:]}

    ha, ra = rows(a_path)
    hb, rb = rows(b_path)
    fields = {}
    for t in sorted(set(ra) & set(rb), key=float):
        for name, x, y in zip(ha, ra[t], rb[t]):
            fields.setdefault(name, Field()).add(x, y, f"tranche {t}")
    return {
        "rows_a": len(ra), "rows_b": len(rb), "header_differs": ha != hb,
        "fields": {k: v.summary() for k, v in fields.items() if v.differ},
    }


def compare(a_path, b_path):
    if a_path.endswith(".tranches"):
        return compare_tranches(a_path, b_path)
    return compare_vcf(a_path, b_path)


def main(argv):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("a")
    p.add_argument("b")
    p.add_argument("--json", help="write the result here as well as to stdout")
    args = p.parse_args(argv)
    result = compare(args.a, args.b)
    text = json.dumps(result, indent=1)
    if args.json:
        with open(args.json, "w") as f:
            f.write(text + "\n")
    print(text)


if __name__ == "__main__":
    main(sys.argv[1:])
