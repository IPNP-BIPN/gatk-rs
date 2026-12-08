#!/usr/bin/env python3
"""hap.py on both sides' HaplotypeCaller calls against the GIAB truth, and one Markdown report.

    python3 tools/giab/report.py --spec tools/giab/HG002.json --data DIR --results DIR \
        --bench chain.json --out report.md

`--results` is bench.py --scale's directory, run with --keep-port-output: HaplotypeCaller/oracle
and HaplotypeCaller/port each hold calls.vcf.gz. `--bench` is its JSON (one or several, merged):
each step's exit codes and whether the outputs agree under the conformance masks. The report adds
what those masks do not say: whether the two VCFs are identical once decompressed, unmasked.
"""

import argparse
import csv
import gzip
import hashlib
import json
import subprocess
from pathlib import Path

METRICS = ("TRUTH.TOTAL", "TRUTH.TP", "TRUTH.FN", "QUERY.FP", "METRIC.Recall", "METRIC.Precision", "METRIC.F1_Score")


def happy(spec, data, vcf, out, threads):
    """Run hap.py in its pinned image; return the summary rows, or the reason it gave none."""
    out.mkdir(parents=True, exist_ok=True)
    result = subprocess.run(
        ["docker", "run", "--rm", "--platform", "linux/amd64",
         "-v", f"{data.resolve()}:/data:ro", "-v", f"{vcf.parent.resolve()}:/query:ro", "-v", f"{out.resolve()}:/out",
         spec["images"]["happy"], "/opt/hap.py/bin/hap.py",
         f"/data/truth.{spec['contig']}.vcf.gz", f"/query/{vcf.name}",
         "-f", f"/data/truth.{spec['contig']}.bed", "-r", f"/data/{spec['contig']}.fasta",
         "-o", "/out/happy", "--threads", str(threads)],
        capture_output=True, text=True,
    )
    summary = out / "happy.summary.csv"
    if result.returncode != 0 or not summary.exists():
        return None, f"hap.py exit {result.returncode}: {(result.stderr or result.stdout).strip()[-300:]}"
    with open(summary) as handle:
        return [r for r in csv.DictReader(handle) if r["Filter"] == "ALL"], None


def decompressed_sha256(path):
    digest = hashlib.sha256()
    with gzip.open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--spec", required=True)
    parser.add_argument("--data", required=True)
    parser.add_argument("--results", required=True)
    parser.add_argument("--bench", nargs="+", default=[])
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--run-url", default="")
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    spec = json.loads(Path(options.spec).read_text())
    data, results = Path(options.data), Path(options.results)

    steps = {}
    for path in options.bench:
        steps.update(json.loads(Path(path).read_text()).get("steps", {}))

    lines = [f"## GIAB {spec['sample']} {spec['contig']}: GATK 4.7.0.0 and the port", ""]
    if options.run_url:
        lines += [f"Run: {options.run_url}", ""]
    lines += ["| Step | Reference | Port | Outputs equal (conformance masks) |", "|---|---|---|---|"]
    for step in spec["steps"]:
        entry = steps.get(step["name"])
        if entry is None or "reason" in entry:
            lines.append(f"| {step['name']} | not run | not run | {entry['reason'] if entry else 'no measurement'} |")
            continue

        def state(run):
            if run["exit"] == 0:
                return f"{run['wall']:.0f} s, {run['rss_kib'] / 1048576:.1f} GiB"
            return "out of memory" if run.get("oom_killed") else "timeout" if run.get("timed_out") else f"exit {run['exit']}"

        lines.append(f"| {step['name']} | {state(entry['oracle'])} | {state(entry['port'])} | "
                     f"{'yes' if entry.get('bytes_equal') else 'no' if 'bytes_equal' in entry else 'not compared'} |")

    calls = {side: results / "HaplotypeCaller" / side / "calls.vcf.gz" for side in ("oracle", "port")}
    lines += ["", "| Side | Type | Truth | TP | FN | FP | Recall | Precision | F1 |", "|---|---|---|---|---|---|---|---|---|"]
    for side, vcf in calls.items():
        label = "GATK 4.7.0.0" if side == "oracle" else "gatk-rs"
        if not vcf.exists():
            lines.append(f"| {label} | | no calls.vcf.gz: HaplotypeCaller did not finish | | | | | | |")
            continue
        rows, reason = happy(spec, data, vcf, results / "happy" / side, options.threads)
        if rows is None:
            lines.append(f"| {label} | | {reason} | | | | | | |")
            continue
        for row in rows:
            lines.append(f"| {label} | {row['Type']} | " + " | ".join(row[m] for m in METRICS) + " |")

    lines.append("")
    if all(v.exists() for v in calls.values()):
        a, b = (decompressed_sha256(calls[s]) for s in ("oracle", "port"))
        lines.append(f"Decompressed VCF contents, unmasked: {'identical' if a == b else 'different'} "
                     f"(reference {a[:16]}, port {b[:16]}).")
    else:
        lines.append("Decompressed VCF contents: not compared, one side has no calls.")
    Path(options.out).write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
