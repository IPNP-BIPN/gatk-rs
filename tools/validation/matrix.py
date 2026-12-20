#!/usr/bin/env python3
"""The divergence matrix of the x86 validation, as Markdown and JSON.

    matrix.py ROOT --out report.md

ROOT holds one directory per job (the workflow's `validation-<job>` artefacts). Each job directory
has `host.json` (CPU, flags, glibc, Java) and one directory per side that pipeline.sh filled:

    gatk-fastest   GATK, --pair-hmm-implementation FASTEST_AVAILABLE (the default)
    gatk-logless   GATK, --pair-hmm-implementation LOGLESS_CACHING
    port           the port, chained on its own outputs
    port-on-gatk-fastest, port-on-gatk-logless
                   the port, each step after HaplotypeCaller fed GATK's output of the step before
    port-avx2, port-avx512
                   the port with --pair-hmm-implementation AVX_LOGLESS_CACHING, where it has it

The comparisons are the port against each GATK side on the same host, chained and step-level, and
three controls: GATK's two kernels against each other, x86 GATK against arm64 GATK, and the port
on each host against the port on every other host (which must be zero).
"""

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import vcfdiff  # noqa: E402

STAGES = ["hc.g.vcf.gz", "gg.vcf.gz", "indel.recal", "indel.tranches", "snp.recal",
          "snp.tranches", "final.vcf.gz"]
HEADLINE = ["QUAL", "FORMAT/GQ", "FORMAT/PL", "INFO/VQSLOD"]


def jobs(root):
    out = {}
    for d in sorted(p for p in root.iterdir() if (p / "host.json").exists()):
        out[d.name] = (d, json.loads((d / "host.json").read_text()))
    return out


def pairs(js):
    """(label, a_dir, b_dir, step_level) for every comparison the report makes."""
    out = []
    names = list(js)
    for name, (d, host) in js.items():
        h = f"{name} ({host['class']})"
        for g in ("gatk-fastest", "gatk-logless"):
            if (d / g).exists():
                out.append((f"{h}: port vs {g}, chained", d / g, d / "port", False))
                out.append((f"{h}: port vs {g}, step-level", d / g, d / f"port-on-{g}", True))
        # The port with its emulation of GKL's kernels (GATK_RS_GKL_PAIRHMM), where it has one.
        for side in sorted(x.name for x in d.glob("port-avx*")):
            out.append((f"{h}: {side} vs gatk-fastest, chained", d / "gatk-fastest", d / side, False))
        if (d / "gatk-logless").exists():
            out.append((f"{h}: control, gatk-logless vs gatk-fastest", d / "gatk-fastest",
                        d / "gatk-logless", False))
    arm = [n for n in names if js[n][1]["class"].startswith("arm64")]
    x86 = [n for n in names if not js[n][1]["class"].startswith("arm64")]
    for a in arm:
        for x in x86:
            for g in ("gatk-fastest", "gatk-logless"):
                out.append((f"control: {x} {g} vs {a} gatk-fastest", js[x][0] / g,
                            js[a][0] / "gatk-fastest", False))
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            out.append((f"control: port {a} vs port {b} (must be zero)", js[a][0] / "port",
                        js[b][0] / "port", False))
    return out


def cell(field):
    if not field:
        return "0"
    return f"{field['differ']} / {field['max_abs']:g}"


def main(argv):
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args(argv)
    js = jobs(args.root)
    results = []
    lines = ["# x86 validation: the port against GATK 4.7.0.0", ""]
    lines += ["## Hosts", "", "| job | class | CPU | glibc | Java | GATK PairHMM (FASTEST_AVAILABLE) | glibc log10 vs port's | port commit |",
              "|---|---|---|---|---|---|---|---|"]
    for name, (_, h) in js.items():
        lines.append(f"| {name} | {h['class']} | {h['cpu']} | {h['glibc']} | {h['java']} | "
                     f"{h.get('pairhmm', '')} | {h.get('glibc_log10_vs_port', '')} | {h.get('port_commit', '')} |")
    lines += ["", "Cells: records with a difference in that field / max |Δ|. `sites` is "
              "records only in the reference / only in the other side; `GT` counts genotypes "
              "that differ.", ""]
    for label, a, b, step in pairs(js):
        lines += [f"## {label}", "",
                  "| stage | records | sites ±  | records differing | GT | " + " | ".join(HEADLINE)
                  + " | other fields (differ / max |Δ|) |",
                  "|---|---|---|---|---|" + "---|" * len(HEADLINE) + "---|"]
        for stage in STAGES:
            fa, fb = a / stage, b / stage
            if step and stage == "hc.g.vcf.gz":
                continue
            if not (fa.exists() and fb.exists()):
                lines.append(f"| {stage} | missing: {'' if fa.exists() else a.name} "
                             f"{'' if fb.exists() else b.name} |")
                continue
            r = vcfdiff.compare(str(fa), str(fb))
            results.append({"comparison": label, "stage": stage, **r})
            f = r["fields"]
            if stage.endswith(".tranches"):
                other = ", ".join(f"{k} {cell(v)}" for k, v in f.items()) or "none"
                lines.append(f"| {stage} | {r['rows_a']} / {r['rows_b']} rows | | | | "
                             + " | ".join("" for _ in HEADLINE) + f" | {other} |")
                continue
            other = ", ".join(f"{k} {cell(v)}" for k, v in f.items() if k not in HEADLINE)
            lines.append(
                f"| {stage} | {r['records_a']} / {r['records_b']} | "
                f"-{r['only_in_a']} +{r['only_in_b']} | {r['records_with_a_difference']} | "
                f"{r['genotypes_differ']} | " + " | ".join(cell(f.get(k)) for k in HEADLINE)
                + f" | {other or 'none'} |")
        lines.append("")
    args.out.write_text("\n".join(lines) + "\n")
    args.out.with_suffix(".json").write_text(json.dumps(
        {"hosts": {n: h for n, (_, h) in js.items()}, "comparisons": results}, indent=1) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main(sys.argv[1:])
