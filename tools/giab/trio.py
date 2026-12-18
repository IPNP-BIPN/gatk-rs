#!/usr/bin/env python3
"""The GIAB Ashkenazi trio, whole genome, GATK 4.7.0.0 and the port: shards, data, diffs, report.

    python3 tools/giab/trio.py shards INTERVAL_LIST [--write]       # the shard plan, from the calling regions
    python3 tools/giab/trio.py matrix [--contigs chr20,chr21]       # the workflow's matrices, as JSON
    python3 tools/giab/trio.py data DIR --what shared|shard|vqsr|truth [--sample S] [--shard N]
    python3 tools/giab/trio.py diff REFERENCE.vcf.gz PORT.vcf.gz --out diff.json
    python3 tools/giab/trio.py happy --data DIR --sample S --vcf FINAL.vcf.gz --out DIR
    python3 tools/giab/trio.py report --collected DIR --out report.md

`tools/giab/trio.json` is the spec, in the form of `tools/giab/HG002.json`: public sources, the
command that derives each file in a pinned image, and the steps `tools/speed/bench.py --scale`
runs on both sides. What it adds is the trio and the genome:

* **Shards.** One runner has 4 cores, 14 GB and 6 hours, and GATK's HaplotypeCaller took 5214 s
  on chr20 alone, so the genome is cut into shards of at most `shard_bases` of the Broad's hg38
  calling regions (`wgs_calling_regions.hg38.interval_list`), chr1-22, each shard on one contig.
  Every (sample, shard) is one job from the read slice onwards: MarkDuplicatesSpark,
  BaseRecalibrator, ApplyBQSR and HaplotypeCaller `-ERC GVCF`, both sides. Then one job per shard
  runs GenomicsDBImport and GenotypeGVCFs on the three samples' GVCFs, and one job gathers the
  shards and runs VQSR, SNP then INDEL. Each port step reads the reference's output of the step
  before, as in HG002.json.
* **Duplicate marking and BQSR are per shard**, not per genome: a shard's reads are the slice of
  the 60x BAM over the shard's span plus `slice_padding` on each side, downsampled to 30x by read
  name. Best Practices runs both on the whole genome; per shard is what fits a runner, and both
  sides get the same shards.
* **The diffs are classified**, not only counted: per record, which fields differ.
"""

import argparse
import collections
import csv
import gzip
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SPEC = HERE / "trio.json"
CONTIGS = [f"chr{i}" for i in range(1, 23)]


def load_spec():
    return json.loads(SPEC.read_text())


# --- shards ---------------------------------------------------------------------------------

def calling_regions(path):
    """The interval list's intervals on chr1-22, 1-based closed, in the file's order."""
    regions = []
    for line in Path(path).read_text().splitlines():
        if not line or line.startswith("@"):
            continue
        contig, start, end = line.split("\t")[:3]
        if contig in CONTIGS:
            regions.append((contig, int(start), int(end)))
    return regions


def plan_shards(regions, size, padding, split_before=()):
    """Each contig's calling regions cut into runs of at most `size` bases, in genome order.

    A contig with N calling bases gets ceil(N / size) shards of near-equal share, so no shard is a
    sliver; a cut falls inside a calling region where it must. The shard's reads are the slice
    from its first base minus `padding` to its last plus `padding`.
    """
    shards = []
    for contig in CONTIGS:
        mine = [(s, e) for c, s, e in regions if c == contig]
        total = sum(e - s + 1 for s, e in mine)
        count = -(-total // size)
        share = -(-total // count)
        current, have = [], 0
        for start, end in mine:
            while start <= end:
                take = min(end - start + 1, share - have)
                current.append((start, start + take - 1))
                have += take
                start += take
                if have == share:
                    shards.append(current)
                    current, have = [], 0
        if current:
            shards.append(current)
        for index, shard in enumerate(shards):
            if isinstance(shard, list):
                shards[index] = {"contig": contig, "intervals": [f"{contig}:{s}-{e}" for s, e in shard]}
    out = []
    for index, shard in enumerate(shards):
        contig = shard["contig"]
        # A shard holding a split point is cut there into s<n>a, s<n>b, ...: the other names stay.
        pieces, current = [], []
        for interval in shard["intervals"]:
            if current and interval.split("-")[0] in split_before:
                pieces.append(current)
                current = []
            current.append(interval)
        pieces.append(current)
        for piece, intervals in enumerate(pieces):
            first = int(intervals[0].split(":")[1].split("-")[0])
            last = int(intervals[-1].split("-")[-1])
            suffix = "abcdefgh"[piece] if len(pieces) > 1 else ""
            out.append({"name": f"s{index:03d}{suffix}", "contig": contig, "intervals": intervals,
                        "slice": f"{contig}:{max(1, first - padding)}-{last + padding}",
                        "bases": sum(int(i.split("-")[-1]) - int(i.split(":")[1].split("-")[0]) + 1
                                     for i in intervals)})
    return out


def command_shards(options):
    spec = load_spec()
    digest = hashlib.sha256(Path(options.interval_list).read_bytes()).hexdigest()
    pinned = spec["sources"]["calling_regions"]["sha256"]
    if digest != pinned:
        raise SystemExit(f"calling regions sha256 {digest}, pinned {pinned}")
    shards = plan_shards(calling_regions(options.interval_list), spec["shard_bases"], spec["slice_padding"],
                         set(spec.get("split_before", [])))
    if options.write:
        spec["shards"] = shards
        SPEC.write_text(json.dumps(spec, indent=1) + "\n")
    elif shards != spec["shards"]:
        raise SystemExit("trio.json's shards are not what the calling regions give: run with --write")
    print(f"{len(shards)} shards, {sum(s['bases'] for s in shards)} bases, "
          f"largest {max(s['bases'] for s in shards)}")
    return 0


def command_matrix(options):
    """The workflow's matrices: (sample, shard) jobs, shard jobs, sample jobs."""
    spec = load_spec()
    wanted = set(options.contigs.split(",")) if options.contigs and options.contigs != "all" else set(CONTIGS)
    shards = [s for s in spec["shards"] if s["contig"] in wanted]
    # --shards s002,s051 runs those alone (s002 also names s002a, s002b...); the rest come from
    # another run (the workflow's reuse_run), so `count` and `names` stay the whole plan's.
    subset = [x for x in (options.shards or "").split(",") if x]
    run = [s for s in shards if not subset or any(s["name"].rstrip("abcdefgh") == x or s["name"] == x for x in subset)]
    samples = list(spec["samples"])
    one = lambda s: {"shard": s["name"], "intervals": " ".join(f"-L {i}" for i in s["intervals"])}
    print(json.dumps({
        "sample_shard": {"include": [{"sample": sample, **one(s)} for sample in samples for s in run]},
        "shard": {"include": [one(s) for s in run]},
        "sample": {"include": [{"sample": sample} for sample in samples]},
        "count": len(shards),
        "names": [s["name"] for s in shards],
        "running": [s["name"] for s in run],
    }, separators=(",", ":")))
    return 0


# --- data -----------------------------------------------------------------------------------

def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def command_data(options):
    """Derive one group of files into DIR, each in its pinned image, and record their hashes.

    The shared files (the chr1-22 reference) carry a pinned sha256; the per-shard and per-sample
    ones are recorded in DIR/derived-<what>.json, which travels with the job's results.
    """
    spec = load_spec()
    data = Path(options.dir)
    data.mkdir(parents=True, exist_ok=True)
    values = {k: v["url"] for k, v in spec["sources"].items()}
    if options.sample:
        values.update({k: v for k, v in spec["samples"][options.sample].items() if k != "what"})
        values["sample"] = options.sample
    if options.shard:
        shard = next(s for s in spec["shards"] if s["name"] == options.shard)
        values.update({"slice": shard["slice"], "contig": shard["contig"]})
    values["contigs"] = ",".join(CONTIGS)
    values["contigs_spaced"] = " ".join(CONTIGS)
    record = {}
    for entry in spec["data"][options.what]:
        path = data / entry["name"].format(**values)
        if not (path.exists() and entry.get("sha256") and entry["sha256"] == sha256(path)):
            command = entry["derive"].format(**values)
            print(f"deriving {path.name}: {command}", flush=True)
            result = subprocess.run(
                ["docker", "run", "--rm", "--platform", "linux/amd64", "-v", f"{data.resolve()}:/data",
                 "-w", "/data", spec["images"][entry["image"]], "sh", "-c", f"set -e; {command}"])
            if result.returncode != 0:
                path.unlink(missing_ok=True)
                raise SystemExit(f"could not derive {path.name}")
        digest = sha256(path)
        if entry.get("sha256") and digest != entry["sha256"] and not options.pin:
            raise SystemExit(f"{path.name}: sha256 {digest}, pinned {entry['sha256']}")
        if options.pin:
            entry["sha256"], entry["bytes"] = digest, path.stat().st_size
        record[path.name] = {"sha256": digest, "bytes": path.stat().st_size}
        print(f"ok {path.name} {digest} {path.stat().st_size}", flush=True)
    (data / f"derived-{options.what}.json").write_text(json.dumps(record, indent=1) + "\n")
    if options.pin:
        current = load_spec()
        current["data"][options.what] = spec["data"][options.what]
        SPEC.write_text(json.dumps(current, indent=1) + "\n")
    return 0


# --- diff -----------------------------------------------------------------------------------

def records(path):
    """(key, fields) per data line; the key is CHROM, POS, REF, ALT; the header is kept apart."""
    opener = gzip.open if open(path, "rb").read(2) == b"\x1f\x8b" else open
    header, body = [], {}
    order = []
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                header.append(line.rstrip("\n"))
                continue
            fields = line.rstrip("\n").split("\t")
            key = (fields[0], int(fields[1]), fields[3], fields[4])
            if key in body:
                key = key + (len(order),)
            body[key] = fields
            order.append(key)
    return header, body, order


def info(field):
    out = {}
    for item in field.split(";") if field != "." else []:
        name, _, value = item.partition("=")
        out[name] = value
    return out


def what_differs(a, b):
    """The names of what two records with one key disagree on: INFO keys, QUAL, FILTER, FORMAT."""
    names = []
    if a[5] != b[5]:
        names.append("QUAL")
    if a[6] != b[6]:
        names.append("FILTER")
    if a[2] != b[2]:
        names.append("ID")
    ia, ib = info(a[7]), info(b[7])
    names += [f"INFO/{k}" for k in sorted(set(ia) | set(ib)) if ia.get(k) != ib.get(k)]
    if a[8:] != b[8:]:
        fa, fb = a[8].split(":"), b[8].split(":")
        if fa != fb:
            names.append("FORMAT")
        else:
            for column in range(9, max(len(a), len(b))):
                va = dict(zip(fa, a[column].split(":"))) if column < len(a) else {}
                vb = dict(zip(fb, b[column].split(":"))) if column < len(b) else {}
                names += [f"FORMAT/{k}" for k in fa if va.get(k) != vb.get(k) and f"FORMAT/{k}" not in names]
    return names


def classify(oracle_path, port_path, examples=20):
    """Every difference between two VCFs, grouped by what differs, with examples and depths."""
    ha, a, order_a = records(oracle_path)
    hb, b, order_b = records(port_path)
    strip = lambda h: [x for x in h if not x.startswith(("##GATKCommandLine", "##source=", "##fileDate"))]
    out = {"reference_records": len(a), "port_records": len(b),
           "header_equal": strip(ha) == strip(hb), "order_equal": order_a == order_b, "classes": {}}
    only = {"only in the reference": [k for k in order_a if k not in b],
            "only in the port": [k for k in order_b if k not in a]}
    for name, keys in only.items():
        if keys:
            out["classes"][name] = {"count": len(keys), "examples": [list(k[:4]) for k in keys[:examples]]}
    for key in order_a:
        if key in b and a[key] != b[key]:
            what = what_differs(a[key], b[key])
            label = " ".join(what) if what else "same fields, other text"
            cls = out["classes"].setdefault(label, {"count": 0, "examples": [], "dp": []})
            cls["count"] += 1
            depth = info(a[key][7]).get("DP")
            if depth and depth.isdigit():
                cls["dp"].append(int(depth))
            if len(cls["examples"]) < examples:
                cls["examples"].append({"site": list(key[:4]), "reference": "\t".join(a[key][5:]),
                                        "port": "\t".join(b[key][5:])})
    for cls in out["classes"].values():
        if cls.get("dp"):
            dp = sorted(cls.pop("dp"))
            cls["dp_median"], cls["dp_max"], cls["dp_ge_400"] = dp[len(dp) // 2], dp[-1], sum(d >= 400 for d in dp)
        else:
            cls.pop("dp", None)
    out["identical"] = not out["classes"] and out["header_equal"]
    return out


def command_diff(options):
    result = classify(options.reference, options.port)
    result["files"] = {"reference": options.reference, "port": options.port}
    Path(options.out).write_text(json.dumps(result, indent=1) + "\n")
    print(f"{options.reference} vs {options.port}: "
          + ("identical" if result["identical"] else
             ", ".join(f"{k}: {v['count']}" for k, v in sorted(result["classes"].items(), key=lambda kv: -kv[1]["count"]))))
    return 0


# --- hap.py ---------------------------------------------------------------------------------

def command_happy(options):
    """hap.py v0.3.12 on one sample of the trio's final VCF, against its GIAB v4.2.1 truth."""
    spec = load_spec()
    data, vcf, out = Path(options.data).resolve(), Path(options.vcf).resolve(), Path(options.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    sample = options.sample
    # The sample's genotypes alone, ALTs it does not carry trimmed (-a) and AD dropped: hap.py does not
    # score AD, and its preprocess overruns its AD buffer and aborts on the trio's multi-allelic sites.
    # Hom-ref and no-call sites hap.py skips.
    subprocess.run(["docker", "run", "--rm", "--platform", "linux/amd64", "-v", f"{vcf.parent}:/in:ro",
                    "-v", f"{out}:/out", spec["images"]["bcftools"], "sh", "-c",
                    f"set -e; bcftools view --no-version -a -s {sample} -Ou /in/{vcf.name}"
                    f" | bcftools annotate --no-version -x FORMAT/AD -Oz -o /out/{sample}.vcf.gz"
                    f" && bcftools index -t /out/{sample}.vcf.gz"], check=True)
    result = subprocess.run(
        ["docker", "run", "--rm", "--platform", "linux/amd64", "-v", f"{data}:/data:ro", "-v", f"{out}:/out",
         spec["images"]["happy"], "/opt/hap.py/bin/hap.py",
         f"/data/{sample}.truth.vcf.gz", f"/out/{sample}.vcf.gz", "-f", f"/data/{sample}.truth.bed",
         "-r", "/data/GRCh38.chr1-22.fasta", "-o", "/out/happy", "--threads", str(options.threads),
         # A run over some contigs is scored on those contigs alone.
         *(["-l", options.contigs] if options.contigs and options.contigs != "all" else [])],
        capture_output=True, text=True)
    (out / "happy.log").write_text(result.stdout + result.stderr)
    if result.returncode != 0 or not (out / "happy.summary.csv").exists():
        raise SystemExit(f"hap.py exit {result.returncode}: {(result.stderr or result.stdout)[-500:]}")
    return 0


# --- attribution of HaplotypeCaller's differences -------------------------------------------

# Two things make GATK's output depend on the CPU it runs on. On x86 HotSpot replaces Math.log10
# with an intrinsic whose last bit can differ from StrictMath's (broadinstitute/gatk#8338); the
# port computes StrictMath's value on every CPU, as GATK does on arm64. And GATK's default kernels
# are GKL's AVX ones on x86. Each differing site is rerun on a window around it, GATK with the
# intrinsic off and under each Java kernel, the port under its GKL port, so each line says what
# moves it, or that nothing does (then the port is wrong). Value: (JVM options, tool arguments).
ORACLE_RUNS = {
    "gatk": ("", ""),
    "gatk-strict-log10": ("-XX:+UnlockDiagnosticVMOptions -XX:DisableIntrinsic=_dlog10", ""),
    "gatk-java-pairhmm": ("", "--pair-hmm-implementation LOGLESS_CACHING"),
    "gatk-java-sw": ("", "--smith-waterman JAVA"),
}
PORT_RUNS = {"port": "", "port-avx": "--pair-hmm-implementation AVX_LOGLESS_CACHING"}


def site_lines(path, contig, pos):
    """The GVCF's records at one position, without CHROM and POS, as one string (or None)."""
    found = []
    with gzip.open(path, "rt", errors="replace") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] == contig and int(f[1]) == pos:
                found.append("\t".join(f[2:]))
    return " | ".join(found) or None


def command_attribute(options):
    """Which kernel moves each HaplotypeCaller difference of one shard (see ORACLE_RUNS)."""
    sys.path.insert(0, str(HERE.parent / "coverage"))
    import run_array  # noqa: E402
    spec, data = load_spec(), Path(options.data).resolve()
    bam, port = Path(options.bam).resolve(), Path(options.port).resolve()
    work, out = Path(options.work).resolve(), Path(options.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    diff = json.loads(Path(options.diff).read_text())
    sites = []
    for label, cls in diff.get("classes", {}).items():
        for example in cls["examples"]:
            site = example["site"] if isinstance(example, dict) else example
            if (site[0], site[1]) not in [(s[0], s[1]) for s, _ in sites]:
                sites.append((site, label))
    gatk = 'java {jvm} ' + f'{run_array.JAVA_OPENS} -Xmx6g -cp "$ORACLE_CP" org.broadinstitute.hellbender.Main HaplotypeCaller'
    common = f"-R /data/GRCh38.chr1-22.fasta -I /bam/{bam.name} -ERC GVCF --native-pair-hmm-threads 1"
    result = []
    for (contig, pos, *_), label in sites:
        entry = {"site": f"{contig}:{pos}", "class": label}
        whole = {"gatk": site_lines(options.reference, contig, pos), "port": site_lines(options.port_gvcf, contig, pos)}
        for flank in (1500, 20000):
            window = f"{contig}:{max(1, pos - flank)}-{pos + flank}"
            runs = {name: f"{gatk.format(jvm=jvm)} {common} -L {window} {extra} -O /w/{name}.g.vcf.gz"
                    for name, (jvm, extra) in ORACLE_RUNS.items()}
            runs |= {name: f"/port/{port.name} HaplotypeCaller {common} -L {window} {extra} -O /w/{name}.g.vcf.gz"
                     for name, extra in PORT_RUNS.items()}
            here = work / f"{contig}-{pos}-{flank}"
            here.mkdir(parents=True, exist_ok=True)
            script = " && ".join(f"{{ {cmd} > /w/{name}.log 2>&1 || echo {name} failed; }}" for name, cmd in runs.items())
            subprocess.run(["docker", "run", "--rm", "--platform", run_array.PLATFORM, "-v", f"{data}:/data:ro",
                            "-v", f"{bam.parent}:/bam:ro", "-v", f"{port.parent}:/port:ro", "-v", f"{here}:/w",
                            run_array.IMAGE, f"{script}; chmod -R a+rwX /w"], check=True)
            lines = {name: site_lines(here / f"{name}.g.vcf.gz", contig, pos) if (here / f"{name}.g.vcf.gz").exists()
                     else "failed" for name in runs}
            # The window counts only if GATK's default there gives the whole shard's line.
            if lines["gatk"] == whole["gatk"]:
                break
        entry |= {"window": window, "reproduced": lines["gatk"] == whole["gatk"] and lines["port"] == whole["port"],
                  "lines": lines}
        same = lambda a, b: lines[a] == lines[b]
        entry["verdict"] = (
            "window does not reproduce the shard" if not entry["reproduced"]
            else "no difference on the window" if same("gatk", "port")
            else "x86 Math.log10 intrinsic: GATK with it off gives the port's line" if same("gatk-strict-log10", "port")
            else "GKL PairHMM: GATK with Java PairHMM gives the port's line" if same("gatk-java-pairhmm", "port")
            else "GKL Smith-Waterman: GATK with Java SW gives the port's line" if same("gatk-java-sw", "port")
            else "port: differs from GATK under every kernel")
        entry["port_avx_gives_gatk"] = same("port-avx", "gatk")
        result.append(entry)
        print(f"{entry['site']}: {entry['verdict']}", flush=True)
    Path(options.json).write_text(json.dumps(result, indent=1) + "\n")
    # Small windows of GATK's analysis-ready BAM around every site, for work off the runner.
    if sites:
        regions = " ".join(f"-L {c}:{max(1, p - 2000)}-{p + 2000}" for (c, p, *_), _ in sites)
        subprocess.run(["docker", "run", "--rm", "--platform", run_array.PLATFORM, "-v", f"{data}:/data:ro",
                        "-v", f"{bam.parent}:/bam:ro", "-v", f"{out}:/o", run_array.IMAGE,
                        f'java -cp "$ORACLE_CP" org.broadinstitute.hellbender.Main PrintReads -R /data/GRCh38.chr1-22.fasta '
                        f"-I /bam/{bam.name} {regions} -O /o/windows.bam; chmod -R a+rwX /o"], check=True)
    return 0


# --- reuse ----------------------------------------------------------------------------------

def command_reuse(options):
    """Bring another run's outputs for the shards this run does not redo (the workflow's reuse_run).

    Only shards of the current plan that this run is not running are taken, so a shard that was
    split (s002 into s002a, s002b...) or rerun is never mixed in from the older run; and only the
    per-shard outputs: that run's VQSR, hap.py and report are not this run's.
    """
    spec = load_spec()
    wanted = set(options.contigs.split(",")) if options.contigs and options.contigs != "all" else set(CONTIGS)
    names = {s["name"] for s in spec["shards"] if s["contig"] in wanted}
    subset = [x for x in options.shards.split(",") if x]
    running = {n for n in names if any(n.rstrip("abcdefgh") == x or n == x for x in subset)}
    keep = names - running
    source, target = Path(options.__dict__["from"]), Path(options.to)
    taken = []
    if options.kind == "joint":
        for path in sorted(source.glob("*-joint.vcf.gz*")):
            shard = path.name.split("-joint.vcf.gz")[0]
            if shard in keep and not (target / path.name).exists():
                (target / path.name).write_bytes(path.read_bytes())
                taken.append(shard)
    else:
        for path in sorted(source.iterdir()):
            parts = path.name.split("-")
            shard = parts[-1]
            if parts[:2] in (["json", "sample"], ["json", "joint"]) and shard in keep:
                dest = target / f"reused-{path.name}"
                dest.mkdir(parents=True, exist_ok=True)
                for f in path.iterdir():
                    if f.is_file():
                        (dest / f.name).write_bytes(f.read_bytes())
                taken.append(path.name)
    print(f"reused {len(set(taken))} {options.kind} entries for {len(keep)} shards not rerun")
    return 0


# --- report ---------------------------------------------------------------------------------

METRICS = ("TRUTH.TOTAL", "TRUTH.TP", "TRUTH.FN", "QUERY.FP", "METRIC.Recall", "METRIC.Precision", "METRIC.F1_Score")


def gib(kib):
    return f"{kib / 1048576:.1f} GiB"


def command_report(options):
    """One Markdown report from what the jobs left: bench JSONs, diff JSONs, hap.py summaries.

    `--collected` holds every artifact the run uploaded, each in its own directory.
    """
    spec = load_spec()
    root = Path(options.collected)
    lines = ["## GIAB HG002/HG003/HG004, chr1-22, GRCh38: GATK 4.7.0.0 and the port", ""]
    if options.run_url:
        lines += [f"Run: {options.run_url}", ""]
    if options.port_sha:
        lines += [f"Port built from {options.port_sha}.", ""]

    # Steps: per (step, sample) summed over shards; one row per step when it is not per sample.
    per = collections.OrderedDict()
    failures = []
    for path in sorted(root.glob("**/bench-*.json")):
        document = json.loads(path.read_text())
        sample = (document.get("scale", {}).get("vars") or {}).get("sample", "trio")
        for name, entry in document.get("steps", {}).items():
            row = per.setdefault((name, sample), {"shards": 0, "equal": 0, "compared": 0,
                                                  "oracle": [0.0, 0.0, 0], "port": [0.0, 0.0, 0],
                                                  "failed": {"oracle": 0, "port": 0}})
            row["shards"] += 1
            if "reason" in entry:
                failures.append(f"{name} {sample} {path.parent.name}: {entry['reason']}")
                continue
            for side in ("oracle", "port"):
                run = entry[side]
                if run["exit"] != 0:
                    row["failed"][side] += 1
                    failures.append(f"{name} {sample} {path.parent.name} {side}: "
                                    + ("out of memory" if run.get("oom_killed") else "timeout" if run.get("timed_out")
                                       else f"exit {run['exit']}") + " " + " / ".join(run.get("log_tail", [])[-2:]))
                    continue
                row[side][0] += run["wall"]
                row[side][1] += run["cpu"]
                row[side][2] = max(row[side][2], run["rss_kib"])
            if "bytes_equal" in entry:
                row["compared"] += 1
                row["equal"] += bool(entry["bytes_equal"])
    lines += ["### Wall time and peak memory per step", "",
              "Wall and CPU are summed over the shards; peak RSS is the largest shard's.", "",
              "| Step | Sample | Shards | GATK wall | GATK CPU | GATK peak | Port wall | Port CPU | Port peak | Outputs equal (masks) |",
              "|---|---|---|---|---|---|---|---|---|---|"]
    for (name, sample), row in per.items():
        o, p = row["oracle"], row["port"]
        fail = lambda side: f" ({row['failed'][side]} failed)" if row["failed"][side] else ""
        lines.append(f"| {name} | {sample} | {row['shards']} | {o[0] / 3600:.2f} h{fail('oracle')} | {o[1] / 3600:.2f} h | "
                     f"{gib(o[2])} | {p[0] / 3600:.2f} h{fail('port')} | {p[1] / 3600:.2f} h | {gib(p[2])} | "
                     f"{row['equal']}/{row['compared']} |")
    if failures:
        lines += ["", "Runs that did not finish:", ""] + [f"- {f}" for f in failures[:60]]

    # hap.py, per sample and side, ALL and PASS.
    lines += ["", "### hap.py v0.3.12 against GIAB v4.2.1, per sample", "",
              "| Sample | Side | Type | Filter | Truth | TP | FN | FP | Recall | Precision | F1 |",
              "|---|---|---|---|---|---|---|---|---|---|---|"]
    for sample in spec["samples"]:
        for side, label in (("oracle", "GATK 4.7.0.0"), ("port", "gatk-rs")):
            found = list(root.glob(f"**/happy-{sample}-{side}/happy.summary.csv"))
            if not found:
                lines.append(f"| {sample} | {label} | | | no hap.py summary | | | | | | |")
                continue
            with open(found[0]) as handle:
                for row in csv.DictReader(handle):
                    lines.append(f"| {sample} | {label} | {row['Type']} | {row['Filter']} | "
                                 + " | ".join(row[m] for m in METRICS) + " |")

    # Diffs, by step, summed over shards.
    lines += ["", "### What differs between the two sides' VCFs, by step", "",
              "Each port step ran on the reference's output of the step before, so a row is that step's own difference.", "",
              "| Step | Files compared | Identical | Class (fields that differ) | Records | Of them at DP >= 400 |",
              "|---|---|---|---|---|---|"]
    diffs = collections.OrderedDict()
    for path in sorted(root.glob("**/diff-*.json")):
        step = path.stem.split("-")[1]
        document = json.loads(path.read_text())
        agg = diffs.setdefault(step, {"files": 0, "identical": 0, "classes": collections.Counter(), "deep": collections.Counter()})
        agg["files"] += 1
        agg["identical"] += bool(document["identical"])
        for label, cls in document["classes"].items():
            agg["classes"][label] += cls["count"]
            agg["deep"][label] += cls.get("dp_ge_400", 0)
        if not document["header_equal"]:
            agg["classes"]["header lines"] += 1
    for step, agg in diffs.items():
        if not agg["classes"]:
            lines.append(f"| {step} | {agg['files']} | {agg['identical']} | none | 0 | |")
        for label, count in agg["classes"].most_common():
            lines.append(f"| {step} | {agg['files']} | {agg['identical']} | {label} | {count} | {agg['deep'][label]} |")
    attributed = sorted(root.glob("**/attribute-*.json"))
    if attributed:
        lines += ["", "### HaplotypeCaller's differences, site by site", "",
                  "| sample | site | what differs | cause | the port's GKL kernel gives GATK's line |", "|---|---|---|---|:-:|"]
        for path in attributed:
            sample = path.stem.split("-")[1]
            for entry in json.loads(path.read_text()):
                lines.append(f"| {sample} | {entry['site']} | {entry['class']} | {entry['verdict']} | "
                             f"{'yes' if entry['port_avx_gives_gatk'] else 'no'} |")
    Path(options.out).write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("shards")
    p.add_argument("interval_list")
    p.add_argument("--write", action="store_true")
    p = sub.add_parser("matrix")
    p.add_argument("--contigs", default="all")
    p.add_argument("--shards", default="")
    p = sub.add_parser("data")
    p.add_argument("dir")
    p.add_argument("--what", required=True, choices=("shared", "shard", "vqsr", "truth"))
    p.add_argument("--sample")
    p.add_argument("--shard")
    p.add_argument("--pin", action="store_true")
    p = sub.add_parser("diff")
    p.add_argument("reference")
    p.add_argument("port")
    p.add_argument("--out", required=True)
    p = sub.add_parser("happy")
    p.add_argument("--data", required=True)
    p.add_argument("--sample", required=True)
    p.add_argument("--vcf", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--contigs", default="all")
    p = sub.add_parser("attribute")
    p.add_argument("--diff", required=True)
    p.add_argument("--reference", required=True, help="GATK's GVCF of the whole shard")
    p.add_argument("--port-gvcf", required=True, help="the port's GVCF of the whole shard")
    p.add_argument("--bam", required=True, help="GATK's analysis-ready BAM (indexed)")
    p.add_argument("--port", required=True)
    p.add_argument("--data", required=True)
    p.add_argument("--work", required=True)
    p.add_argument("--json", required=True)
    p.add_argument("--out", required=True, help="where the BAM windows go")
    p = sub.add_parser("reuse")
    p.add_argument("--from", required=True)
    p.add_argument("--to", required=True)
    p.add_argument("--contigs", default="all")
    p.add_argument("--shards", default="")
    p.add_argument("--kind", required=True, choices=("joint", "json"))
    p = sub.add_parser("report")
    p.add_argument("--collected", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--run-url", default="")
    p.add_argument("--port-sha", default="")
    options = parser.parse_args(argv)
    return globals()[f"command_{options.command}"](options)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
