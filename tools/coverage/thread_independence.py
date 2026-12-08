#!/usr/bin/env python3
"""The port's tools at one thread and at N, which must be the same bytes (#72).

A parallel path that is only concordant is not a claim this programme makes. This takes rows of each
Spark tool's covering array and runs the port twice on each, with `RAYON_NUM_THREADS=1` and
`RAYON_NUM_THREADS=N`, which governs bwa-mem4's pool and, through `bwa_threads`, the `-t` it is
given. What is compared is the exit code, stdout and the sha256 of every file written.

A tool with a parallel path runs every row of its array; the others, which spawn no thread to vary,
run a sample, so that a thread added later cannot arrive unobserved.

    python3 tools/coverage/thread_independence.py --port target/release/gatk
    python3 tools/coverage/thread_independence.py --port target/release/gatk --host --fixtures DIR
    python3 tools/coverage/thread_independence.py --port gatk --host --fixtures DIR --all-tools \
        --root /work --digests platform.json [--oracle]

`--all-tools` adds every other tool's array (a sample of rows each); a tool that needs an interpreter,
a server or the gCNV environment is left to the container suites. `--digests` writes, per row, the
SHA-256 of what the run left once decompressed (`bit_identity.py` compares them across platforms):
BGZF inflated, text as is, CRAM kept whole for the compare job to decode. `--oracle` runs the
reference on the same rows, in the container, and writes its digests beside the port's.

By default both runs are in the container, at the array's paths, with the binary CI builds. `--host`
runs the binary here with `/work` rewritten, for a laptop; a row that needs ISA-L refuses on both
sides there and counts as a refusal, so only the x86-64 run is the measurement.
"""

import argparse
import gzip
import hashlib
import zlib
import json
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import run_array  # noqa: E402

# The tools that reach `bwa_threads`, directly or through `bwa_align`.
PARALLEL = {
    "BwaSpark",
    "BwaAndMarkDuplicatesPipelineSpark",
    "PathSeqBwaSpark",
    "PathSeqFilterSpark",
    "PathSeqPipelineSpark",
    "ReadsPipelineSpark",
}


# The arrays' BWA fixtures hold a few reads, too few to fill a batch per thread: this holds thousands.
LARGER = (
    "--input /work/fixtures/svbp_reads.bam --reference /work/fixtures/svbp_sv.fasta "
    "--bwa-mem-index-image /work/fixtures/svbp_sv.fasta.img --output /work/out/larger.bam "
    "--single-end-alignment true --use-jdk-deflater true --spark-master local[1]"
)


def spark_arrays(every=False):
    """Every array of a tool whose arguments name a Spark master, which is what a Spark tool has;
    with `every`, every tool's but those the host cannot run on its own."""
    found = []
    for path in sorted(run_array.ARRAYS.glob("*.t2.json")):
        array = json.loads(path.read_text())
        rows = array.get("array", [])
        spark = path.name.split(".")[0].endswith("Spark")
        if rows and (spark or (every and not needs_container(array["tool"]))):
            found.append((array["tool"], array))
    return found


# What only the pinned containers provide: an interpreter, a sourced environment, an htsget server.
CONTAINER_ONLY = ("$past_the_interpreter", "$environment", "$htsget_server")


def needs_container(tool):
    """Whether a tool's rows need something only the pinned containers have."""
    entry = json.loads((run_array.REPO / "tools" / "coverage" / "fixtures.json").read_text())
    entry = entry.get("per_tool", {}).get(tool, {})
    return any(key in entry for key in CONTAINER_ONLY) or "/work/fixtures/gcnv/" in json.dumps(entry)


def sample(rows, count):
    """`count` rows spread over the array, so a sample is not only its first few assignments."""
    if len(rows) <= count:
        return rows
    return [rows[i * len(rows) // count] for i in range(count)]


def digest(path):
    """A file's digest, the wall clock a metrics file opens with taken out."""
    raw = path.read_bytes()
    if raw.startswith(b"## htsjdk.samtools.metrics"):
        raw = run_array.without_start_time(raw.decode("utf-8")).encode()
    return hashlib.sha256(raw).hexdigest()


def tree(directory):
    """Every file under a directory, by relative name, as its digest."""
    return {
        path.relative_to(directory).as_posix(): digest(path)
        for path in sorted(directory.rglob("*"))
        if path.is_file()
    }


def is_bgzf(raw):
    """A BGZF file (BAM, VCF.gz, BCF, tabix): gzip with the `BC` extra field."""
    return raw[:4] == b"\x1f\x8b\x08\x04" and raw[12:14] == b"BC"


def inflated(raw):
    """Every gzip member inflated in turn; bytes after the last member are kept as they are.

    A tool may write text after its BGZF blocks (seen on CI): that tail is content too, so it is
    digested rather than rejected the way `gzip.decompress` rejects it.
    """
    out = []
    while raw[:2] == b"\x1f\x8b":
        member = zlib.decompressobj(31)
        out.append(member.decompress(raw))
        if not member.eof:
            break
        raw = member.unused_data
    else:
        out.append(raw)
    return b"".join(out)


def decompressed(directory, cram_dir=None, label=""):
    """Every file under `directory` rewritten in place as its uncompressed content.

    The bit-identity claim is on content (decided 2026-12-07): the deflater's bytes may differ.
    A CRAM is moved to `cram_dir` for the compare job to decode with the reference's htsjdk.
    Returns the CRAMs kept, by relative name.
    """
    crams = {}
    for path in sorted(p for p in directory.rglob("*") if p.is_file()):
        raw = path.read_bytes()
        if is_bgzf(raw):
            raw = inflated(raw)
        # The magic and a CRAM major version: a text output may start with the word CRAM.
        if raw[:4] == b"CRAM" and raw[4:5] in (b"\x02", b"\x03", b"\x04"):
            # Out of the row's own digest: what is compared is the SAM the reference decodes it to.
            digest = hashlib.sha256(raw).hexdigest()
            if cram_dir is not None:
                kept = Path(cram_dir) / f"{label}{digest[:24]}.cram"
                kept.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(path, kept)
            crams[path.relative_to(directory).as_posix()] = f"{label}{digest[:24]}.cram"
            path.unlink()
            continue
        path.write_bytes(raw)
    return crams


def content_digest(tool, args, code, stdout, stderr, out, cram_dir=None, label=""):
    """One row's answer, uncompressed and through the comparator CI already holds the port to."""
    crams = decompressed(out, cram_dir, label)
    printed = stdout + run_array.stderr_answer(tool, stderr)
    text = run_array.with_stdout(run_array.read_output(out, args), printed)
    files = {
        path.relative_to(out).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in sorted(out.rglob("*")) if path.is_file()
    }
    reference = next(
        (value for name, _, value in (pair.partition("=") for pair in args)
         if name in ("--reference", "-R", "--REFERENCE_SEQUENCE")), None,
    )
    return {
        "exit": code,
        "reference": reference if crams else None,
        "sha256": hashlib.sha256(f"exit {code}\n{text}".encode()).hexdigest(),
        "files": files,
        "cram": crams,
    }


def in_container(binary, tool, cli, threads, work, fixtures, copies=""):
    """One run at the array's own paths. `timeout` is inside, so a hung run frees its container."""
    out = work / "out"
    command = (
        "rm -rf /work/out/* && mkdir -p /work/tmp /work/tmp2 /work/out && "
        f"{copies}timeout 300 /work/port-binary/{binary.name} {tool} {cli}"
    )
    result = subprocess.run(
        [
            "docker", "run", "--rm", "--platform", run_array.PLATFORM,
            "-e", f"RAYON_NUM_THREADS={threads}",
            "-v", f"{fixtures}:/work/fixtures:ro",
            "-v", f"{out}:/work/out",
            "-v", f"{binary.parent}:/work/port-binary:ro",
            "-w", "/work", run_array.IMAGE, command,
        ],
        capture_output=True,
        text=True,
    )
    return result.returncode, result.stdout, tree(out), result.stderr


def on_host(binary, tool, cli, threads, work, fixtures, root=None, copies=""):
    """One run here, with the container's `/work` at `root` (a scratch directory by default)."""
    root = Path(root) if root else work / "host"
    # A corpus unpacked at `<root>/fixtures` is used where it is, so no symlink reaches a path.
    linked = Path(fixtures) != root / "fixtures"
    for name in ("tmp", "tmp2", "out") + (("fixtures",) if linked else ()):
        target = root / name
        if target.is_symlink() or target.is_file():
            target.unlink()
        else:
            shutil.rmtree(target, ignore_errors=True)
    for name in ("tmp", "tmp2", "out"):
        (root / name).mkdir(parents=True)
    if linked:
        (root / "fixtures").symlink_to(fixtures)
    if copies:
        subprocess.run(["sh", "-c", copies.replace("/work/", f"{root}/") + "true"], check=True)
    words = [word.replace("/work/", f"{root}/") for word in shlex.split(cli)]
    try:
        # `subprocess`'s timeout rather than `timeout(1)`, which macOS does not ship.
        result = subprocess.run(
            [str(binary), tool, *words],
            capture_output=True,
            text=True,
            cwd=root,
            env={**os.environ, "RAYON_NUM_THREADS": str(threads)},
            timeout=300,
        )
        code, stdout, stderr = result.returncode, result.stdout, result.stderr
    except subprocess.TimeoutExpired:
        code, stdout, stderr = 124, "", "timed out"
    return code, stdout.replace(str(root), "/work"), tree(root / "out"), stderr


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", required=True)
    parser.add_argument("--threads", type=int, default=4, help="the N compared with one thread")
    parser.add_argument("--rows", type=int, default=4, help="rows of a tool with no parallel path")
    parser.add_argument("--fixtures", help="a corpus already built; else one is built here")
    parser.add_argument("--host", action="store_true")
    parser.add_argument("--tool", action="append", help="only these tools")
    parser.add_argument("--all-tools", action="store_true", help="every tool the host can run, not only Spark's")
    # Digests compared across hosts need `--root /work` on each: a path's length reaches a BAM's
    # header, so its BGZF offsets, its .bai and its .md5, which no rewriting of the text undoes.
    parser.add_argument("--root", help="with --host, the directory that stands for `/work`")
    parser.add_argument("--digests", help="write each row's uncompressed-content digest here (JSON)")
    parser.add_argument("--cram-dir", help="with --digests, where the CRAMs written are kept")
    parser.add_argument("--oracle", action="store_true", help="with --digests, the reference's too")
    options = parser.parse_args(argv)
    binary = Path(options.port).resolve()

    differing = []
    digests = {"port": {}, "oracle": {}}
    total = accepted = 0
    with tempfile.TemporaryDirectory() as scratch:
        work = Path(scratch)
        (work / "out").mkdir()
        if options.fixtures:
            fixtures = Path(options.fixtures).absolute()
        else:
            fixtures = run_array.build_fixtures(work)
        run_array.FIXTURES_DIR = str(fixtures)
        # Not resolved: on macOS `/work` is a synthetic link, and its own spelling is the point.
        root = Path(options.root).absolute() if options.root else work / "host"

        def run(tool, cli, threads, copies=""):
            if options.host:
                return on_host(binary, tool, cli, threads, work, fixtures, root, copies)
            return in_container(binary, tool, cli, threads, work, fixtures, copies)

        def output_dir():
            return root / "out" if options.host else work / "out"

        for tool, array in spark_arrays(options.all_tools):
            if options.tool and tool not in options.tool:
                continue
            rows = array["array"] if tool in PARALLEL else sample(array["array"], options.rows)
            held = array.get("excluded", [])
            positional = run_array.positional_values(tool)
            tagged = run_array.tagged_arguments(tool)
            lists = run_array.list_arguments(tool)
            same = 0
            ran = 0
            for row in rows:
                given = run_array.row_arguments(row, held)
                copies, args = run_array.writable_copies(tool, given)
                cli = " ".join(run_array.as_cli(args, positional, tagged, lists))
                key = f"{tool}/{row['row']}"
                one = run(tool, cli, 1, copies)
                if options.digests:
                    digests["port"][key] = content_digest(
                        tool, given, one[0], one[1], one[3], output_dir(), options.cram_dir, "port-",
                    )
                many = run(tool, cli, options.threads, copies)
                ran += 1
                total += 1
                accepted += 1 if one[0] == 0 else 0
                if options.digests:
                    # The same content the platforms are compared on: GenomicsDB's generated names
                    # and a tar's mtimes go through the comparator, not raw bytes.
                    at_n = content_digest(tool, given, many[0], many[1], many[3], output_dir())
                    at_1 = digests["port"][key]
                    equal = all(at_1[k] == at_n[k] for k in ("exit", "sha256"))
                else:
                    # stderr is the log, with its clock: not compared, as in run_array.
                    equal = one[:3] == many[:3]
                if equal:
                    same += 1
                else:
                    differing.append((tool, row["row"], one, many))
                if options.oracle:
                    code, stdout, stderr = run_array.run_oracle(
                        tool, given, work, positional, tagged, lists, raw=True
                    )
                    digests["oracle"][key] = content_digest(
                        tool, given, code, stdout, stderr, work / "out", options.cram_dir, "oracle-",
                    )
            print(f"{tool}: {same}/{ran} equal at 1 and {options.threads} threads", flush=True)

        if not options.tool or "BwaSpark" in options.tool:
            one = run("BwaSpark", LARGER, 1)
            many = run("BwaSpark", LARGER, options.threads)
            total += 1
            accepted += 1 if one[0] == 0 else 0
            if one[:3] != many[:3]:
                differing.append(("BwaSpark", "larger", one, many))
            print(f"BwaSpark, larger input: exit {one[0]}, equal {one[:3] == many[:3]}", flush=True)

        # What a container wrote belongs to root, and only a container can take it away again.
        if not (options.host and options.fixtures) or options.oracle:
            subprocess.run(
                [
                    "docker", "run", "--rm", "--platform", run_array.PLATFORM,
                    "-v", f"{work}:/scratch", run_array.IMAGE, "rm -rf /scratch/*",
                ],
                capture_output=True,
            )

    if options.digests:
        digests["threads"] = options.threads
        Path(options.digests).write_text(json.dumps(digests, indent=1, sort_keys=True) + "\n")
    print(f"tools rows={total} accepted={accepted} differing={len(differing)}")
    for tool, row, one, many in differing:
        changed = sorted(
            name for name in set(one[2]) | set(many[2]) if one[2].get(name) != many[2].get(name)
        )
        print(f"DIFFERS {tool} row {row}: exit {one[0]} vs {many[0]}, files {changed}")
    return 1 if differing else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
