#!/usr/bin/env python3
"""Whether every platform's run wrote the same uncompressed content as every other, and as GATK.

Each platform job of `.github/workflows/platforms.yml` runs `thread_independence.py --all-tools
--digests` and uploads `<platform>/digests.json` (and the CRAMs it kept, and `host.json`). One x86
job also runs the reference on the same rows (`--oracle`). This reads them all and, per row,
compares the digest of the decompressed content: BGZF inflated, CRAM decoded to SAM by the
reference's htsjdk (`DecodeCram.java`, in the pinned container), text as is, through the same
comparator, and the same named limits, as the covering arrays (decided 2026-12-07).

    python3 tools/coverage/bit_identity.py --runs DIR [--fixtures DIR] [--report FILE] [--run-url URL]

`--report` writes `tools/reports/bit_identity.json`, which `tools/reports/generate.py` renders as
VALIDATION.md's `bit-identical` column. Exit 1 if any row differs between platforms, or differs
from the reference without being listed, with its reason, in `bit_identity_known.json` (a ratchet:
a listed row that now matches is printed, to be removed).
"""

import argparse
import hashlib
import json
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import run_array  # noqa: E402


def decode_crams(runs, fixtures):
    """sha256 of the SAM each kept CRAM decodes to, by kept name, through the pinned htsjdk."""
    kept = sorted(runs.glob("*/cram/*.cram"))
    if not kept:
        return {}
    with tempfile.TemporaryDirectory() as scratch:
        work = Path(scratch)
        for path in kept:
            (work / path.name).write_bytes(path.read_bytes())
        names = " ".join(f"/work/cram/{path.name}" for path in kept)
        command = (
            'cp /harness/DecodeCram.java /tmp && javac -cp "$ORACLE_CP" -d /tmp /tmp/DecodeCram.java && '
            f'java -cp "/tmp:$ORACLE_CP" DecodeCram /work/fixtures/reference.fasta {names} && chmod -R a+rwX /work/cram'
        )
        subprocess.run(
            [
                "docker", "run", "--rm", "--platform", run_array.PLATFORM,
                "-v", f"{run_array.REPO}/tools/coverage:/harness:ro",
                "-v", f"{fixtures}:/work/fixtures:ro", "-v", f"{work}:/work/cram",
                run_array.IMAGE, command,
            ],
            check=True,
        )
        return {
            path.name: hashlib.sha256((work / f"{path.name}.sam").read_bytes()).hexdigest()
            for path in kept
        }


def effective(entry, crams):
    """A row's digest with its CRAMs replaced by what they decode to."""
    decoded = tuple(sorted((name, crams.get(kept, f"undecoded {kept}")) for name, kept in entry["cram"].items()))
    return entry["sha256"], decoded


def compare(runs, crams):
    """Per row: the platforms' digests, and the reference's where a run measured it."""
    platforms, oracle, hosts = {}, {}, {}
    for path in sorted(runs.glob("*/digests.json")):
        label = path.parent.name
        data = json.loads(path.read_text())
        platforms[label] = {key: effective(entry, crams) for key, entry in data["port"].items()}
        oracle.update({key: effective(entry, crams) for key, entry in data["oracle"].items()})
        host = path.parent / "host.json"
        hosts[label] = json.loads(host.read_text()) if host.exists() else {}
    rows = sorted(set().union(*(set(p) for p in platforms.values()))) if platforms else []
    tools = defaultdict(lambda: {"rows": 0, "across": 0, "oracle": 0, "differs": []})
    for key in rows:
        tool = key.rsplit("/", 1)[0]
        seen = {label: digests.get(key) for label, digests in platforms.items()}
        values = set(seen.values())
        record = tools[tool]
        record["rows"] += 1
        same = len(values) == 1 and None not in values
        record["across"] += same
        reference = oracle.get(key)
        matches = same and reference is not None and reference in values
        record["oracle"] += matches
        if not matches:
            groups = defaultdict(list)
            for label, value in seen.items():
                groups[value[0][:12] if value else "missing"].append(label)
            if reference is not None:
                groups[reference[0][:12]].append("oracle")
            record["differs"].append({"row": key.rsplit("/", 1)[1], "groups": dict(groups)})
    return hosts, dict(sorted(tools.items()))


def java_math(runs):
    """Per function, the hosts grouped by the bits their JVM's Math printed (JavaMathProbe.java).

    Not part of the gate: it measures the reference, whose x86 and arm64 Math may differ, and so
    names which side the port follows (the x86 oracle, decided 2026-12-08).
    """
    probes = {}
    for path in sorted(runs.glob("*/java_math*.json")):
        which = {"java_math.oracle.json": " (reference JVM)", "java_math.broad.json": " (Broad image JVM)"}
        label = path.parent.name + which.get(path.name, "")
        probes[label] = json.loads(path.read_text())
    functions = sorted({k for probe in probes.values() for k, v in probe.items() if isinstance(v, dict)})
    table = {}
    for function in functions:
        groups = defaultdict(list)
        for label, probe in probes.items():
            entry = probe.get(function)
            if entry:
                groups[entry["sha256"][:12]].append(f"{label} ({entry['math_ne_strict']} != StrictMath)")
        table[function] = dict(groups)
    return {label: probe.get("java", "?") for label, probe in probes.items()}, table


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--runs", required=True, help="one directory per platform job")
    parser.add_argument("--fixtures", help="the corpus, to decode CRAMs against its reference")
    parser.add_argument("--report", help="write the per-tool summary here")
    parser.add_argument("--run-url", default="")
    options = parser.parse_args(argv)
    runs = Path(options.runs)
    crams = decode_crams(runs, Path(options.fixtures).resolve()) if options.fixtures else {}
    hosts, tools = compare(runs, crams)
    rows = sum(t["rows"] for t in tools.values())
    across = sum(t["across"] for t in tools.values())
    to_oracle = sum(t["oracle"] for t in tools.values())
    # A refusal's row is its exit code alone: count the rows that carry content.
    first = json.loads(next(iter(sorted(runs.glob("*/digests.json")))).read_text())["port"]
    with_output = sum(1 for entry in first.values() if entry["files"] or entry["cram"])
    known = json.loads((Path(__file__).parent / "bit_identity_known.json").read_text())["rows"]
    differing = {f"{tool}/{d['row']}" for tool, record in tools.items() for d in record["differs"]}
    unlisted = sorted(differing - set(known))
    stale = sorted(set(known) - differing)
    for label, host in hosts.items():
        print(f"{label}: {host.get('class', '?')} {host.get('model', '?')}")
    for tool, record in tools.items():
        if record["differs"]:
            print(f"{tool}: {record['across']}/{record['rows']} equal across platforms, "
                  f"{record['oracle']}/{record['rows']} also equal to the reference")
            for differ in record["differs"]:
                print(f"  row {differ['row']}: {differ['groups']}")
    print(f"rows={rows} platforms={len(hosts)} equal_across={across} equal_to_reference={to_oracle} "
          f"with_output={with_output} (the rest are refusals: an exit code and no file)")
    print(f"differing from the reference: {len(differing)}, listed {len(differing) - len(unlisted)}, "
          f"not listed {len(unlisted)}: {unlisted}")
    if stale:
        print(f"listed in bit_identity_known.json but now equal to the reference (remove them): {stale}")
    reference_host = sorted(p.parent.name for p in runs.glob("*/digests.json") if json.loads(p.read_text())["oracle"])
    placed = [label + " (" + hosts[label].get("class", "?") + ")" for label in reference_host]
    print("reference ran on: " + ", ".join(placed))
    jvms, math_table = java_math(runs)
    for function, groups in math_table.items():
        print(f"java Math.{function}: {len(groups)} distinct output(s)")
        for digest, labels in groups.items():
            print(f"  {digest}: {'; '.join(labels)}")
    if options.report:
        report = {
            "$why": "Written by tools/coverage/bit_identity.py from one run of .github/workflows/platforms.yml; "
                    "rendered by tools/reports/generate.py as VALIDATION.md's bit-identical column.",
            "run": options.run_url,
            "platforms": hosts,
            "reference_host": reference_host,
            "rows_with_output": with_output,
            "known_differences": len(differing) - len(unlisted),
            "java_math": {"jvms": jvms, "functions": math_table},
            "tools": {tool: {k: v for k, v in record.items() if k != "differs"} for tool, record in tools.items()},
        }
        Path(options.report).write_text(json.dumps(report, indent=1, sort_keys=True) + "\n")
    return 0 if rows and across == rows and not unlisted else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
