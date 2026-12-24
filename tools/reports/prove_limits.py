#!/usr/bin/env python3
"""Re-measure, on the machine it runs on, that the reference is unstable where a limit says it is.

For every limit in `tools/reports/limits.json` whose `rules` include a suite comparison rule, each
suite of its tools that declares one of those rules is run twice in the pinned oracle. The two
dumps must differ with the rules taken off (the reference does not reproduce itself there) and
agree with the rules on (nothing outside them moves). A limit that fails either is not proven on
this host. The result is printed per limit with the host's CPU, and written to `--out` as JSON.

Identity hashes are not redrawn in every run: HotSpot seeds each thread's generator the same way in
every JVM, so two runs on one quiet machine can draw the same ones, however often they are repeated.
A limit or a witness that rests on them names a `java_options` pair, the JVM options of each run; its
second run takes the JVM's other generator, and what moves is what identity hashes decide.

CI runs it on a native x86-64 runner, so the proof no longer rests on an emulated container.

    python3 tools/reports/prove_limits.py --out limit-proofs.json
"""

import argparse
import hashlib
import json
import platform
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools" / "conformance"))
import compare as comparator  # noqa: E402
import run_suite  # noqa: E402

LIMITS = REPO / "tools" / "reports" / "limits.json"
WITNESS_TRIES = 8


def host():
    try:
        info = Path("/proc/cpuinfo").read_text()
        cpu = next((l.split(":", 1)[1].strip() for l in info.splitlines() if l.startswith("model name")), "")
    except OSError:
        cpu = ""
    return {"machine": platform.machine(), "cpu": cpu or platform.processor()}


def run_twice(manifest, suite, workdir, java_options):
    """Both dumps of every case, each from its own run of the suite, under its own JVM options."""
    runs = []
    for attempt, options in enumerate(java_options, 1):
        run_suite.run_suite(manifest, dict(suite, java_tool_options=options), workdir)
        kept = {}
        for case in suite["cases"]:
            dump = run_suite.PENDING_DIR / f"{suite['id']}.{case['dump']}.txt"
            copy = Path(workdir) / f"{suite['id']}.{case['dump']}.{attempt}.txt"
            shutil.copy(dump, copy)
            kept[case["dump"]] = copy
        runs.append(kept)
    return runs


def witness_twice(witness, fixtures, workdir):
    """One covering-array row of the reference run twice: what it wrote as written, and as compared.

    A limit on a covering-array mask (`run_array:<rule>`) names `witness` rows, each
    `{"tool", "row"}` of the tool's t=2 array and optionally `"cpus": [a, b]`, `"java_options":
    [a, b]` or `"env": [a, b]`, the CPUs each run gets, its JVM options or one `NAME=value` of its
    environment, for an instability that moves from host to host rather than from run to run.
    """
    sys.path.insert(0, str(REPO / "tools" / "coverage"))
    import run_array

    run_array.FIXTURES_DIR = str(fixtures)
    array = json.loads(run_array.array_file(witness["tool"], 2).read_text())
    row = next(r for r in array["array"] if r["row"] == witness["row"])
    args = run_array.row_arguments(row, array.get("excluded", []))
    tool, real_run = witness["tool"], subprocess.run
    # What measure.py prepares before such a tool's rows, once per corpus.
    if run_array.past_the_interpreter(tool) == "python" and not (fixtures / ".scorers").exists():
        run_array.train_scorers(fixtures)
        (fixtures / ".scorers").touch()
    if run_array.uses_gcnv(tool) and not (fixtures / ".gcnv").exists():
        run_array.build_gcnv(fixtures)
        (fixtures / ".gcnv").touch()
    runs = []
    for cpus, options, env in zip(witness.get("cpus", [None, None]), witness.get("java_options", ["", ""]),
                                  witness.get("env", ["", ""])):
        seen = {}

        def spy(command, **kwargs):
            if cpus is not None and command[:2] == ["docker", "run"]:
                command = command[:2] + ["--cpus", str(cpus)] + command[2:]
            if options and command[:2] == ["docker", "run"]:
                command = command[:2] + ["-e", f"JAVA_TOOL_OPTIONS={options}"] + command[2:]
            if env and command[:2] == ["docker", "run"]:
                command = command[:2] + ["-e", env] + command[2:]
            seen["result"] = real_run(command, **kwargs)
            return seen["result"]

        run_array.subprocess.run = spy
        run_array.FIRED.clear()
        try:
            compared = run_array.run_oracle(tool, args, workdir, run_array.positional_values(tool),
                                            run_array.tagged_arguments(tool), run_array.list_arguments(tool))
        finally:
            run_array.subprocess.run = real_run
        out = workdir / "out"
        written = {p.relative_to(out).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
                   for p in sorted(out.rglob("*")) if p.is_file()}
        lines = (seen["result"].stderr or seen["result"].stdout).split("\n")
        # The refusal's line before first_error's masks: the same choice, nothing taken off.
        error = next((l for l in lines if "A USER ERROR" in l), None) or next(
            (l for l in lines if "Exception" in l or l.startswith("ERROR")), "")
        # What the array compares for the row: its output, or its refusal (run_array.run_rows).
        runs.append({"written": written, "error": error.strip(),
                     "compared": run_array.outcome(*compared, run_array.output_on_failure(tool)),
                     "fired": sorted(run_array.FIRED)})
    return runs


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out")
    parser.add_argument("--limit", action="append", help="only this limit (default: every suite-rule limit)")
    options = parser.parse_args(argv)
    manifest = comparator.load_manifest(None)
    limits = json.loads(LIMITS.read_text())["limits"]
    report = {"host": host(), "limits": {}}
    failed = 0
    # Not a TemporaryDirectory: the fixtures the container wrote are root's, and on Python 3.14
    # its cleanup raises on them (#1809); removed with ignore_errors in the `finally` below.
    workdir = tempfile.mkdtemp(prefix="gatk-limits-")
    try:
        fixtures = None
        for limit in limits:
            if not limit.get("witness") or options.limit and limit["id"] not in options.limit:
                continue
            if fixtures is None:
                sys.path.insert(0, str(REPO / "tools" / "coverage"))
                import run_array

                fixtures = run_array.build_fixtures(Path(workdir) / "array")
            masks = {r.split("run_array:", 1)[1] for r in limit.get("rules", []) if "run_array:" in r}
            verdicts = []
            for witness in limit["witness"]:
                # Two runs can still answer alike: a witness gets WITNESS_TRIES pairs.
                for _ in range(WITNESS_TRIES):
                    first, second = witness_twice(witness, fixtures, Path(workdir) / "array")
                    if (first["written"], first["error"]) != (second["written"], second["error"]):
                        break
                verdict = {**witness,
                           "differs_as_written": (first["written"], first["error"]) != (second["written"], second["error"]),
                           "equal_as_compared": first["compared"] == second["compared"],
                           "fired": sorted(set(first["fired"]) & set(second["fired"]))}
                if not verdict["equal_as_compared"]:
                    verdict["compared"] = [first["compared"], second["compared"]]
                verdicts.append(verdict)
            # Each witness shows its own instability; together they fire every mask the limit names.
            fired = set().union(*(v["fired"] for v in verdicts))
            proven = masks <= fired and all(v["differs_as_written"] and v["equal_as_compared"] for v in verdicts)
            failed += not proven
            report["limits"][limit["id"]] = {"proven": proven, "witnesses": verdicts}
            print(f"{'proven    ' if proven else 'NOT PROVEN'} {limit['id']} on {report['host']}: {verdicts}")
        for limit in limits:
            # A sibling port's masks (`picard-rs:run_array:<rule>`) are proven in its own CI.
            rules = {r for r in limit.get("rules", []) if "run_array:" not in r}
            if not rules or options.limit and limit["id"] not in options.limit:
                continue
            suites = [s for s in manifest["suites"]
                      if set(s.get("tools", [])) & set(limit["tools"])
                      and rules & {r["rule"] for r in s.get("compare", {}).get("rules", [])}]
            verdicts = []
            # Two runs can still answer alike: a suite gets WITNESS_TRIES pairs to show the instability.
            for _ in range(WITNESS_TRIES):
                verdicts = []
                for suite in suites:
                    first, second = run_twice(manifest, suite, workdir, limit.get("java_options", ["", ""]))
                    bare = dict(suite["compare"], rules=[r for r in suite["compare"].get("rules", []) if r["rule"] not in rules])
                    for dump in first:
                        unstable = not comparator.compare_case(str(second[dump]), str(first[dump]), bare)[0]
                        masked_equal = comparator.compare_case(str(second[dump]), str(first[dump]), suite["compare"])[0]
                        verdicts.append({"suite": suite["id"], "dump": dump,
                                         "differs_without_rules": unstable, "equal_with_rules": masked_equal})
                if any(v["differs_without_rules"] for v in verdicts) or not all(v["equal_with_rules"] for v in verdicts):
                    break
            # Some case must show the instability; every case must agree once the rules mask it.
            proven = any(v["differs_without_rules"] for v in verdicts) and all(v["equal_with_rules"] for v in verdicts)
            failed += not proven
            report["limits"][limit["id"]] = {"proven": proven, "cases": verdicts}
            print(f"{'proven    ' if proven else 'NOT PROVEN'} {limit['id']} on {report['host']}: {verdicts}")
    finally:
        shutil.rmtree(workdir, ignore_errors=True)
    if options.out:
        Path(options.out).write_text(json.dumps(report, indent=1) + "\n")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
