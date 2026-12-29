#!/usr/bin/env python3
"""Re-measure, on the machine it runs on, that the reference is unstable where a limit says it is.

For every limit in `tools/reports/limits.json` whose `rules` include a suite comparison rule, each
suite of its tools that declares one of those rules is run twice in the pinned oracle; for one whose
rules include a mask of the covering arrays (`run_array:<rule>`), each of its `witness` rows is. The
two answers must agree with every rule on (nothing outside them moves), and for each rule some two
must differ with that rule alone taken off (the reference does not reproduce itself there). A limit
that fails either is not proven on this host. A decision keeps a rule the reference may reproduce, and
is measured only on the witnesses it names. The result is printed per limit with the host's CPU, and
written to `--out` as JSON.

Identity hashes are not redrawn in every run: HotSpot seeds each thread's generator the same way in
every JVM, so two runs on one quiet machine can draw the same ones, however often they are repeated.
A limit or a witness that rests on them names a `java_options` pair, the JVM options of each run; its
second run gives every object one hash (`-XX:hashCode=2`), and what moves is what identity hashes decide.

CI runs it on a native x86-64 runner, so the proof no longer rests on an emulated container.

    python3 tools/reports/prove_limits.py --gatk gatk-src --out limit-proofs.json
"""

import argparse
import json
import platform
import shutil
import subprocess
import sys
import tempfile
import time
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
        time.sleep(1)  # A date in seconds moves between any two runs.
        run_suite.run_suite(manifest, dict(suite, java_tool_options=options), workdir)
        kept = {}
        for case in suite["cases"]:
            dump = run_suite.PENDING_DIR / f"{suite['id']}.{case['dump']}.txt"
            copy = Path(workdir) / f"{suite['id']}.{case['dump']}.{attempt}.txt"
            shutil.copy(dump, copy)
            kept[case["dump"]] = copy
        runs.append(kept)
    return runs


def witness_twice(witness, rules, fixtures, workdir, gatk):
    """One witness of the reference run twice: per run, what is compared, what is compared with each
    of `rules` left out, and the masks it went through.

    A limit on a covering-array mask (`run_array:<rule>`) names `witness` rows, each `{"tool",
    "row"}` of the tool's t=2 array, with the arguments of `"set"` in place of the row's, or `{"tool", "test"}`, the id of a replayed invocation of GATK's
    own tests (tools/coverage/test_resources/gatk.json), and optionally `"cpus": [a, b]`,
    `"java_options": [a, b]` or `"env": [a, b]`, the CPUs each run gets, its JVM options or one
    `NAME=value` of its environment, for an instability that moves from host to host rather than
    from run to run. Both runs must end with `"exit"`, 0 unless the witness is a refusal: one that
    never got as far as what it is there to show proves nothing. `"by_cpu"` records the text each CPU
    vendor's runs hold, for an answer no setting moves on one CPU. `"within"` keeps, of a zip, the
    members whose names end so: those outside may move for the same cause, and no rule masks them.
    """
    sys.path.insert(0, str(REPO / "tools" / "coverage"))
    import run_array
    import test_resources

    tool, real_run, real_clear = witness["tool"], subprocess.run, run_array.clear

    def read(answer):
        text = run_array.outcome(*answer, keep_output)
        if "within" not in witness:
            return text
        kept = [member for member in text.split(" [") if member.split(": ", 1)[0].endswith(witness["within"])]
        assert kept, f"no member of {tool}'s answer ends with {witness['within']}"
        return " [".join(kept)

    if "test" in witness:
        if not gatk:
            raise SystemExit(f"{witness['test']} is a witness: --gatk names the pinned checkout with its inputs")
        steps = test_resources.steps_by_test()
        invocation = next(i for tests in steps.values() for i in tests if i["id"] == witness["test"] and i["tool"] == tool)
        missing = test_resources.not_fetched(gatk, test_resources.resources([invocation]))
        if missing:
            raise SystemExit("not fetched, see `test_resources.py lfs-include`:\n  " + "\n  ".join(missing))
        if invocation.get("image") == "gomp":
            run_array.build_image(run_array.NAMED_IMAGES["gomp"], "oracle-gomp")
        run_array.FIXTURES_DIR = str(gatk)
        run_array.MOUNTS = ["-v", f"{test_resources.INPUTS}:{test_resources.INPUTS_MOUNT}:ro"]
        keep_output = False

        def run():
            return test_resources.run_reference(invocation, workdir, steps)
    else:
        run_array.FIXTURES_DIR, run_array.MOUNTS = str(fixtures), []
        array = json.loads(run_array.array_file(tool, 2).read_text())
        row = next(r for r in array["array"] if r["row"] == witness["row"])
        changed = witness.get("set", {})
        args = [arg for arg in run_array.row_arguments(row, array.get("excluded", [])) if arg.split("=")[0] not in changed]
        args += [f"{name}={value}" for name, value in changed.items()]
        keep_output = run_array.output_on_failure(tool)
        # What measure.py prepares before such a tool's rows, once per corpus.
        if run_array.past_the_interpreter(tool) == "python" and not (fixtures / ".scorers").exists():
            run_array.train_scorers(fixtures)
            (fixtures / ".scorers").touch()
        if run_array.uses_gcnv(tool) and not (fixtures / ".gcnv").exists():
            run_array.build_gcnv(fixtures)
            (fixtures / ".gcnv").touch()

        def run():
            return run_array.run_oracle(tool, args, workdir, run_array.positional_values(tool),
                                        run_array.tagged_arguments(tool), run_array.list_arguments(tool))
    runs = []
    for cpus, options, env in zip(witness.get("cpus", [None, None]), witness.get("java_options", ["", ""]),
                                  witness.get("env", ["", ""])):
        seen = {}

        def spy(command, **kwargs):
            asked = tuple(command)
            if cpus is not None and command[:2] == ["docker", "run"]:
                command = command[:2] + ["--cpus", str(cpus)] + command[2:]
            if options and command[:2] == ["docker", "run"]:
                command = command[:2] + ["-e", f"JAVA_TOOL_OPTIONS={options}"] + command[2:]
            if env and command[:2] == ["docker", "run"]:
                command = command[:2] + ["-e", env] + command[2:]
            seen[asked] = real_run(command, **kwargs)
            return seen[asked]

        run_array.subprocess.run = spy
        run_array.FIRED.clear()
        time.sleep(1)  # A date in seconds moves between any two runs.
        try:
            answer = run()
            compared = read(answer)
            fired = set(run_array.FIRED)
            # The same run read again, not run again, with one rule left out.
            run_array.subprocess.run, run_array.clear = lambda command, **_: seen[tuple(command)], lambda _: None
            without = {}
            for rule in rules:
                run_array.OFF = rule
                if rule == "reference-held-still":
                    # What it changes is the run, not the reading: GATK as it is, run again.
                    run_array.subprocess.run, run_array.clear = spy, real_clear
                without[rule] = read(run())
        finally:
            run_array.subprocess.run, run_array.clear, run_array.OFF = real_run, real_clear, None
        runs.append({"exit": answer[0], "compared": compared, "without": without, "fired": fired})
    return runs


def both_as_recorded(witness, cpu, first, second, rule):
    """Whether both runs hold, with `rule` left out, what `"by_cpu"` records for this CPU's vendor and
    not what it records for another: the reference that moves from CPU to CPU and from no run to the
    next. Each vendor's answer is measured again wherever the proof runs on it."""
    recorded = witness.get("by_cpu", {})
    here = {text for vendor, text in recorded.items() if vendor.lower() in cpu.lower()}
    others = set(recorded.values()) - here
    texts = [run["without"][rule] for run in (first, second)]
    return len(here) == 1 and bool(others) and all(
        text in answer for text in here for answer in texts) and not any(
        text in answer for text in others for answer in texts)


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out")
    parser.add_argument("--limit", action="append", help="only this limit (default: every one with a rule)")
    parser.add_argument("--gatk", type=Path, help="the pinned GATK checkout, for a witness that is one of its tests")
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
            masks = sorted(r.split("run_array:", 1)[1] for r in limit.get("rules", []) if r.startswith("run_array:"))
            # A decision keeps a rule the reference may well reproduce; its witness, if any, is measured.
            if not masks or options.limit and limit["id"] not in options.limit:
                continue
            if limit.get("decision") and not limit.get("witness"):
                continue
            if fixtures is None:
                sys.path.insert(0, str(REPO / "tools" / "coverage"))
                import run_array

                fixtures = run_array.build_fixtures(Path(workdir) / "array")
            verdicts = []
            for witness in limit.get("witness", []):
                # Two runs can still answer alike: a witness gets WITNESS_TRIES pairs.
                for _ in range(WITNESS_TRIES):
                    first, second = witness_twice(witness, masks, fixtures, Path(workdir) / "array",
                                                  options.gatk and options.gatk.resolve())
                    exits = [first["exit"], second["exit"]]
                    ended = exits == [witness.get("exit", 0)] * 2
                    equal = first["compared"] == second["compared"]
                    # Left out alone, the rule is all that stands between two runs and one answer.
                    proves = [rule for rule in masks if ended and equal and rule in first["fired"] | second["fired"]
                              and (first["without"][rule] != second["without"][rule]
                                   or both_as_recorded(witness, report["host"]["cpu"], first, second, rule))]
                    if proves or not equal or not ended:
                        break
                verdict = {**witness, "exits": exits, "equal_as_compared": equal, "proves": proves,
                           "fired": sorted(first["fired"] & second["fired"])}
                if not equal or not ended:
                    verdict["compared"] = [first["compared"][:4000], second["compared"][:4000]]
                verdicts.append(verdict)
            unproven = sorted(set(masks) - {rule for v in verdicts for rule in v["proves"]})
            # Every rule has its witness, and every witness proves one.
            proven = not unproven and all(v["proves"] for v in verdicts)
            failed += not proven
            report["limits"][limit["id"]] = {"proven": proven, "unproven": unproven, "witnesses": verdicts}
            print(f"{'proven    ' if proven else 'NOT PROVEN'} {limit['id']} on {report['host']}"
                  f"{', no witness for ' + ', '.join(unproven) if unproven else ''}: {verdicts}", flush=True)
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
                    declared = suite["compare"].get("rules", [])
                    for dump in first:
                        proves = [rule for rule in sorted(rules & {r["rule"] for r in declared})
                                  if not comparator.compare_case(str(second[dump]), str(first[dump]), dict(
                                      suite["compare"], rules=[r for r in declared if r["rule"] != rule]))[0]]
                        masked_equal = comparator.compare_case(str(second[dump]), str(first[dump]), suite["compare"])[0]
                        verdicts.append({"suite": suite["id"], "dump": dump, "proves": proves, "equal_with_rules": masked_equal})
                unproven = sorted(rules - {rule for v in verdicts for rule in v["proves"]})
                if not unproven or not all(v["equal_with_rules"] for v in verdicts):
                    break
            # Some case must differ without each rule; every case must agree once the rules mask it.
            proven = not unproven and all(v["equal_with_rules"] for v in verdicts)
            failed += not proven
            said = report["limits"].setdefault(limit["id"], {"proven": True})
            said.update(proven=said["proven"] and proven, unproven=said.get("unproven", []) + unproven, cases=verdicts)
            print(f"{'proven    ' if proven else 'NOT PROVEN'} {limit['id']} on {report['host']}"
                  f"{', no case for ' + ', '.join(unproven) if unproven else ''}: {verdicts}", flush=True)
    finally:
        shutil.rmtree(workdir, ignore_errors=True)
    if options.out:
        Path(options.out).write_text(json.dumps(report, indent=1) + "\n")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
