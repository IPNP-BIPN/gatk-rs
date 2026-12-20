#!/usr/bin/env python3
"""Re-measure, on the machine it runs on, that the reference is unstable where a limit says it is.

For every limit in `tools/reports/limits.json` whose `rules` include a suite comparison rule, each
suite of its tools that declares one of those rules is run twice in the pinned oracle. The two
dumps must differ with the rules taken off (the reference does not reproduce itself there) and
agree with the rules on (nothing outside them moves). A limit that fails either is not proven on
this host. The result is printed per limit with the host's CPU, and written to `--out` as JSON.

CI runs it on a native x86-64 runner, so the proof no longer rests on an emulated container.

    python3 tools/reports/prove_limits.py --out limit-proofs.json
"""

import argparse
import json
import platform
import shutil
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools" / "conformance"))
import compare as comparator  # noqa: E402
import run_suite  # noqa: E402

LIMITS = REPO / "tools" / "reports" / "limits.json"


def host():
    try:
        info = Path("/proc/cpuinfo").read_text()
        cpu = next((l.split(":", 1)[1].strip() for l in info.splitlines() if l.startswith("model name")), "")
    except OSError:
        cpu = ""
    return {"machine": platform.machine(), "cpu": cpu or platform.processor()}


def run_twice(manifest, suite, workdir):
    """Both dumps of every case, each from its own run of the suite."""
    runs = []
    for attempt in (1, 2):
        run_suite.run_suite(manifest, suite, workdir)
        kept = {}
        for case in suite["cases"]:
            dump = run_suite.PENDING_DIR / f"{suite['id']}.{case['dump']}.txt"
            copy = Path(workdir) / f"{suite['id']}.{case['dump']}.{attempt}.txt"
            shutil.copy(dump, copy)
            kept[case["dump"]] = copy
        runs.append(kept)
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
    with tempfile.TemporaryDirectory() as workdir:
        for limit in limits:
            rules = {r for r in limit.get("rules", []) if not r.startswith("run_array:")}
            if not rules or options.limit and limit["id"] not in options.limit:
                continue
            suites = [s for s in manifest["suites"]
                      if set(s.get("tools", [])) & set(limit["tools"])
                      and rules & {r["rule"] for r in s.get("compare", {}).get("rules", [])}]
            verdicts = []
            for suite in suites:
                first, second = run_twice(manifest, suite, workdir)
                bare = dict(suite["compare"], rules=[r for r in suite["compare"].get("rules", []) if r["rule"] not in rules])
                for dump in first:
                    unstable = not comparator.compare_case(str(second[dump]), str(first[dump]), bare)[0]
                    masked_equal = comparator.compare_case(str(second[dump]), str(first[dump]), suite["compare"])[0]
                    verdicts.append({"suite": suite["id"], "dump": dump,
                                     "differs_without_rules": unstable, "equal_with_rules": masked_equal})
            # Some case must show the instability; every case must agree once the rules mask it.
            proven = any(v["differs_without_rules"] for v in verdicts) and all(v["equal_with_rules"] for v in verdicts)
            failed += not proven
            report["limits"][limit["id"]] = {"proven": proven, "cases": verdicts}
            print(f"{'proven    ' if proven else 'NOT PROVEN'} {limit['id']} on {report['host']}: {verdicts}")
    if options.out:
        Path(options.out).write_text(json.dumps(report, indent=1) + "\n")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
