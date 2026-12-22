#!/usr/bin/env python3
"""Hold a coverage run to the committed tools/coverage/measured.json.

usage: compare_measured.py COMMITTED CANDIDATE [--corpus-dir DIR]
       compare_measured.py --self-test

A tool whose row count, matched count or share went DOWN fails the step: the tool, the old and new
counts, and the first rows where the port answered differently from the reference (read from the
run's corpus). So does a tool whose reference accepted some rows and now accepts none: every row
still matches, and only refusals are compared (DepthOfCoverage went from 6 to 0 at share 1.000).
So does a tool whose accepted rows gave several outputs and now all give one: ApplyBQSR's array lost
its files, and its 20 rows, `--version` each, matched at share 1.000.
A tool that went UP passes, with "re-freeze measured.json" so the gain is committed:
a committed number lower than what CI measures is a claim nothing checks, which is how a stale
`matched` survived on main. Only the t=2 `tools` section is compared, the one this job writes.
"""
import json
import sys
import tempfile
from pathlib import Path

FIELDS = ("rows", "matched", "share")


def differing_rows(corpus, limit=3):
    """The first `limit` rows of a run_array corpus whose port answer is not the reference's."""
    if corpus is None or not corpus.exists():
        return []
    by_row = {}
    for line in corpus.read_text().split("\n"):
        kind, _, rest = line.partition("\t")
        row, _, value = rest.partition("\t")
        if kind in ("arguments", "reference", "port"):
            by_row.setdefault(row, {})[kind] = value
    out = []
    for row, record in by_row.items():
        if "port" in record and record["port"] != record.get("reference"):
            out.append((row, record))
            if len(out) == limit:
                break
    return out


def compare(committed, candidate, corpus_dir=None):
    """(failures, gains): lines to print. A drop is a failure, a rise is a gain."""
    old_tools = committed.get("tools", {})
    new_tools = candidate.get("tools", {})
    failures, gains = [], []
    for tool, old in sorted(old_tools.items()):
        new = new_tools.get(tool)
        if new is None:
            failures.append(f"{tool}: measured before, not measured by this run")
            continue
        old_values = tuple(old.get(field, 0) for field in FIELDS)
        new_values = tuple(new.get(field, 0) for field in FIELDS)
        if old.get("accepted") and not new.get("accepted"):
            failures.append(f"{tool}: accepted {old['accepted']} -> 0: the reference refuses every row, see its fixtures")
        if old.get("distinct_outputs", 0) > 1 == new.get("distinct_outputs"):
            failures.append(f"{tool}: distinct outputs {old['distinct_outputs']} -> 1: every accepted row is the same run, see its array")
        counts = (
            f"rows {old.get('rows')} -> {new.get('rows')}, "
            f"matched {old.get('matched')} -> {new.get('matched')}, "
            f"share {old.get('share')} -> {new.get('share')}"
        )
        if any(n < o for o, n in zip(old_values, new_values)):
            failures.append(f"{tool}: {counts}")
            corpus = Path(corpus_dir) / f"{tool}.t{new.get('t', 2)}.txt" if corpus_dir else None
            for row, record in differing_rows(corpus):
                failures.append(f"  row {row}: {record.get('arguments', '')[:300]}")
                failures.append(f"    reference: {record.get('reference', '')[:300]}")
                failures.append(f"    port:      {record.get('port', '')[:300]}")
        elif new_values != old_values:
            gains.append(f"{tool}: {counts}")
    for tool in sorted(set(new_tools) - set(old_tools)):
        gains.append(f"{tool}: newly measured, matched {new_tools[tool].get('matched')}/{new_tools[tool].get('rows')}")
    return failures, gains


def self_test():
    committed = {"tools": {
        "A": {"rows": 4, "matched": 4, "share": 1.0, "t": 2},
        "B": {"rows": 4, "matched": 2, "share": 0.5, "t": 2},
        "C": {"rows": 4, "matched": 4, "share": 1.0, "t": 2},
        "E": {"rows": 4, "accepted": 3, "matched": 4, "share": 1.0, "t": 2},
        "F": {"rows": 4, "distinct_outputs": 3, "matched": 4, "share": 1.0, "t": 2},
    }}
    candidate = {"tools": {
        "A": {"rows": 4, "matched": 3, "share": 0.75, "t": 2},
        "B": {"rows": 4, "matched": 3, "share": 0.75, "t": 2},
        "D": {"rows": 1, "matched": 1, "share": 1.0, "t": 2},
        "E": {"rows": 4, "accepted": 0, "matched": 4, "share": 1.0, "t": 2},
        "F": {"rows": 4, "distinct_outputs": 1, "matched": 4, "share": 1.0, "t": 2},
    }}
    with tempfile.TemporaryDirectory() as tmp:
        Path(tmp, "A.t2.txt").write_text(
            "# A covering array, t=2\n"
            "arguments\t0\t--x 1\nreference\t0\tsame\nport\t0\tsame\n"
            "arguments\t1\t--x 2\nreference\t1\tgatk\nport\t1\tport\n"
        )
        failures, gains = compare(committed, candidate, tmp)
    assert failures[0].startswith("A: rows 4 -> 4, matched 4 -> 3"), failures
    assert failures[1] == "  row 1: --x 2", failures
    assert any(line.startswith("C: measured before") for line in failures), failures
    assert failures[-2].startswith("E: accepted 3 -> 0"), failures
    assert failures[-1].startswith("F: distinct outputs 3 -> 1"), failures
    assert gains == ["B: rows 4 -> 4, matched 2 -> 3, share 0.5 -> 0.75",
                     "D: newly measured, matched 1/1"], gains
    print("self-test ok")
    return 0


def main(argv):
    if argv == ["--self-test"]:
        return self_test()
    corpus_dir = None
    if "--corpus-dir" in argv:
        at = argv.index("--corpus-dir")
        corpus_dir = argv[at + 1]
        argv = argv[:at] + argv[at + 2:]
    committed_path, candidate_path = argv
    failures, gains = compare(
        json.loads(Path(committed_path).read_text()),
        json.loads(Path(candidate_path).read_text()),
        corpus_dir,
    )
    for line in gains:
        print(f"gain: {line}")
    if gains:
        print("re-freeze measured.json: this run measured more than the committed file says")
    if failures:
        print("Coverage dropped against the committed measured.json:")
        for line in failures:
            print(line)
        return 1
    print("no tool measured lower than the committed measured.json")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
