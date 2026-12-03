#!/usr/bin/env python3
"""What the corpora witnessed of each argument, and the verdict each definition earns.

A covering array's corpus (`run_array.py --corpus`, or CI's `candidate-coverage` and
`coverage-t3-*` artefacts, read zipped as they come) holds every row's arguments, the reference's
outcome and the port's. For each tool, argument and value this counts the rows that carry it, the
rows among them the reference accepted, and the rows the port matched; a value only ever seen
inside a refusal is flagged, since a refusal is compared on its first line alone and says nothing
of what the value does to an output. `<unset>` is the array's word for "not on the command line"
and is not a value given.

A covering array varies every argument in every row, so a row that differs cannot be pinned on one
of them, and a row that matches proves no argument had an effect. The one-argument-at-a-time sweep
(`oat.py`) can, and its fragment gives each definition one verdict:

* `verified with effect`: every row of the committed sweep for it ran and matched, and the
  reference's answer differed from the row it is measured against;
* `verified`: every row ran and matched, and no effect was witnessed on this corpus;
* `matched only inside refusals`: every row ran and matched, and the reference refused them all;
* `mismatch`: a row the port answered differently;
* `not run`: the sweep did not run (all of) its rows; with no fragment for the tool, `sweep: not run`;
* `unverifiable: <reason>`: the sweep has no value to give it (`oat.py`'s own reasons), or the tool
  has no base command line the reference accepts.

    python3 tools/coverage/witness.py --corpus <dir|zip> ...                 # per tool, per class
    python3 tools/coverage/witness.py --corpus <dir|zip> ... --values        # per value, as TSV
    python3 tools/coverage/witness.py --corpus <zip> ... --run <id> --sha <commit> --out <file>
    python3 tools/coverage/witness.py --sweep <oat fragment>                 # verdict totals
    python3 tools/coverage/witness.py --self-test
"""

import argparse
import collections
import json
import re
import sys
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import argument_classes  # noqa: E402
import oat  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
WITNESSED = REPO / "tools" / "coverage" / "witnessed.json"
UNSET = "<unset>"
PORT_OWN = ("gatk_rs::PortLimitation", "This message is the port's own")
STATUSES = {
    "verified-effect": "verified with effect",
    "verified": "verified",
    "refusal-only": "matched only inside refusals",
    "mismatch": "mismatch",
    "not-run": "not run",
    "unverifiable": "unverifiable",
}
EVIDENCE = {
    "accepted": "every value given on a row the reference accepted",
    "some-refused": "some values seen only inside refusals",
    "refused": "only inside refusals",
    "absent": "never on a command line",
}


def corpus_texts(path):
    """(name, text) of every covering-array corpus in a directory or a zipped CI artefact."""
    path = Path(path)
    pattern = re.compile(r"\.t\d+\.txt$")
    if path.suffix == ".zip":
        # Read in place: UpdateVcf/UpdateVCF differ by case, and unzipping onto a case-insensitive
        # disk keeps one of them and, with gh, drops every corpus after the collision.
        with zipfile.ZipFile(path) as archive:
            for name in sorted(archive.namelist()):
                if pattern.search(name):
                    yield name, archive.read(name).decode("utf-8", errors="replace")
    else:
        for file in sorted(path.rglob("*.txt")):
            if pattern.search(file.name):
                yield str(file), file.read_text(newline="", errors="replace")


def split_arguments(line):
    """`--name=value` pairs of a corpus's arguments line; a `$lists` value keeps its spaces."""
    pairs = []
    for token in line.split(" "):
        if token.startswith("--") and "=" in token or not pairs:
            name, _, value = token.partition("=")
            pairs.append([name, value])
        else:
            pairs[-1][1] += " " + token
    return [tuple(p) for p in pairs if p[0]]


def first_difference(reference, port):
    """The first line on which the port's answer differs from the reference's, both sides."""
    theirs, ours = reference.split("\n"), port.split("\n")
    at = next((i for i, (a, b) in enumerate(zip(theirs, ours)) if a != b), min(len(theirs), len(ours)))
    return (theirs + [""])[at][:300], (ours + [""])[at][:300]


def witness(texts):
    """tool -> rows per t, accepted, matched, per-argument and per-value counts, differing rows."""
    tools, seen = {}, set()
    for name, text in texts:
        tool, rows = oat.parse_corpus(text)
        t = re.search(r"t=(\d+)", text.split("\n", 1)[0])
        t = t.group(1) if t else "?"
        if (tool, t) in seen:
            raise SystemExit(f"{name}: a second corpus of {tool} at t={t}; give each once")
        seen.add((tool, t))
        entry = tools.setdefault(tool, {"rows": collections.Counter(), "accepted": 0, "matched": 0,
                                        "values": collections.defaultdict(dict), "mismatches": []})
        for row, d in sorted(rows.items()):
            if "reference" not in d:
                continue
            accepted = not d["reference"].startswith("EXIT=")
            matched = d.get("port") == d["reference"]
            entry["rows"][t] += 1
            entry["accepted"] += accepted
            entry["matched"] += matched
            for argument, value in split_arguments(d.get("arguments", "")):
                if value == UNSET:
                    continue
                counts = entry["values"][argument].setdefault(value, [0, 0, 0])
                counts[0] += 1
                counts[1] += accepted
                counts[2] += matched
            if not matched:
                port = d.get("port", "")
                entry["mismatches"].append({
                    "t": t, "row": row, "accepted": accepted,
                    "port_limitation": any(mark in port for mark in PORT_OWN),
                    "first_difference": list(first_difference(d["reference"], port)),
                })
    return tools


def compact(tools, source):
    """The summary committed as witnessed.json: per argument, not per value, plus the flags."""
    out = {}
    for tool, entry in sorted(tools.items()):
        arguments, refused = {}, {}
        for argument, values in sorted(entry["values"].items()):
            rows = [sum(c[i] for c in values.values()) for i in range(3)]
            seen_accepted = sum(1 for c in values.values() if c[1])
            arguments[argument] = rows + [len(values), seen_accepted]
            only = sorted(v for v, c in values.items() if not c[1])
            if only:
                refused[argument] = only
        out[tool] = {"rows": dict(sorted(entry["rows"].items())), "accepted": entry["accepted"],
                     "matched": entry["matched"], "arguments": arguments,
                     "values_only_in_refusals": refused, "mismatches": entry["mismatches"]}
    return {
        "$comment": [
            "Produced by tools/coverage/witness.py from CI's covering-array corpora, never by hand.",
            "Per argument: [rows carrying it, of them accepted by the reference, of them matched by",
            "the port, distinct values given, of them seen on an accepted row]. <unset> is no value.",
        ],
        "source": source, "tools": out,
    }


def dumps(summary):
    """JSON with each innermost list on one line, so a refreeze diffs by argument."""
    text = json.dumps(summary, indent=1, sort_keys=True)
    flat = re.sub(r"\[\n\s*([^\[\]{}]*?)\n\s*\]",
                  lambda m: "[" + " ".join(x.strip() for x in m.group(1).split("\n")) + "]", text)
    assert json.loads(flat) == json.loads(text)
    return flat + "\n"


def evidence(counts):
    """An argument's class in the arrays, from its compact counts (or None: never given)."""
    if not counts or not counts[0]:
        return "absent"
    if not counts[1]:
        return "refused"
    return "accepted" if counts[4] == counts[3] else "some-refused"


def committed_sweeps():
    """tool -> (rows per argument, unverifiable reasons) of the committed sweeps; and the tools
    with no base, with why."""
    bases = json.loads(oat.BASES.read_text())
    sweeps = {}
    for tool, entry in bases["bases"].items():
        sweep = json.loads(oat.array_path(tool, entry.get("picard", False)).read_text())
        rows = collections.Counter(r["argument"] for r in sweep["rows"] if r["argument"])
        sweeps[tool] = {"rows": rows, "total": len(sweep["rows"]),
                        "unverifiable": sweep["unverifiable"]}
    return sweeps, bases.get("no_base", {})


def verdict(row, sweeps, no_base, fragment):
    """(status, detail) of one definition: the sweep's verdict, or why there is none."""
    tool, name = row["tool"], row["argument"]
    if row["class"] == "not-declared":
        return "unverifiable", "not a named definition: the sweep varies named ones"
    if tool in no_base:
        return "unverifiable", f"no base command line: {no_base[tool]}"
    sweep = sweeps.get(tool)
    if sweep is None:
        return "unverifiable", "no sweep for the tool"
    if name in sweep["unverifiable"]:
        return "unverifiable", sweep["unverifiable"][name]
    ran = (fragment or {}).get(tool)
    if ran is None:
        return "not-run", "sweep: not run"
    if ran.get("rows_generated") != sweep["total"]:
        return "not-run", "the fragment was measured on another version of the sweep"
    got = ran["arguments"].get(name)
    expected = sweep["rows"].get(name, 0)
    if got is None or got["rows"] < expected:
        return "not-run", f"{got['rows'] if got else 0} of {expected} rows ran"
    if got["matched"] < got["rows"]:
        return "mismatch", f"{got['rows'] - got['matched']} of {got['rows']} rows differ"
    if not got["accepted"]:
        return "refusal-only", f"{got['rows']} rows, all refused on both sides"
    if got["effect"] == "witnessed":
        return "verified-effect", f"{got['rows']} rows"
    return "verified", f"{got['rows']} rows, effect: {got['effect']}"


def verdicts(rows, fragment=None, witnessed=None, sweeps=None):
    """Each definition's row with its `status`, `status_detail` and array `evidence`."""
    sweeps, no_base = sweeps or committed_sweeps()
    tools = (witnessed or {}).get("tools", {})
    out = []
    for row in rows:
        status, detail = verdict(row, sweeps, no_base, fragment)
        counts = tools.get(row["tool"], {}).get("arguments", {}).get(row["argument"])
        out.append({**row, "status": status, "status_detail": detail,
                    "evidence": evidence(counts) if row["tool"] in tools else "absent",
                    "witness": counts})
    return out


def load_fragment(path):
    """The sweep's per-tool verdicts from an `oat.py --measure` fragment, or None."""
    return json.loads(Path(path).read_text())["oat"] if path else None


def self_test():
    """Parsing, counting, flags and verdicts, on a hand-made corpus and sweep."""
    assert split_arguments("--a=1 --l=x y z --b=<unset>") == [("--a", "1"), ("--l", "x y z"), ("--b", UNSET)]
    corpus = "\n".join([
        "# T covering array, t=2",
        "arguments\t0\t--a=1 --b=x --c=<unset>",
        "reference\t0\tout: 1",
        "port\t0\tout: 1",
        "arguments\t1\t--a=2 --b=x --c=q",
        "reference\t1\tEXIT=1 A USER ERROR has occurred: no",
        "port\t1\tEXIT=1 A USER ERROR has occurred: no",
        "arguments\t2\t--a=1 --b=y --c=q",
        "reference\t2\tout: 2\\nmore",
        "port\t2\tEXIT=3 gatk_rs::PortLimitation: not yet. This message is the port's own and not GATK's.",
    ]) + "\n"
    tools = witness([("T.t2.txt", corpus)])
    t = tools["T"]
    assert (t["rows"], t["accepted"], t["matched"]) == ({"2": 3}, 2, 2), t
    assert t["values"]["--a"] == {"1": [2, 2, 1], "2": [1, 0, 1]}, t["values"]
    assert "--c" in t["values"] and UNSET not in t["values"]["--c"], "unset is no value"
    assert [m["row"] for m in t["mismatches"]] == [2] and t["mismatches"][0]["port_limitation"], t
    assert t["mismatches"][0]["first_difference"][0] == "out: 2", t["mismatches"]
    summary = compact(tools, {"run": 0})
    args = summary["tools"]["T"]["arguments"]
    assert args["--a"] == [3, 2, 2, 2, 1] and evidence(args["--a"]) == "some-refused", args
    assert evidence(args["--b"]) == "accepted" and evidence(args["--c"]) == "accepted", args
    assert summary["tools"]["T"]["values_only_in_refusals"] == {"--a": ["2"]}, summary
    assert '"--a": [3, 2, 2, 2, 1]' in dumps(summary) and json.loads(dumps(summary)) == summary
    assert evidence(None) == "absent" and evidence([2, 0, 2, 1, 0]) == "refused"

    sweeps = ({"T": {"rows": collections.Counter({"--a": 2, "--b": 1, "--c": 1, "--d": 1, "--e": 1}),
                     "total": 7, "unverifiable": {"--u": "free-form string: no"}}},
              {"N": "the reference refused every row of its t=2 array"})
    fragment = {"T": {"rows_generated": 7, "arguments": {
        "--a": {"rows": 2, "accepted": 2, "matched": 2, "effect": "witnessed"},
        "--b": {"rows": 1, "accepted": 1, "matched": 1, "effect": "none witnessed"},
        "--c": {"rows": 1, "accepted": 0, "matched": 1, "effect": "no accepted row"},
        "--d": {"rows": 1, "accepted": 1, "matched": 0, "effect": "witnessed"}}}}
    defs = [{"tool": "T", "argument": a, "class": "varied-t2"} for a in
            ("--a", "--b", "--c", "--d", "--e", "--u")] + [{"tool": "N", "argument": "--a", "class": "varied-t2"}]
    got = {(r["tool"], r["argument"]): r["status"] for r in verdicts(defs, fragment, summary, sweeps)}
    assert got == {("T", "--a"): "verified-effect", ("T", "--b"): "verified",
                   ("T", "--c"): "refusal-only", ("T", "--d"): "mismatch", ("T", "--e"): "not-run",
                   ("T", "--u"): "unverifiable", ("N", "--a"): "unverifiable"}, got
    partial = {"T": {**fragment["T"], "arguments": {"--a": {**fragment["T"]["arguments"]["--a"], "rows": 1}}}}
    assert verdicts(defs[:1], partial, summary, sweeps)[0]["status_detail"] == "1 of 2 rows ran"
    stale = {"T": {**fragment["T"], "rows_generated": 6}}
    assert verdicts(defs[:1], stale, summary, sweeps)[0]["status"] == "not-run", "a stale fragment"
    assert verdicts(defs[:1], None, summary, sweeps)[0]["status_detail"] == "sweep: not run"
    print("witness self-test: ok")
    return 0


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--corpus", action="append", default=[],
                        help="a corpus directory or a zipped CI artefact (repeatable)")
    parser.add_argument("--values", action="store_true", help="print every (tool, argument, value)")
    parser.add_argument("--out", help="write the compact summary here (witnessed.json)")
    parser.add_argument("--run", type=int, help="the CI run the corpora come from, for --out")
    parser.add_argument("--sha", help="the commit that run measured, for --out")
    parser.add_argument("--sweep", help="an oat.py --measure fragment, for the verdict totals")
    parser.add_argument("--self-test", action="store_true")
    options = parser.parse_args(argv)
    if options.self_test:
        return self_test()
    if options.corpus:
        tools = witness(text for path in options.corpus for text in corpus_texts(path))
        if options.values:
            print("tool\targument\tvalue\trows\taccepted\tmatched\tonly_in_refusals")
            for tool, entry in sorted(tools.items()):
                for argument, values in sorted(entry["values"].items()):
                    for value, c in sorted(values.items()):
                        print(f"{tool}\t{argument}\t{value}\t{c[0]}\t{c[1]}\t{c[2]}\t{'yes' if not c[1] else ''}")
            return 0
        source = {"run": options.run, "head_sha": options.sha,
                  "corpora": [Path(p).name for p in options.corpus]}
        summary = compact(tools, source)
        if options.out:
            Path(options.out).write_text(dumps(summary))
            print(f"wrote {options.out}")
        rows = sum(sum(e["rows"].values()) for e in summary["tools"].values())
        accepted = sum(e["accepted"] for e in summary["tools"].values())
        matched = sum(e["matched"] for e in summary["tools"].values())
        flagged = sum(len(v) for e in summary["tools"].values() for v in e["values_only_in_refusals"].values())
        print(f"tools={len(tools)} rows={rows} accepted={accepted} rejected={rows - accepted} "
              f"matched={matched} values_only_in_refusals={flagged}")
        witnessed = summary
    else:
        witnessed = json.loads(WITNESSED.read_text()) if WITNESSED.exists() else None
    rows, _, _ = argument_classes.classify_all()
    judged = verdicts(rows, load_fragment(options.sweep), witnessed)
    for key, label in (("status", STATUSES), ("evidence", EVIDENCE)):
        counts = collections.Counter(r[key] for r in judged)
        print(f"{key}: " + ", ".join(f"{label[k]}={counts.get(k, 0)}" for k in label))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
