#!/usr/bin/env python3
"""One argument at a time: every argument GATK declares for a tool, taken alone, against GATK.

The covering arrays (`covering.py`) vary the arguments that have a domain, pairwise, and hold the
rest: in the last measurement about a third of the declared arguments were never on a command line,
and nothing said whether an argument that matched had done anything at all. This sweep asks a
narrower and complete question. A tool has one BASE command line the reference accepts (chosen
from CI's corpus, committed in `oat/bases.json`); every definition in the reference's own dump of
the tool's parser (`tool_declarations.txt.gz`: hidden, advanced and plugin-owned included) gets
one row per alternative value, each row differing from the base in that argument only. Each row is
run on both sides by `run_array.py --array`, and `--measure` reports per argument whether the port
answered as the reference did and whether the reference's answer differed from the base's: an
argument that matched without changing anything on this corpus is reported as such, which is a
weaker claim than one whose effect was witnessed.

Where the values come from, in this order, each one traced to a declaration or a fixture:

* the repository's fixture values for the argument (`fixtures.json`), even a single one;
* the declaration itself, through `domains.domain_of(..., "perturb")`: the other boolean, every
  other enum constant, a bounded number's bounds, one step inside them and one step outside
  (an expected refusal), an unbounded number's default one step either way (a "probe": not a
  justified domain, but a refusal or an effect is comparable on both sides);
* for a collection the base already gives, the base's elements plus one more.

An argument that yields no value is recorded with its reason (`unverifiable: <why>`), never
dropped. A row that GATK's own rules should refuse (a mutex partner in the base, a value outside
the declared bounds, a constraint of `fixtures.json`) is still a row and is marked `refusal`: the
mark is a prediction reported against what happened, never a filter.

    python3 tools/coverage/oat.py                      # regenerate tools/coverage/oat/arrays
    python3 tools/coverage/oat.py --verify             # the committed arrays are what this writes
    python3 tools/coverage/oat.py --summary            # definitions, rows, unverifiable by class
    python3 tools/coverage/oat.py --run --tool PrintReads --port <bin> --fixtures-dir <dir> --out <dir>
    python3 tools/coverage/oat.py --measure <dir> --fragment <file>
    python3 tools/coverage/oat.py --bases-from <CI corpus dir>   # re-choose the bases (rarely)
"""

import argparse
import collections
import concurrent.futures
import gzip
import json
import math
import os
import re
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import covering  # noqa: E402
import domains  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
DATA = REPO / "crates" / "gatk-tools" / "tests" / "data"
HERE = REPO / "tools" / "coverage" / "oat"
BASES = HERE / "bases.json"
ARRAYS = HERE / "arrays"
FIXTURES = REPO / "tools" / "coverage" / "fixtures.json"
T2_ARRAYS = REPO / "tools" / "coverage" / "arrays"
RUNNER = REPO / "tools" / "coverage" / "run_array.py"

# The command-line echoes. Each writes the whole command line into the output (a BAM's @PG CL, a
# VCF's ##GATKCommandLine), so with either on every row's output differs from the base's whatever
# the argument did. The bases hold both off; their own rows turn each on.
ECHOES = ("--add-output-sam-program-record", "--add-output-vcf-command-line")

# The sixteen names fixtures.json keeps out of every covering array, decided again here: the ones
# not listed run like any other argument (--QUIET, --verbosity, --showHidden, --use-jdk-inflater,
# --quantize-quals, ...), since one row each costs little and the port must accept them.
NOT_RUN = {
    "--help": "covered elsewhere: prints the usage, which the usage-text golden measures",
    "--version": "covered elsewhere: prints the version, which the usage-text golden measures",
    "--arguments_file": "covered elsewhere: the barclay-arguments-file suite expands it",
    "--gatk-config-file": "path with no fixture: a configuration file the corpus does not carry",
    "--spark-master": "external service: a Spark master URL; spark_master_measure.py runs real ones",
}
INT_TYPES = domains.INT_TYPES
FLOAT_TYPES = domains.FLOAT_TYPES
UNSET = "<unset>"
ABSENT = {"null", "[]", "", "None"}
# What `--measure` masks before asking whether a row's answer differs from its base's: a metrics
# file heads itself with the command line (`CommandLineProgram.getDefaultHeaders`), which every
# row changes. Only the effect question sees this; the port is compared on the outcome unmasked.
METRICS_COMMAND_LINE = re.compile(r"(## htsjdk\.samtools\.metrics\.StringHeader\n)# (?!Started on)[^\n]*")


def name_of(pair):
    return pair.partition("=")[0]


def declarations():
    """tool -> its definitions in the parser's order, from the reference's own dump."""
    tools = collections.defaultdict(list)
    with gzip.open(DATA / "tool_declarations.txt.gz", "rt") as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if fields[0] != "def":
                continue
            f = fields[3].split("|")
            tools[fields[1]].append({
                "name": "--" + f[0], "collection": f[3] == "collection", "default": f[4],
                "type": f[5], "hidden": f[8] == "hidden", "min": f[13], "max": f[14],
                "mutex": [] if f[17] == "none" else ["--" + m for m in f[17].split(",")],
                "plugin": None if f[18] == "none" else f[18], "class": f[19],
            })
    return tools


def enum_constants():
    """Enum class -> its constants, a CommandLineParser.ClpEnum's included."""
    classes = {}
    with gzip.open(DATA / "tool_argument_enums.txt.gz", "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] == "enum":
                classes[f[1]] = f[3].split(",")
            elif f[0] == "clp":
                classes.setdefault(f[1], []).append(f[2].split("=", 1)[0])
    return classes


def plugin_owners():
    """A read filter's argument -> the filter that owns it."""
    owners = {}
    with gzip.open(DATA / "plugin_argument_ownership.txt.gz", "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] == "owner":
                owners["--" + f[2]] = f[1]
    return owners


def same(defn, a, b):
    """Whether two spellings are one value: 10 and 10.0 are, for a number."""
    if defn["type"] in INT_TYPES or defn["type"] in FLOAT_TYPES:
        try:
            return float(a) == float(b)
        except ValueError:
            pass
    if defn["type"] in domains.BOOLEAN_TYPES:
        return a.lower() == b.lower()
    return a == b


def external(defn):
    """An argument whose value names a service: a GCS bucket, HDFS, a Spark master."""
    name = defn["name"]
    if name.startswith("--gcs-"):
        return "external service: needs a Google Cloud Storage bucket"
    if defn["type"] not in domains.BOOLEAN_TYPES and ("gcs" in name or "hdfs" in name):
        return "external service: needs a GCS bucket or an HDFS cluster"
    return None


def classify(label, bounded):
    """The class of a value from its domains.py label."""
    if label.startswith("fixture["):
        return "fixture"
    if label in ("true", "false"):
        return "flag"
    if label in ("min", "max"):
        return "bound"
    if label.startswith("outside_"):
        return "outside"
    if label.startswith("default_"):
        return "interior" if bounded else "probe"
    if label == "default":
        return "default"
    return "enum"


def candidates(defn, enums, fixture):
    """Every (class, value) the argument can be given, or a reason there is none.

    `fixture` is the repository's list for this tool (None when it declares none). A single value,
    or an empty list, does not stop the declaration's own values: the covering arrays hold such an
    argument, and holding is what this sweep exists to undo.
    """
    if defn["name"] in NOT_RUN:
        return [], NOT_RUN[defn["name"]]
    service = external(defn)
    if service:
        return [], service
    shape = {
        "name": defn["name"], "type": defn["type"], "default": defn["default"],
        "enum_members": enums.get(defn["class"]), "min": defn["min"], "max": defn["max"],
        "deprecated": False,
    }
    declared, why = domains.domain_of(shape, {}, "perturb")
    bounded = domains._bound(shape, "min") is not None or domains._bound(shape, "max") is not None
    out = [("fixture", v) for v in fixture or []]
    # A step off an infinite default is no value near it: -Infinity + inf is NaN, spelt `nan`,
    # which Barclay refuses as a Double while the port's parser took it (HaplotypeCaller's
    # --error-correction-log-odds in the first smoke run).
    out += [(classify(label, bounded), v) for label, v in declared
            if not label.startswith("default_") or math.isfinite(float(v))]
    if out:
        return out, None
    if why.startswith("free-form string"):
        return [], "free-form string: no fixture gives it a value"
    if "needs a fixture" in why:
        return [], "path with no fixture"
    if why.startswith("numeric"):
        return [], "numeric with no default and no declared bounds"
    if why.startswith("unmodelled type"):
        return [], f"unmodelled type: {defn['type']} is no enum the dump lists"
    return [], why


def generate(tool, base, decls, enums, owners, raw_fixtures):
    """The tool's sweep: the base, then each definition's rows, as deltas on the base."""
    values, _, per_tool = domains.load_fixtures(raw_fixtures)
    fixtures = domains.for_tool(values, per_tool, tool)
    special = raw_fixtures.get("per_tool", {}).get(tool, {})
    whole = set(special.get("$lists", [])) | set(special.get("$tagged", []))
    clauses = covering.constraints_for(raw_fixtures.get("constraints", []), tool)
    given = collections.defaultdict(list)
    for pair in base:
        given[name_of(pair)].append(pair.partition("=")[2])
    filters_on = set(given.get("--read-filter", []))
    indexed = any(v != UNSET for v in given.get("--read-index", []))
    # The indices the corpus is known to hold: every --read-index value fixtures.json names.
    indices = set(raw_fixtures.get("values", {}).get("--read-index", []))
    for entry in raw_fixtures.get("per_tool", {}).values():
        indices.update(entry.get("--read-index", []))

    rows = [{"row": 0, "argument": None, "class": "base", "value": None, "remove": [], "add": [],
             "against": 0}]
    unverifiable, owner_rows = {}, {}

    def predicted(arguments, defn, cls):
        """Why GATK's own rules, or the repository's constraints, should refuse this row."""
        names = {name_of(p) for p in arguments if p.partition("=")[2] != UNSET}
        if cls == "outside":
            return "outside the declared bounds"
        partners = [m for m in defn["mutex"] if m in names and defn["name"] in names]
        if partners:
            return f"mutually exclusive with {', '.join(partners)}"
        pairs = {(name_of(p), p.partition("=")[2]) for p in arguments}
        for clause in clauses:
            forbid = clause.get("forbid", {})
            if defn["name"] in forbid and all((k, str(v)) in pairs for k, v in forbid.items()):
                return f"fixtures.json constraint: {clause.get('why', '')}".strip()
        if fixtures.get(defn["name"]) == []:
            return "fixtures.json gives this tool no value for it"
        return None

    def add_row(defn, cls, value, remove, add, against=0, extra=None):
        arguments = [p for p in base if name_of(p) not in set(remove)] + add
        row = {"row": len(rows), "argument": defn["name"], "class": cls, "value": value,
               "remove": remove, "add": add, "against": against}
        why = predicted(arguments, defn, cls)
        if why:
            row["expect"] = why
        row.update(extra or {})
        rows.append(row)
        return row["row"]

    for defn in decls:
        name = defn["name"]
        pool, why = candidates(defn, enums, fixtures.get(name))
        current = given.get(name)
        baseline = current if current else (
            [] if defn["default"] in ABSENT else [defn["default"]])
        seen, chosen = [], []
        for cls, value in pool:
            if value == UNSET and not current:
                continue  # absent already
            if len(baseline) == 1 and same(defn, value, baseline[0]):
                continue
            if not baseline and value in ABSENT:
                continue
            if any(same(defn, value, v) for v in seen):
                continue
            seen.append(value)
            chosen.append((cls, value))
        if not chosen:
            if why is None and defn["type"] == "String" and fixtures.get(name) is None:
                why = "free-form string: only its default is declared"
            unverifiable[name] = why or "no value other than the base's"
            continue
        owner = owners.get(name) if defn["plugin"] == "GATKReadFilterPluginDescriptor" else None
        extra = {"owner": owner} if owner else None
        for cls, value in chosen:
            add_row(defn, cls, value, [name], [f"{name}={value}"], extra=extra)
        if defn["collection"] and current and name not in whole:
            more = next((v for c, v in chosen if v not in current and v != UNSET), None)
            if more is not None:
                add = [f"{name}={more}"]
                # GATK pairs each --read-index with an --input by position: one more input
                # without its own index would be refused on the count, whatever the input.
                index = f"{more.rsplit('.', 1)[0]}.bai"
                if name == "--input" and indexed and index in indices:
                    add.append(f"--read-index={index}")
                add_row(defn, "one-more", more, [], add)
        if owner and owner not in filters_on:
            # Alone, a filter's argument can only be refused or ignored; with its filter on it can
            # act, and its effect is measured against the filter on by itself.
            if owner not in owner_rows:
                owner_rows[owner] = add_row(
                    {"name": "--read-filter", "mutex": []}, "owner-alone", owner, [],
                    [f"--read-filter={owner}"])
            for cls, value in chosen:
                add_row(defn, "with-owner", value, [name],
                        [f"--read-filter={owner}", f"{name}={value}"],
                        against=owner_rows[owner], extra={"owner": owner, "of": cls})
    return {
        "tool": tool, "definitions": len(decls), "base": base, "rows": rows,
        "unverifiable": unverifiable,
    }


def expanded(oat):
    """The sweep as run_array.py's rows: each delta applied to the base."""
    rows = []
    for row in oat["rows"]:
        drop = set(row["remove"])
        arguments = [p for p in oat["base"] if name_of(p) not in drop] + row["add"]
        rows.append({"row": row["row"], "arguments": arguments})
    return {"tool": oat["tool"], "excluded": [], "array": rows}


def dumps(oat):
    """One row per line, so a regenerated sweep diffs by row."""
    head = {k: v for k, v in oat.items() if k != "rows"}
    text = json.dumps(head, indent=1, sort_keys=True)[:-2]
    rows = ",\n  ".join(json.dumps(r, sort_keys=True) for r in oat["rows"])
    return f'{text},\n "rows": [\n  {rows}\n ]\n}}\n'


def array_path(tool, picard):
    """Picard's tools in their own folder: UpdateVcf/UpdateVCF differ by case alone."""
    return (ARRAYS / "picard" if picard else ARRAYS) / f"{tool}.oat.json"


def all_sweeps():
    """Every tool with a base, generated from the committed inputs alone."""
    bases = json.loads(BASES.read_text())
    decls, enums, owners = declarations(), enum_constants(), plugin_owners()
    raw = json.loads(FIXTURES.read_text())
    for tool, entry in sorted(bases["bases"].items()):
        yield array_path(tool, entry.get("picard", False)), generate(
            tool, entry["arguments"], decls[tool], enums, owners, raw)


def write_all(verify):
    """Write the sweeps, or check that the committed ones are what this writes."""
    drift, written = [], set()
    for path, oat in all_sweeps():
        text = dumps(oat)
        written.add(path)
        if verify:
            if not path.exists() or path.read_text() != text:
                drift.append(path)
            continue
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
    stale = {p for p in ARRAYS.rglob("*.oat.json")} - written
    if verify:
        for path in sorted(drift) + sorted(stale):
            print(f"not what oat.py writes: {path.relative_to(REPO)}")
        print(f"oat: {len(written)} sweeps, {len(drift) + len(stale)} differ")
        return 1 if drift or stale else 0
    for path in stale:
        path.unlink()
    print(f"oat: wrote {len(written)} sweeps under {ARRAYS.relative_to(REPO)}")
    return 0


def summary():
    """Definitions, rows and the unverifiable ones by class, over every tool."""
    bases = json.loads(BASES.read_text())
    decls = declarations()
    totals = collections.Counter()
    reasons = collections.Counter()
    classes = collections.Counter()
    for _, oat in all_sweeps():
        totals["tools"] += 1
        totals["definitions"] += oat["definitions"]
        totals["rows"] += len(oat["rows"])
        totals["unverifiable"] += len(oat["unverifiable"])
        totals["expected refusals"] += sum(1 for r in oat["rows"] if "expect" in r)
        classes.update(r["class"] for r in oat["rows"])
        reasons.update(why.split(":")[0] for why in oat["unverifiable"].values())
    for tool, why in sorted(bases["no_base"].items()):
        totals["definitions without a base"] += len(decls[tool])
    print(" ".join(f"{k}={v}" for k, v in totals.items()))
    print("rows by class: " + ", ".join(f"{k}={v}" for k, v in classes.most_common()))
    print("unverifiable by class: " + ", ".join(f"{k}={v}" for k, v in reasons.most_common()))
    return 0


def shard(spec):
    """Print the tools of shard K of N (`K/N`, from 1), balanced by row count, one per line.

    Greedy: the largest sweep first, each to the lightest shard so far. The tools under
    `$past_the_interpreter` (the Broad's image, amd64 only) are dealt like the others.
    """
    k, n = (int(x) for x in spec.split("/"))
    sizes = sorted(((len(oat["rows"]), oat["tool"]) for _, oat in all_sweeps()), key=lambda s: (-s[0], s[1]))
    load, tools = [0] * n, [[] for _ in range(n)]
    for rows, tool in sizes:
        lightest = load.index(min(load))
        load[lightest] += rows
        tools[lightest].append(tool)
    print("\n".join(sorted(tools[k - 1])))
    return 0


def read_corpus(path):
    """run_array.py's corpus: row -> {arguments, reference, port}, unescaped."""
    return parse_corpus(Path(path).read_text(newline=""))


def parse_corpus(text):
    """`read_corpus` on the corpus's text, which witness.py reads out of CI's zipped artefact."""
    rows = collections.defaultdict(dict)
    lines = text.split("\n")
    tool = lines[0].split()[1] if lines and lines[0].startswith("# ") else None
    for line in lines[1:]:
        kind, row, value = (line.split("\t", 2) + ["", ""])[:3]
        if kind in ("arguments", "reference", "port"):
            rows[int(row)][kind] = re.sub(
                r"\\(.)", lambda m: {"n": "\n", "t": "\t"}.get(m.group(1), m.group(1)), value)
    return tool, rows


def choose_bases(corpus_dir):
    """Pick each tool's base from CI's corpus and write oat/bases.json.

    The rule: among the rows the reference ACCEPTED and the port matched, the one whose reference
    answer is longest (the most output for an argument to change), ties to the lower row; a tool
    whose accepted rows all answered nothing takes the first of those. A row reading a GenomicsDB
    workspace (`gendb://`) comes last, since GenomicsDB's native library loads on x86-64 alone and
    such a base could not be checked anywhere else. The row's arguments are rebuilt from the
    committed t=2 array and must equal the corpus's, or the tool gets no base.
    """
    sys.path.insert(0, str(RUNNER.parent))
    import run_array

    decls = declarations()
    bases, no_base = {}, {}
    for path in sorted(Path(corpus_dir).iterdir()):
        tool, rows = read_corpus(path)
        if tool is None or tool not in decls:
            continue
        good = [r for r, d in sorted(rows.items())
                if not d["reference"].startswith("EXIT=") and d.get("port") == d["reference"]]
        if not good:
            accepted = any(not d["reference"].startswith("EXIT=") for d in rows.values())
            no_base[tool] = ("the reference accepted rows but the port matched none" if accepted
                             else "the reference refused every row of its t=2 array")
            continue
        row = max(good, key=lambda r: ("gendb://" not in rows[r]["arguments"],
                                       len(rows[r]["reference"].strip()), -r))
        if run_array.array_file(tool, 2) is None:
            no_base[tool] = "no t=2 array"
            continue
        array = json.loads(run_array.array_file(tool, 2).read_text())
        chosen = next(r for r in array["array"] if r["row"] == row)
        arguments = run_array.row_arguments(chosen, array.get("excluded", []))
        if " ".join(arguments) != rows[row]["arguments"]:
            no_base[tool] = f"t=2 row {row} is no longer the row CI ran"
            continue
        declared = {d["name"] for d in decls[tool]}
        forced = {e: "false" for e in ECHOES if e in declared}
        arguments = [p for p in arguments if name_of(p) not in forced]
        arguments += [f"{e}={v}" for e, v in forced.items()]
        entry = {"row": row, "arguments": arguments,
                 "reference_chars": len(rows[row]["reference"])}
        if forced:
            entry["forced"] = forced
        if not rows[row]["reference"].strip():
            entry["empty_output"] = True
        if run_array.array_file(tool, 2).parent.name == "picard":
            entry["picard"] = True
        bases[tool] = entry
    for tool in decls:
        if tool not in bases and tool not in no_base:
            no_base[tool] = "no t=2 corpus"
    BASES.parent.mkdir(parents=True, exist_ok=True)
    BASES.write_text(json.dumps({
        "$comment": [
            "Each tool's base command line for the one-argument-at-a-time sweep (oat.py).",
            "Chosen by `oat.py --bases-from` from CI's t=2 corpus: the accepted row the port",
            "matched with the longest reference answer, its echoes of the command line turned",
            "off (`forced`) so that a row's output differs from the base's only by what its",
            "argument did. Committed so that the sweep does not depend on a corpus.",
        ],
        "bases": bases, "no_base": no_base,
    }, indent=1, sort_keys=True) + "\n")
    print(f"bases: {len(bases)} tools, {len(no_base)} without one")
    for tool, why in sorted(no_base.items()):
        print(f"  {tool}: {why}")
    return 0


def run(options):
    """Each tool's sweep through run_array.py, one process per tool (or per split of one)."""
    out = Path(options.out)
    (out / "logs").mkdir(parents=True, exist_ok=True)
    (out / "split").mkdir(exist_ok=True)
    bases = json.loads(BASES.read_text())["bases"]
    jobs = []
    for tool in options.tool:
        picard = bases[tool].get("picard", False)
        oat = json.loads(array_path(tool, picard).read_text())
        # Picard's UpdateVcfSequenceDictionary and GATK's UpdateVCFSequenceDictionary differ only
        # by case, one file on a case-insensitive disk; measure reads the tool from the corpus.
        stem = f"picard.{tool}" if picard else tool
        rows = oat["rows"]
        if options.rows:
            wanted = {int(r) for r in options.rows.split(",")} & set(range(len(rows)))
            wanted |= {rows[r]["against"] for r in wanted} | {0}
            rows = [r for r in rows if r["row"] in wanted]
        for k in range(options.split):
            part = [r for i, r in enumerate(rows) if i % options.split == k]
            name = f"{stem}.{k}" if options.split > 1 else stem
            path = out / "split" / f"{name}.oat.json"
            path.write_text(json.dumps({**oat, "rows": part}))
            jobs.append((tool, name, path))

    # What measure.py does before tools run side by side: the shared corpus's trained scorers and
    # gCNV calls, and the port's R image, made once rather than by two runs racing into them.
    sys.path.insert(0, str(RUNNER.parent))
    import run_array

    for tool in options.tool:
        run_array.check_platform(tool)
    fixtures = Path(options.fixtures_dir)
    if any(run_array.past_the_interpreter(t) == "python" for t in options.tool):
        run_array.train_scorers(fixtures)
    if any(run_array.uses_gcnv(t) for t in options.tool):
        run_array.build_gcnv(fixtures)
    if any(run_array.past_the_interpreter(t) == "Rscript" for t in options.tool):
        run_array.build_port_with_r()

    def one(job):
        tool, name, path = job
        started = time.time()
        with open(out / "logs" / f"{name}.log", "w") as log:
            code = subprocess.run(
                [sys.executable, str(RUNNER), "--tool", tool, "--array", str(path),
                 "--port", options.port, "--fixtures-dir", options.fixtures_dir,
                 "--corpus", str(out / f"{name}.oat.txt")],
                stdout=log, stderr=subprocess.STDOUT,
                env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1", "PYTHONUNBUFFERED": "1"},
            ).returncode
        print(f"{name}: exit {code} in {time.time() - started:.0f}s", flush=True)
        return name, code, time.time() - started

    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, options.jobs)) as pool:
        results = list(pool.map(one, jobs))
    (out / "timings.json").write_text(json.dumps(
        {name: {"exit": code, "seconds": round(s)} for name, code, s in results}, indent=1) + "\n")
    return 1 if any(code for _, code, _ in results) else 0


def effect_view(outcome):
    return METRICS_COMMAND_LINE.sub(r"\1# <command line>", outcome)


def judge(oat, ran):
    """One tool's verdicts from its sweep and the rows that ran (row -> arguments, reference, port)."""
    meta = {r["row"]: r for r in oat["rows"]}
    refused = {r: d["reference"].startswith("EXIT=") for r, d in ran.items()}

    def observable(r):
        return r in ran and not refused[r] and effect_view(ran[r]["reference"]).strip() != ""

    arguments, mismatches = {}, []
    for r, d in sorted(ran.items()):
        m = meta[r]
        entry = arguments.setdefault(m["argument"] or "(base)", collections.Counter())
        entry["rows"] += 1
        entry["accepted"] += 0 if refused[r] else 1
        entry["matched"] += 1 if d.get("port") == d["reference"] else 0
        if "expect" in m:
            entry["expected_refusals"] += 1
            entry["refused_as_expected"] += 1 if refused[r] else 0
        against = m["against"]
        if not observable(against) and against != 0:
            against = 0  # the owner alone was refused: the filter's argument against the base
        if not refused[r] and observable(against) and m["argument"]:
            entry["effect"] += effect_view(d["reference"]) != effect_view(ran[against]["reference"])
            entry["comparable"] += 1
        if d.get("port") != d["reference"]:
            ours, theirs = d.get("port", "").split("\n"), d["reference"].split("\n")
            first = next((i for i, (a, b) in enumerate(zip(theirs, ours)) if a != b),
                         min(len(ours), len(theirs)))
            mismatches.append({
                "row": r, "argument": m["argument"], "class": m["class"], "value": m["value"],
                "arguments": d["arguments"], "reference": d["reference"][:2000],
                "port": d.get("port", "")[:2000],
                "first_difference": [(theirs + [""])[first][:300], (ours + [""])[first][:300]],
            })
    verdicts = {}
    for key, c in arguments.items():
        verdicts[key] = {
            "rows": c["rows"], "accepted": c["accepted"], "matched": c["matched"],
            "expected_refusals": c["expected_refusals"],
            "refused_as_expected": c["refused_as_expected"],
            "effect": ("base" if key == "(base)" else
                       "witnessed" if c["effect"] else
                       "none witnessed" if c["comparable"] else
                       "no accepted row" if not c["accepted"] else "unobservable"),
        }
    return {
        "definitions": oat["definitions"],
        "rows_generated": len(oat["rows"]),
        "rows_run": len(ran),
        "accepted": sum(1 for r in ran if not refused[r]),
        "matched": sum(1 for d in ran.values() if d.get("port") == d["reference"]),
        "base": {"ran": 0 in ran, "accepted": 0 in ran and not refused[0],
                 "observable": observable(0)},
        "unverifiable": oat["unverifiable"],
        "arguments": verdicts,
        "mismatches": mismatches,
    }


def measure(directory, fragment):
    """Aggregate every corpus under `directory` into a fragment, per tool and per argument."""
    bases = json.loads(BASES.read_text())["bases"]
    by_tool = collections.defaultdict(dict)
    for path in sorted(Path(directory).glob("*.oat.txt")):
        tool, rows = read_corpus(path)
        by_tool[tool].update(rows)
    tools = {}
    for tool, ran in sorted(by_tool.items()):
        oat = json.loads(array_path(tool, bases[tool].get("picard", False)).read_text())
        tools[tool] = judge(oat, ran)
    Path(fragment).write_text(json.dumps({"oat": tools}, indent=1, sort_keys=True) + "\n")
    for tool, t in tools.items():
        args = [v for k, v in t["arguments"].items() if k != "(base)"]
        print(f"{tool}: definitions={t['definitions']} rows={t['rows_run']}/{t['rows_generated']} "
              f"accepted={t['accepted']} matched={t['matched']} "
              f"effect_witnessed={sum(1 for v in args if v['effect'] == 'witnessed')}/{len(args)} "
              f"unverifiable={len(t['unverifiable'])} mismatches={len(t['mismatches'])}")
    print(f"wrote {fragment}")
    return 0


def self_test():
    """The parts a sweep's meaning rests on, on hand-made definitions."""
    bounded = {"name": "--max-variants-per-shard", "collection": False, "default": "0",
               "type": "Integer", "hidden": False, "min": "0.0", "max": "Infinity",
               "mutex": [], "plugin": None, "class": "java.lang.Integer"}
    pool, why = candidates(bounded, {}, None)
    assert why is None and ("bound", "0") in pool and ("outside", "-1") in pool, pool
    assert ("interior", "1") in pool, pool
    probe = dict(bounded, name="--x", min="-Infinity", max="Infinity", type="Double", default="10.0")
    pool, _ = candidates(probe, {}, None)
    assert [c for c, _ in pool] == ["default", "probe", "probe"], pool
    infinite = dict(probe, default="-Infinity")
    assert all(v not in ("nan", "inf", "-inf") for _, v in candidates(infinite, {}, None)[0])
    assert candidates(dict(bounded, type="String", default="null"), {}, None)[1].startswith("free")
    assert candidates(dict(bounded, name="--gcs-max-retries"), {}, None)[1].startswith("external")
    flag = dict(bounded, name="--flag", type="Boolean", default="false", min="-Infinity")
    quant = dict(bounded, name="--quantize-quals", mutex=["--static-quantized-quals"],
                 min="-Infinity")
    raw = {"values": {"--quantize-quals": [UNSET]}, "per_tool": {}, "constraints": [
        {"tools": ["T"], "forbid": {"--flag": "true", "--mode": "A"}, "why": "w"}]}
    base = ["--mode=A", "--static-quantized-quals=10", "--quantize-quals=3"]
    oat = generate("T", base, [flag, quant], {}, {}, raw)
    by = {(r["argument"], r["value"]): r for r in oat["rows"]}
    assert by[("--flag", "true")]["expect"].startswith("fixtures.json constraint"), by
    assert by[("--quantize-quals", "1")]["expect"].startswith("mutually exclusive"), by
    assert "expect" not in by[("--quantize-quals", UNSET)], "an unset argument is not SET"
    assert ("--flag", "false") not in by, "the base's own value is no alternative"
    rows = expanded(oat)["array"]
    assert rows[by[("--flag", "true")]["row"]]["arguments"] == base + ["--flag=true"], rows
    header = "x\n## htsjdk.samtools.metrics.StringHeader\n# T --a 1\n## htsjdk.samtools.metrics.StringHeader\n# Started on: s\n"
    assert effect_view(header) == effect_view(header.replace("--a 1", "--a 2"))
    assert "Started on: s" in effect_view(header)
    # One more --input brings its own index when the base pairs inputs with indices.
    inputs = dict(bounded, name="--input", collection=True, type="GATKPath", default="[]",
                  min="-Infinity")
    raw = {"values": {"--input": ["/f/a.bam", "/f/b.bam"], "--read-index": ["/f/a.bai", "/f/b.bai"]},
           "per_tool": {}}
    oat = generate("T", ["--input=/f/a.bam", "--read-index=/f/a.bai"], [inputs], {}, {}, raw)
    more = [r for r in oat["rows"] if r["class"] == "one-more"]
    assert [r["add"] for r in more] == [["--input=/f/b.bam", "--read-index=/f/b.bai"]], oat["rows"]

    # Effect is against each row's own `against`, and falls back to the base when that was refused.
    sweep = {"definitions": 3, "unverifiable": {}, "rows": [
        {"row": 0, "argument": None, "class": "base", "value": None, "against": 0},
        {"row": 1, "argument": "--inert", "class": "flag", "value": "true", "against": 0},
        {"row": 2, "argument": "--read-filter", "class": "owner-alone", "value": "F", "against": 0},
        {"row": 3, "argument": "--f-arg", "class": "with-owner", "value": "1", "against": 2},
        {"row": 4, "argument": "--g-arg", "class": "probe", "value": "2", "against": 0,
         "expect": "mutually exclusive with --x"},
    ]}
    ran = {0: {"reference": header, "port": header, "arguments": ""},
           1: {"reference": header.replace("--a 1", "--inert"),
               "port": header.replace("--a 1", "--inert"), "arguments": ""},
           2: {"reference": "EXIT=2 refused", "port": "EXIT=2 refused", "arguments": ""},
           3: {"reference": "other", "port": "else", "arguments": ""},
           4: {"reference": "EXIT=1 mutex", "port": "EXIT=1 mutex", "arguments": ""}}
    verdict = judge(sweep, ran)
    assert verdict["arguments"]["--inert"]["effect"] == "none witnessed", verdict
    assert verdict["arguments"]["--f-arg"]["effect"] == "witnessed", verdict
    assert verdict["arguments"]["--read-filter"]["effect"] == "no accepted row", verdict
    assert verdict["arguments"]["--g-arg"]["refused_as_expected"] == 1, verdict
    assert [m["row"] for m in verdict["mismatches"]] == [3], verdict
    assert verdict["mismatches"][0]["first_difference"] == ["other", "else"], verdict
    print("oat self-test: ok")
    return 0


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--verify", action="store_true", help="check the committed sweeps")
    parser.add_argument("--summary", action="store_true", help="totals over every tool")
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--bases-from", help="CI's t=2 corpus directory; rewrites oat/bases.json")
    parser.add_argument("--run", action="store_true", help="run the named tools' sweeps")
    parser.add_argument("--tool", action="append", default=[])
    parser.add_argument("--port", help="the port's linux binary, of the oracle image's architecture")
    parser.add_argument("--fixtures-dir", help="a corpus run_array.build_fixtures already built")
    parser.add_argument("--out", help="where --run writes each tool's corpus and log")
    parser.add_argument("--jobs", type=int, default=1, help="processes side by side")
    parser.add_argument("--split", type=int, default=1, help="processes per tool, rows dealt round")
    parser.add_argument("--rows", help="only these row ids (and the rows they are measured against)")
    parser.add_argument("--shard", help="K/N: print shard K's tools, balanced by rows")
    parser.add_argument("--measure", help="a --run output directory to aggregate")
    parser.add_argument("--fragment", help="where --measure writes (never measured.json)")
    options = parser.parse_args(argv)
    if options.self_test:
        return self_test()
    if options.bases_from:
        return choose_bases(options.bases_from)
    if options.summary:
        return summary()
    if options.shard:
        return shard(options.shard)
    if options.run:
        if not (options.tool and options.port and options.fixtures_dir and options.out):
            parser.error("--run needs --tool, --port, --fixtures-dir and --out")
        return run(options)
    if options.measure:
        if not options.fragment:
            parser.error("--measure needs --fragment")
        return measure(options.measure, options.fragment)
    return write_all(options.verify)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
