#!/usr/bin/env python3
"""Every definition GATK's parser declares, per tool, and what this repository does with it.

The covering arrays vary the arguments that have a domain and hold or exclude the rest, each for a
written reason; the reference's own dump of each tool's parser (`tool_declarations.txt.gz`, from
`getNamedArgumentDefinitions()`) declares more than the arrays list, hidden and plugin-owned
arguments included. This prints one line per definition, in exactly one class:

* `varied-t3` / `varied-t2`: varied in the tool's t=3 array (critical path) or its t=2 array;
* `held-default`: held at its default, so never on a command line;
* `held-fixture`: held at its one fixture value, so on every row and never varied;
* `held-out`: `fixtures.json` gives this tool no value, with the sentence of the tool's `$why`
  that names it when there is one;
* `no-domain`: nothing to vary it over, and which kind (free-form string, unbounded number with no
  default, unmodelled type, a path with no fixture);
* `global-exclude`: one of the names `fixtures.json` keeps out of every array, with its reason;
* `deprecated`: withdrawn upstream;
* `in-no-list`: declared by the parser and in no array or list (hidden, plugin-owned, advanced);

and, beside the class, the places where the port refuses it by name: the `PORT_LIMITATION`
construction sites under `crates/`, mapped to a tool through the dispatch in `gatk-cli` and to an
argument through the names the site reads or prints, where the code allows it.

A Picard tool picard-rs ports is not in the dump: its arrays, corpora and measurements live in that
repository, and this one vendors only its per-tool row counts (`tools/dashboard/ports/picard-rs.json`)
and the inventory's argument list. Those tools are listed apart, as not visible from here.

    python3 tools/coverage/argument_classes.py               # TSV of every definition
    python3 tools/coverage/argument_classes.py --summary     # totals per class and per tool
    python3 tools/coverage/argument_classes.py --limitations # each PORT_LIMITATION site, mapped
    python3 tools/coverage/argument_classes.py --self-test
"""

import argparse
import collections
import gzip
import json
import os
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import domains  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
DECLARATIONS = REPO / "crates" / "gatk-tools" / "tests" / "data" / "tool_declarations.txt.gz"
ARRAYS = REPO / "tools" / "coverage" / "arrays"
FIXTURES = REPO / "tools" / "coverage" / "fixtures.json"
INVENTORY = REPO / "tools" / "inventory" / "generated" / "inventory.json"
PICARD_RS = REPO / "tools" / "dashboard" / "ports" / "picard-rs.json"
CRATES = REPO / "crates"
DISPATCH = REPO / "crates" / "gatk-cli" / "src" / "lib.rs"
PICARD_DISPATCH = REPO / "crates" / "gatk-cli" / "src" / "picard.rs"

CLASSES = {
    "varied-t3": "varied in a t=3 array (and its t=2 array)",
    "varied-t2": "varied in a t=2 array",
    "held-default": "held at its default (or at a fixture value that is no value): never on a command line",
    "held-fixture": "held at one fixture value: on every row, never varied",
    "held-out": "held out for this tool by fixtures.json",
    "no-domain": "no domain: nothing to vary it over",
    "global-exclude": "on fixtures.json's global exclude list",
    "deprecated": "deprecated upstream",
    "in-no-list": "declared by GATK's parser, in no array and no list",
    "not-declared": "in an array, but not among the parser's declarations",
}
UNSET = "<unset>"
# Fixture values that mean "not on the command line" (run_array.ABSENT, and the arrays' <unset>).
ABSENT = {"None", "null", "[]", "", UNSET}


def declarations():
    """tool -> {name: definition} in the parser's order, from the reference's own dump."""
    tools = collections.defaultdict(dict)
    with gzip.open(DECLARATIONS, "rt") as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if fields[0] != "def":
                continue
            f = fields[3].split("|")
            tools[fields[1]]["--" + f[0]] = {
                "hidden": f[8] == "hidden", "advanced": f[9] == "advanced",
                "plugin": None if f[18] == "none" else f[18], "type": f[5],
            }
    return tools


def array_of(tool, t):
    """The tool's t-wise array, its file name matched exactly (UpdateVcf/UpdateVCF differ by case)."""
    name = f"{tool}.t{t}.json"
    for folder in (ARRAYS, ARRAYS / "picard"):
        if folder.is_dir() and name in os.listdir(folder):
            return json.loads((folder / name).read_text())
    return None


def varied(array):
    """Argument -> the distinct values the array's rows give it (`<unset>` included)."""
    values = collections.defaultdict(set)
    for row in (array or {}).get("array", []):
        for pair in row["arguments"]:
            name, _, value = pair.partition("=")
            values[name].add(value)
    return values


def why_sentences(entry, name):
    """The sentences of a tool's `$why` that name the argument, or None."""
    text = re.sub(r"\s+", " ", " ".join(entry.get("$why", []))).strip()
    pattern = re.compile(re.escape(name) + r"(?![\w-])")
    hits = [s.strip() for s in re.split(r"(?<=\.)\s+(?=[A-Z`-])", text) if pattern.search(s)]
    return " ".join(hits) or None


def no_domain_kind(reason):
    """The kind of argument a reason says has no domain."""
    if reason.startswith("unmodelled type"):
        return reason
    if "needs a fixture" in reason:
        return "a path with no fixture (" + reason.split(" needs")[0] + ")"
    return reason.split(":")[0]


def classify_tool(tool, decls, t2, t3, raw_fixtures):
    """One row per definition of `tool` (and per array argument it does not declare)."""
    values, exclude, per_tool = domains.load_fixtures(raw_fixtures)
    fixtures = domains.for_tool(values, per_tool, tool)
    entry = raw_fixtures.get("per_tool", {}).get(tool, {})
    in_t2, in_t3 = varied(t2), varied(t3)
    excluded = {e["argument"]: e for e in (t2 or {}).get("excluded", [])}
    rows = []
    # A positional argument (CompareBaseQualities') is no NAMED definition, so the dump lacks it.
    for name in list(decls) + sorted((set(in_t2) | set(excluded)) - set(decls)):
        d = decls.get(name)
        if d is None:
            cls = "not-declared"
            detail = (f"{len(in_t2[name])} values in the t=2 array" if name in in_t2 else
                      f"excluded from the t=2 array: {excluded[name]['reason']}")
        elif name in in_t3:
            cls, detail = "varied-t3", f"{len(in_t3[name])} values at t=3, {len(in_t2.get(name, ()))} at t=2"
        elif name in in_t2:
            cls, detail = "varied-t2", f"{len(in_t2[name])} values"
        elif name in excluded:
            e = excluded[name]
            if e["source"] == "default":
                cls, detail = "held-default", f"default {e['held_at']}"
            elif e["source"] == "fixture" and str(e["held_at"]) in ABSENT:
                # run_array.row_arguments drops such a value: the row never carries the argument.
                cls, detail = "held-default", f"its one fixture value is {e['held_at']}, never given"
            elif e["source"] == "fixture":
                cls, detail = "held-fixture", f"held at {e['held_at']}"
            elif name in exclude:
                cls, detail = "global-exclude", f"{name}: {exclude[name]}"
            elif fixtures.get(name) == []:
                cls = "held-out"
                detail = why_sentences(entry, name) or "fixtures.json writes no reason naming it"
            elif e["reason"].startswith("deprecated"):
                cls, detail = "deprecated", e["reason"]
            else:
                cls, detail = "no-domain", no_domain_kind(e["reason"])
        elif t2 is None:
            cls, detail = "in-no-list", "the tool has no t=2 array"
        else:
            cls = "in-no-list"
            detail = ("hidden" if d["hidden"] else
                      f"owned by a plugin ({d['plugin']})" if d["plugin"] else
                      "advanced" if d["advanced"] else "printed")
        rows.append({"tool": tool, "argument": name, "class": cls, "detail": detail,
                     "hidden": bool(d and d["hidden"]),
                     "plugin": d["plugin"] if d else None})
    return rows


def functions(text):
    """(start line, name) of every `fn` in a Rust file, in order."""
    found = []
    for i, line in enumerate(text.split("\n")):
        m = re.match(r"\s*(?:pub(?:\([^)]*\))?\s+)?(?:const\s+)?(?:async\s+)?(?:unsafe\s+)?fn\s+(\w+)", line)
        if m:
            found.append((i, m.group(1)))
    return found


def dispatch(lib_text, picard_text):
    """Runner function -> the tools that reach it, from gatk-cli's dispatch.

    `lib.rs` wraps each tool in a `fn run_*` whose body names the tool (`parsed("Tool", ...)`) and
    calls its runners; `picard.rs` maps each Picard tool to `<module>::run`, so every function of
    `picard/<module>.rs` belongs to that tool.
    """
    reach = collections.defaultdict(set)
    lines = lib_text.split("\n")
    starts = functions(lib_text) + [(len(lines), None)]
    for (start, _), (end, _) in zip(starts, starts[1:]):
        body = "\n".join(lines[start:end])
        tools = set(re.findall(r'parsed\("(\w+)"', body))
        for callee in re.findall(r"runners::(?:\w+::)*(\w+)\(", body):
            reach[callee] |= tools
    modules = {m: t for t, m in re.findall(r'"(\w+)" => Some\((\w+)::run\)', picard_text)}
    return reach, modules


def limitation_sites(sources, reach, modules, declared):
    """Each PORT_LIMITATION construction site: file, function, tools and arguments it refuses.

    `sources` maps a repository-relative path to its text. A tool comes from the enclosing
    function's place in the dispatch, from a tool's name written in that function, from the
    functions of its own file that the dispatch reaches and call it, or from the file's own name
    (`filter_vcf.rs`); an argument is a declared name of one of those tools that the site's
    condition reads (`(parser, "name")`) or its message prints (`--name`). A site in a helper
    several tools share stays unattributed rather than guessed.
    """
    lowered = {re.sub(r"[^a-z0-9]", "", t.lower()): t for t in declared}
    sites = []
    for path, text in sorted(sources.items()):
        if "PORT_LIMITATION" not in text:
            continue
        lines = text.split("\n")
        fns = functions(text)
        bodies = [(s, n, "\n".join(lines[s:e])) for (s, n), (e, _) in zip(fns, fns[1:] + [(len(lines), None)])]
        module = Path(path).stem
        for i, line in enumerate(lines):
            if "PORT_LIMITATION" not in line or re.match(r"\s*(use |pub const )", line):
                continue
            start, enclosing, body = next((b for b in reversed(bodies) if b[0] <= i), (0, None, ""))
            tools = set(reach.get(enclosing, ()))
            if "/picard/" in path and module in modules:
                tools.add(modules[module])
            tools |= {t for t in re.findall(r'"(\w+)"', body) if t in declared}
            if not tools:
                # A plain call, not a method or another module's function of the same name.
                call = re.compile(rf"(?<![.\w:]){enclosing}\(")
                for _, caller, text_of in bodies:
                    if caller in reach and call.search(text_of):
                        tools |= reach[caller]
            if not tools:
                own = lowered.get(re.sub(r"(_tool|_runner)$", "", module).replace("_", ""))
                if own:
                    tools.add(own)
            # The condition is the few lines above the site; the message, the lines from it on.
            text_after = re.sub(r"\\\n\s*", "", "\n".join(lines[i:i + 8]).split("PORT_LIMITATION", 1)[1])
            condition = "\n".join(lines[max(start, i - 4):i])
            names = {"--" + n for n in re.findall(r'\(\s*&?\w*parser\w*\s*,\s*"([A-Za-z][\w-]*)"', condition)}
            names |= {"--" + n for n in re.findall(r"--([A-Za-z][\w-]*)", text_after)}
            arguments = sorted({n for n in names for t in tools if n in declared[t]})
            message = (re.findall(r'"((?:[^"\\]|\\.)*)"', text_after) or [""])[0]
            message = re.sub(r"\s+", " ", message)[:200]
            sites.append({"file": path, "function": enclosing, "line": i + 1,
                          "tools": sorted(tools), "arguments": arguments, "message": message})
    return sites


def rust_sources():
    """Repository-relative path -> text of every Rust source under crates/."""
    return {str(p.relative_to(REPO)): p.read_text(errors="replace")
            for p in sorted(CRATES.rglob("*.rs")) if "/target/" not in str(p)}


def picard_rs_tools(inventory, declared):
    """The Picard tools in the inventory that the dump does not declare: picard-rs's own."""
    coverage = json.loads(PICARD_RS.read_text()).get("coverage", {}) if PICARD_RS.exists() else {}
    tools = {}
    for tool in inventory["tools"]:
        if tool["origin"] == "picard" and tool["name"] not in declared:
            tools[tool["name"]] = {"arguments": len(tool["arguments"]),
                                   "coverage": coverage.get(tool["name"])}
    return tools


def classify_all():
    """Every definition's row, the limitation sites, and picard-rs's tools, from the tree alone."""
    decls = declarations()
    raw = json.loads(FIXTURES.read_text())
    rows = []
    for tool in sorted(decls):
        rows.extend(classify_tool(tool, decls[tool], array_of(tool, 2), array_of(tool, 3), raw))
    reach, modules = dispatch(DISPATCH.read_text(), PICARD_DISPATCH.read_text())
    sites = limitation_sites(rust_sources(), reach, modules, decls)
    refused = collections.defaultdict(list)
    for site in sites:
        for tool in site["tools"]:
            for name in site["arguments"]:
                refused[(tool, name)].append(f"{site['file']}:{site['function']}")
    for row in rows:
        row["port_limitation"] = refused.get((row["tool"], row["argument"]), [])
    picard = picard_rs_tools(json.loads(INVENTORY.read_text()), decls)
    return rows, sites, picard


def summary(rows, sites, picard):
    """Totals per class, the limitation sites' attribution, and what is not visible from here."""
    counts = collections.Counter(r["class"] for r in rows)
    declared = sum(v for k, v in counts.items() if k != "not-declared")
    print(f"definitions: {declared} over {len({r['tool'] for r in rows})} tools")
    for key, label in CLASSES.items():
        print(f"  {key:15} {counts.get(key, 0):6}  {label}")
    by = collections.Counter(r["detail"].split(":")[0] if r["class"] == "global-exclude" else
                             r["detail"] for r in rows if r["class"] in ("no-domain", "in-no-list"))
    for detail, n in by.most_common(12):
        print(f"    {n:6}  {detail}")
    print(f"  refused by the port somewhere (overlaps the classes): "
          f"{sum(1 for r in rows if r['port_limitation'])}")
    mapped = sum(1 for s in sites if s["tools"] and s["arguments"])
    tool_only = sum(1 for s in sites if s["tools"] and not s["arguments"])
    print(f"PORT_LIMITATION sites: {len(sites)}: {mapped} to a tool and argument, {tool_only} to a "
          f"tool alone, {len(sites) - mapped - tool_only} unattributed")
    print(f"picard-rs tools not visible here: {len(picard)} tools, "
          f"{sum(t['arguments'] for t in picard.values())} inventory arguments")
    return 0


def self_test():
    """Classification and site attribution, on hand-made inputs."""
    decls = {name: {"hidden": name == "--h", "advanced": False, "plugin": None, "type": "int"}
             for name in ("--a", "--b", "--c", "--d", "--e", "--f", "--g", "--h", "--i", "--j")}
    t2 = {"array": [{"arguments": ["--a=1", "--b=x", "--z=1"]}, {"arguments": ["--a=2", "--b=x"]}],
          "excluded": [
              {"argument": "--c", "source": "default", "held_at": "0", "reason": "only one value available (default)"},
              {"argument": "--d", "source": "fixture", "held_at": "/f", "reason": "only one value available (fixture)"},
              {"argument": "--j", "source": "fixture", "held_at": "<unset>", "reason": "only one value available (fixture)"},
              {"argument": "--e", "source": "none", "held_at": None, "reason": "excluded by the repository: no value is declared for this tool"},
              {"argument": "--f", "source": "none", "held_at": None, "reason": "excluded by the repository: log"},
              {"argument": "--g", "source": "none", "held_at": None, "reason": "free-form string with no default: a fixture must supply the values"},
              {"argument": "--i", "source": "none", "held_at": None, "reason": "deprecated: withdrawn"}]}
    t3 = {"array": [{"arguments": ["--b=x"]}, {"arguments": ["--b=y"]}]}
    raw = {"values": {}, "exclude": {"--f": "log"}, "per_tool": {"T": {
        "--e": [], "$why": ["Intro here. The --e argument is held out because", "of x. Other."]}}}
    got = {r["argument"]: (r["class"], r["detail"]) for r in classify_tool("T", decls, t2, t3, raw)}
    assert got["--a"] == ("varied-t2", "2 values"), got
    assert got["--b"][0] == "varied-t3", got
    assert got["--c"] == ("held-default", "default 0") and got["--d"][0] == "held-fixture", got
    assert got["--j"][0] == "held-default", "a fixture of <unset> is never on a command line"
    assert got["--e"] == ("held-out", "The --e argument is held out because of x."), got
    assert got["--f"] == ("global-exclude", "--f: log"), got
    assert got["--g"] == ("no-domain", "free-form string with no default"), got
    assert got["--h"] == ("in-no-list", "hidden") and got["--i"][0] == "deprecated", got
    assert got["--z"][0] == "not-declared", got
    lib = ('fn run_x(args: &[String]) -> R {\n    let p = parsed("X", args)?;\n'
           '    runners::x_modes(&p, "X")?;\n    runners::x(&p)\n}\n')
    runner = ('pub fn x(parser: &Parser) -> Outcome {\n    if flag(parser, "fast") {\n'
              '        return Err(Thrown::non_user(\n            PORT_LIMITATION,\n'
              '            "--fast is not ported. This message is the port\'s own.",\n        ));\n    }\n'
              '    helper(parser)\n}\n\nfn helper(parser: &Parser) -> Outcome {\n'
              '    Err(Thrown::non_user(PORT_LIMITATION, "no"))\n}\n\nfn shared() {\n'
              '    Thrown::non_user(PORT_LIMITATION, "x")\n}\n')
    reach, modules = dispatch(lib, '"Y" => Some(y_tool::run),')
    assert reach["x"] == {"X"} and reach["x_modes"] == {"X"} and modules == {"y_tool": "Y"}, reach
    sites = limitation_sites({"crates/a/src/runners.rs": runner,
                              "crates/a/src/picard/y_tool.rs": "fn run() {\n PORT_LIMITATION\n}\n"},
                             reach, modules, {"X": {"--fast": {}}, "Y": {}})
    got = {(s["file"].split("/")[-1], s["function"]): (s["tools"], s["arguments"]) for s in sites}
    assert got[("runners.rs", "x")] == (["X"], ["--fast"]), got
    assert got[("runners.rs", "helper")] == (["X"], []), "a helper its runner calls is the runner's"
    assert got[("runners.rs", "shared")] == ([], []), "nothing reaches it: unattributed"
    assert got[("y_tool.rs", "run")] == (["Y"], []), got
    assert [s["message"] for s in sites if s["function"] == "x"] == [
        "--fast is not ported. This message is the port's own."], sites
    print("argument_classes self-test: ok")
    return 0


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--summary", action="store_true", help="totals per class")
    parser.add_argument("--limitations", action="store_true", help="each PORT_LIMITATION site")
    parser.add_argument("--self-test", action="store_true")
    options = parser.parse_args(argv)
    if options.self_test:
        return self_test()
    rows, sites, picard = classify_all()
    if options.summary:
        return summary(rows, sites, picard)
    if options.limitations:
        print("file\tfunction\tline\ttools\targuments\tmessage")
        for s in sites:
            print("\t".join([s["file"], s["function"] or "", str(s["line"]), ",".join(s["tools"]),
                             ",".join(s["arguments"]), s["message"]]))
        return 0
    print("tool\targument\tclass\tdetail\thidden\tplugin\tport_limitation")
    for r in rows:
        print("\t".join([r["tool"], r["argument"], r["class"], r["detail"].replace("\t", " "),
                         "hidden" if r["hidden"] else "", r["plugin"] or "",
                         ",".join(r["port_limitation"])]))
    for tool, t in sorted(picard.items()):
        print(f"{tool}\t*\tpicard-rs\t{t['arguments']} inventory arguments; arrays and corpora "
              f"in picard-rs, not visible here\t\t\t")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
