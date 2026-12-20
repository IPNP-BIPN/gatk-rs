#!/usr/bin/env python3
"""Map every Java class of GATK, Picard and htsjdk to the Rust modules that port it.

Nothing here is written by hand. Three committed sources are read, at named refs, so the map can be
regenerated and checked:

* the Java class universe, from the reference clones at their pinned tags (`src/main/java`, one
  top-level class per file);
* which class a Rust file ports, from the citations docs/COMMENTING.md asks every file to carry: a
  fully qualified name anywhere in a comment, or a class name in backticks (`LoglessPairHMM`,
  `ReadUtils.getStart`). A `//!` module doc is the strongest evidence, a `///` item doc the next,
  an inline `//` the weakest;
* which conformance suites exercise a class, from each repository's `tools/conformance/manifest.json`:
  the tools a suite runs, and the classes its Java dump imports.

A simple name that several Java classes share (`Utils`, `ReadFilter`) is resolved by a package the
same Rust file names, then by the project the Rust repository ports; what is still ambiguous is
listed apart rather than guessed.

    python3 tools/traceability/generate.py           # writes docs/traceability.{md,json}
    python3 tools/traceability/generate.py --check   # fails if the committed files are stale

The sibling checkouts default to the folders beside this repository; CI passes them explicitly.
"""

import argparse
import collections
import json
import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
JAVA = {  # project -> (default clone, pinned tag)
    "gatk": ("../gatk", "4.7.0.0"),
    "picard": ("../picard", "3.5.0"),
    "htsjdk": ("../htsjdk", "5.0.0"),
}
RUST = {  # Rust repository -> (default checkout, the Java project it ports first)
    "gatk-rs": (".", "gatk"),
    "picard-rs": ("../picard-rs", "picard"),
    "htsjdk-rs": ("../htsjdk-rs", "htsjdk"),
}
FQN = re.compile(r"\b((?:org\.broadinstitute|picard|htsjdk)(?:\.[A-Za-z_]\w*)+)")
TICKED = re.compile(r"`([^`\n]+)`")
LEAD = re.compile(r"[A-Z][A-Za-z0-9_]*")
STRENGTH = {"header": 4, "module": 3, "item": 2, "inline": 1}


def git(repo, *args):
    return subprocess.run(
        ["git", "-C", str(repo), *args], check=True, capture_output=True, text=True
    ).stdout


def read_blobs(repo, ref, paths):
    """`paths`' contents at `ref`, in one `git cat-file --batch`."""
    if not paths:
        return {}
    proc = subprocess.run(
        ["git", "-C", str(repo), "cat-file", "--batch"],
        input="".join(f"{ref}:{p}\n" for p in paths).encode(),
        capture_output=True,
        check=True,
    )
    out, at, blobs = proc.stdout, 0, {}
    for path in paths:
        header_end = out.index(b"\n", at)
        header = out[at:header_end].split()
        if header[-1] == b"missing":
            at = header_end + 1
            continue
        size = int(header[2])
        blobs[path] = out[header_end + 1 : header_end + 1 + size].decode("utf-8", "replace")
        at = header_end + 1 + size + 1
    return blobs


def java_universe(clones):
    """{fqn: project} for every top-level main class at the pinned tags."""
    classes = {}
    for project, (clone, tag) in clones.items():
        for path in git(clone, "ls-tree", "-r", "--name-only", tag, "--", "src/main/java").split():
            if path.endswith(".java") and not path.endswith("package-info.java"):
                classes[path[len("src/main/java/") : -5].replace("/", ".")] = project
    return classes


def comment_kind(line):
    s = line.lstrip()
    if s.startswith("//!"):
        return "module", s[3:]
    if s.startswith("///"):
        return "item", s[3:]
    if s.startswith("//"):
        return "inline", s[2:]
    return None, None


def to_class(fqn, classes):
    """The top-level class a dotted name falls in (`a.b.Outer.Inner.method` -> `a.b.Outer`)."""
    parts = fqn.split(".")
    for end in range(len(parts), 0, -1):
        if ".".join(parts[:end]) in classes:
            return ".".join(parts[:end])
    return None


def cite(rust_files, classes, own_project):
    """[(class, module path, kind)] and [(simple name, candidates, module path)] for one repo."""
    by_simple = collections.defaultdict(list)
    for fqn in classes:
        by_simple[fqn.rsplit(".", 1)[1]].append(fqn)
    found, ambiguous = [], []
    for path, text in rust_files.items():
        packages, mentions, header = set(), [], True
        for line in text.splitlines():
            kind, body = comment_kind(line)
            if kind is None:
                continue
            # The module doc's first paragraph says what the file ports; the rest names neighbours.
            if kind == "module" and header:
                if not body.strip():
                    header = False
                else:
                    kind = "header"
            for name in FQN.findall(body):
                cls = to_class(name, classes)
                if cls:
                    mentions.append(("fqn", cls, kind))
                else:  # a package, which disambiguates simple names below
                    packages.add(name)
            for span in TICKED.findall(body):
                lead = LEAD.match(span.strip())
                if lead and lead.group(0) in by_simple:
                    mentions.append(("simple", lead.group(0), kind))
        for how, name, kind in mentions:
            if how == "fqn":
                packages.add(name.rsplit(".", 1)[0])
        for how, name, kind in mentions:
            if how == "fqn":
                found.append((name, path, kind))
                continue
            candidates = by_simple[name]
            if len(candidates) > 1:
                candidates = [c for c in candidates if c.rsplit(".", 1)[0] in packages] or candidates
            if len(candidates) > 1:
                candidates = [c for c in candidates if classes[c] == own_project] or candidates
            if len(candidates) == 1:
                found.append((candidates[0], path, kind))
            else:
                ambiguous.append((name, tuple(sorted(candidates)), path))
    return found, ambiguous


def suites_of(repo, ref, classes, tools_by_name):
    """{class: {suite id}} from one repository's manifest at `ref`."""
    manifest = json.loads(read_blobs(repo, ref, ["tools/conformance/manifest.json"])[
        "tools/conformance/manifest.json"])
    dumps = {
        (s["harness"], c["dump"]): f"{s['harness']}/{c['dump']}.java"
        for s in manifest["suites"] for c in s["cases"] if s.get("harness")
    }
    sources = read_blobs(repo, ref, sorted(set(dumps.values())))
    exercised = collections.defaultdict(set)
    for suite in manifest["suites"]:
        for tool in suite.get("tools") or []:
            cls = tools_by_name.get(tool)
            if cls:
                exercised[cls].add(suite["id"])
        for case in suite["cases"]:
            source = sources.get(dumps.get((suite.get("harness"), case["dump"]), ""), "")
            for name in re.findall(r"^import\s+(?:static\s+)?([\w.]+)\s*;", source, re.M):
                cls = to_class(name, classes)
                if cls:
                    exercised[cls].add(suite["id"])
    return exercised, len(manifest["suites"])


def build(args):
    clones = {p: (Path(getattr(args, p)), JAVA[p][1]) for p in JAVA}
    rust = {r: (Path(getattr(args, r.replace("-", "_"))), RUST[r][1]) for r in RUST}
    classes = java_universe(clones)
    inventory = json.loads((REPO / "tools/inventory/generated/inventory.json").read_text())
    tools_by_name = {}
    for key in ("tools", "read_filters", "annotations"):
        for entry in inventory.get(key, []):
            if entry.get("class") in classes:
                tools_by_name[entry["name"]] = entry["class"]
    # Picard's suites name tools that GATK's inventory bundles; any other name is a simple class name.
    for fqn in classes:
        tools_by_name.setdefault(fqn.rsplit(".", 1)[1], fqn)

    ports = collections.defaultdict(lambda: collections.defaultdict(lambda: {"kind": None, "n": 0}))
    ambiguous, suites, suite_totals = [], collections.defaultdict(set), {}
    for name, (checkout, own) in rust.items():
        ref = args.ref if name == "gatk-rs" else args.sibling_ref
        paths = [
            p for p in git(checkout, "ls-tree", "-r", "--name-only", ref, "--", "crates").split()
            if p.endswith(".rs") and "/src/" in p
        ]
        found, amb = cite(read_blobs(checkout, ref, paths), classes, own)
        for cls, path, kind in found:
            entry = ports[cls][f"{name}:{path}"]
            entry["n"] += 1
            if entry["kind"] is None or STRENGTH[kind] > STRENGTH[entry["kind"]]:
                entry["kind"] = kind
        ambiguous += [(n, c, f"{name}:{p}") for n, c, p in amb]
        exercised, suite_totals[name] = suites_of(checkout, ref, classes, tools_by_name)
        for cls, ids in exercised.items():
            suites[cls] |= {f"{name}:{i}" for i in ids}

    tool_classes = {e["class"] for e in inventory.get("tools", [])}
    out = {
        "generated_by": "tools/traceability/generate.py",
        "java": {p: {"tag": t} for p, (_, t) in clones.items()},
        # No commit is recorded: it would make every commit stale the map, mapping changed or not.
        "rust": {r: {"suites": suite_totals[r]} for r in rust},
        "classes": {},
        "ambiguous": collections.Counter(),
    }
    for fqn in sorted(classes):
        modules = ports.get(fqn, {})
        # A module that only mentions the class in passing is not a port of it.
        strong = {m: v for m, v in modules.items() if v["kind"] != "inline"}
        out["classes"][fqn] = {
            "project": classes[fqn],
            "tool": fqn in tool_classes,
            "modules": {
                m: strong[m]["kind"]
                for m in sorted(strong, key=lambda m: (-STRENGTH[strong[m]["kind"]], m))
            },
            "mentioned_in": sorted(set(modules) - set(strong)),
            "suites": sorted(suites.get(fqn, ())),
        }
    for name, candidates, where in ambiguous:
        out["ambiguous"][f"{name} -> {' | '.join(candidates)}"] += 1
    out["ambiguous"] = dict(sorted(out["ambiguous"].items(), key=lambda kv: (-kv[1], kv[0])))
    for project in JAVA:
        rows = [c for c in out["classes"].values() if c["project"] == project]
        out["java"][project].update(
            classes=len(rows),
            ported=sum(1 for c in rows if c["modules"]),
            headed=sum(1 for c in rows if "header" in c["modules"].values()),
            with_suites=sum(1 for c in rows if c["suites"]),
            tools=sum(1 for c in rows if c["tool"]),
            tools_ported=sum(1 for c in rows if c["tool"] and c["modules"]),
        )
    return out


def markdown(data):
    lines = [
        "# Traceability: Java class to Rust module",
        "",
        "Generated by `tools/traceability/generate.py` from the Java clones at their pinned tags, the",
        "Rust sources' own citations (docs/COMMENTING.md) and the conformance manifests. Do not edit",
        "by hand; `--check` fails when this file is stale. The full map, with every module and suite,",
        "is `docs/traceability.json`.",
        "",
        "A class counts as **ported** when a Rust file cites it in a `//!` module doc or a `///` item",
        "doc. A citation in an inline `//` comment only is listed under `mentioned_in` in the JSON and",
        "does not count. **Suites** are the conformance suites that run the class as a tool or whose",
        "Java dump imports it.",
        "",
        "**Named first** means the class is cited in the first paragraph of a file's module doc, the",
        "paragraph that says what the file ports; those files are listed first.",
        "",
        "| Java project | tag | classes | ported | named first | with a suite | tools | tools ported |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for p, v in data["java"].items():
        lines.append(
            f"| {p} | {v['tag']} | {v['classes']} | {v['ported']} | {v['headed']} | {v['with_suites']} "
            f"| {v['tools']} | {v['tools_ported']} |"
        )
    for project in data["java"]:
        lines += ["", f"## {project}", ""]
        packages = collections.defaultdict(list)
        for fqn, c in data["classes"].items():
            if c["project"] == project:
                packages[fqn.rsplit(".", 1)[0]].append((fqn.rsplit(".", 1)[1], c))
        for package in sorted(packages):
            mapped = [(n, c) for n, c in packages[package] if c["modules"]]
            unmapped = [n for n, c in packages[package] if not c["modules"]]
            lines += [f"### `{package}`", ""]
            if mapped:
                lines += ["| class | Rust module | suites |", "|---|---|---|"]
                for name, c in mapped:
                    mods = ", ".join(f"`{m}`" for m in list(c["modules"])[:3])
                    if len(c["modules"]) > 3:
                        mods += f" +{len(c['modules']) - 3}"
                    suites = ", ".join(s.split(":", 1)[1] for s in c["suites"][:3])
                    if len(c["suites"]) > 3:
                        suites += f" +{len(c['suites']) - 3}"
                    lines.append(f"| `{name}`{' (tool)' if c['tool'] else ''} | {mods} | {suites} |")
                lines.append("")
            if unmapped:
                lines += [f"Unmapped ({len(unmapped)}): " + ", ".join(sorted(unmapped)), ""]
    lines += [
        "## Ambiguous citations",
        "",
        "A backticked simple name that more than one Java class carries, with no package in the same",
        "file to tell them apart. Not counted above. Fix by citing the fully qualified name.",
        "",
    ]
    lines += [f"- `{k}` ({n})" for k, n in data["ambiguous"].items()] or ["None."]
    return "\n".join(lines) + "\n"


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for p, (default, _) in JAVA.items():
        ap.add_argument(f"--{p}", default=str((REPO / default).resolve()), help=f"{p} Java clone")
    for r, (default, _) in RUST.items():
        ap.add_argument(f"--{r}", default=str((REPO / default).resolve()), help=f"{r} checkout")
    ap.add_argument("--ref", default="HEAD", help="ref read in this repository")
    ap.add_argument("--sibling-ref", default="origin/main", help="ref read in picard-rs and htsjdk-rs")
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args(argv)
    data = build(args)
    targets = {
        REPO / "docs/traceability.json": json.dumps(data, indent=1) + "\n",
        REPO / "docs/traceability.md": markdown(data),
    }
    if args.check:
        stale = [str(p.relative_to(REPO)) for p, t in targets.items()
                 if not p.exists() or p.read_text() != t]
        if stale:
            print("stale: " + ", ".join(stale) + "; run tools/traceability/generate.py")
            return 1
        return 0
    for path, text in targets.items():
        path.write_text(text)
    for p, v in data["java"].items():
        print(f"{p} {v['tag']}: {v['ported']}/{v['classes']} classes ported, "
              f"{v['with_suites']} with a suite, {v['tools_ported']}/{v['tools']} tools")
    print(f"ambiguous citations: {sum(data['ambiguous'].values())}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
