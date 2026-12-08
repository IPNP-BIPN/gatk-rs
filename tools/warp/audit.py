#!/usr/bin/env python3
"""Which WARP tasks would the gatk-rs image refuse? A static reading, nothing is run.

    python3 tools/warp/audit.py WARP_CLONE PORT_TOOLS.txt PIPELINE.wdl [PIPELINE.wdl ...]

Follows each pipeline's imports, reads every task in the files it reaches, and finds the GATK and
Picard tools its command calls: `gatk [--java-options "..."] Tool`, `java ... -jar ...gatk...jar Tool`
and `java ... -jar ...picard...jar Tool`. PORT_TOOLS.txt is one tool name per line, from the port's
`gatk --list`. Prints a Markdown table: task, image, tool, and what the port does with that call.
"""

import re
import sys
from pathlib import Path

# Arguments run over continuation lines: a backslash and a newline count as a space.
GATK = re.compile(r"""\bgatk\b(?:[\s\\]+--java-options[\s\\]+(?:"[^"]*"|'[^']*'|\S+))?[\s\\]+([A-Z]\w+)""")
JAR = re.compile(r"-jar[\s\\]+\S*?(gatk|picard)\S*?\.jar[\s\\]+([A-Z]\w+)", re.I)


def reachable(path, seen):
    if path in seen:
        return
    seen.add(path)
    for target in re.findall(r'^import\s+"([^"]+)"', path.read_text(), re.M):
        if not target.startswith("http"):
            reachable((path.parent / target).resolve(), seen)


def tasks(text):
    for match in re.finditer(r"^\s*task\s+(\w+)\s*\{", text, re.M):
        depth, i = 1, match.end()
        while depth and i < len(text):
            depth += {"{": 1, "}": -1}.get(text[i], 0)
            i += 1
        yield match.group(1), text[match.end():i]


def main(warp, port_tools, *pipelines):
    port = set(Path(port_tools).read_text().split())
    files = set()
    for pipeline in pipelines:
        reachable(Path(pipeline).resolve(), files)
    rows = []
    for path in sorted(files):
        for name, body in tasks(path.read_text()):
            docker = re.search(r'String\s+\w*docker\w*\s*=\s*"([^"]+)"', body)
            calls = [("gatk", t) for t in GATK.findall(body)] + [(k.lower(), t) for k, t in JAR.findall(body)]
            for how, tool in dict.fromkeys(calls):
                if tool not in port:
                    verdict = "refused: not a tool of the port"
                elif how == "picard":
                    verdict = "in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md)"
                elif how == "gatk" and "-jar" not in body:
                    verdict = "in the port, same command line"
                else:
                    verdict = "in the port, but `java -jar gatk.jar` must become `gatk`"
                rows.append((Path(path).relative_to(Path(warp).resolve()).as_posix(), name,
                             docker.group(1) if docker else "(set by the caller)", tool, verdict))
    print("| WDL | Task | Image | Tool | Port |\n|---|---|---|---|---|")
    for row in rows:
        print("| " + " | ".join(row) + " |")
    refused = sorted({r[3] for r in rows if r[4].startswith("refused")})
    print(f"\n{len(rows)} calls in {len({r[:2] for r in rows})} tasks; refused tools: {', '.join(refused) or 'none'}")
    return 0


if __name__ == "__main__":
    if len(sys.argv) < 4:
        raise SystemExit(__doc__)
    sys.exit(main(*sys.argv[1:]))
