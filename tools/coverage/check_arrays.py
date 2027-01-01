#!/usr/bin/env python3
"""Self-check: every committed covering array varies what `fixtures.json` gives its tool, no less,
and has a row for every pair (or triple) the constraints permit.

An array generated without `--fixtures` loses every path, so each of its rows is the same run with
nothing to read: the reference and the port then agree on all of them, and the measurement is empty.

    python3 tools/coverage/check_arrays.py
"""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import covering  # noqa: E402
import domains  # noqa: E402

raw = json.loads((HERE / "fixtures.json").read_text())
values, by_hand, per_tool = domains.load_fixtures(raw)
tools = {tool["name"]: tool for tool in json.loads(Path(covering.INVENTORY).read_text())["tools"]}
stale = []
files = sorted((HERE / "arrays").glob("*.json"))
for path in files:
    array = json.loads(path.read_text())
    name = array["tool"]
    tool = domains.with_hidden(tools[name], per_tool)
    domain, _ = domains.build(
        tool, domains.for_tool(values, per_tool, name), array["numeric_policy"], by_hand
    )
    given = {f"{argument}={value}" for argument in domain for _, value in domain[argument]}
    varied = {argument for row in array["array"] for argument in row["arguments"]}
    if set(array["array"][0]["labels"]) != set(domain) or not varied <= given:
        stale.append(f"{path.name}: {len(given - varied)} values missing, {len(varied - given)} not given")
    elif array["coverage"] < 1:
        stale.append(f"{path.name}: covers {array['tuples_covered']} of {array['tuples_total']}")
print(f"{len(files)} arrays, {len(stale)} not made from fixtures.json or not whole")
if stale:
    print("\n".join(stale))
    print("regenerate: covering.py --tool X --t N --fixtures tools/coverage/fixtures.json --json tools/coverage/arrays/X.tN.json")
    sys.exit(1)
