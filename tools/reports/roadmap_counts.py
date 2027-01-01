#!/usr/bin/env python3
"""Write ROADMAP.md's "Where we are" counts from what the repository commits.

The table used to be typed by hand and fell behind the manifests within days. It is now read from
this repository's manifest and measurements, and from the siblings' summaries the dashboard vendors
(`tools/dashboard/ports/*.json`, at the commit each names), between the `counts:begin` and
`counts:end` markers.

    python3 tools/reports/roadmap_counts.py            # rewrite the block
    python3 tools/reports/roadmap_counts.py --check    # fail if the committed block is stale
"""

import argparse
import collections
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "coverage"))
from run_array import on_an_older_array  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
ROADMAP = REPO / "ROADMAP.md"
BLOCK = re.compile(r"(<!-- counts:begin -->\n).*?(<!-- counts:end -->)", re.S)


def load(path):
    return json.loads((REPO / path).read_text())


def suites(entries):
    status = collections.Counter(s["status"] for s in entries)
    cases = sum(c if isinstance(c := s.get("cases", []), int) else len(c) for s in entries)
    pending = status.get("golden-pending", 0)
    return len(entries), cases, status.get("oracle-backed", 0), pending


def at_one(tools):
    return sum(v["matched"] == v["rows"] for v in tools.values())


def block():
    inventory = load("tools/inventory/generated/inventory.json")
    origin = collections.Counter(t["origin"] for t in inventory["tools"])
    ours = load("tools/conformance/manifest.json")["suites"]
    measured = load("tools/coverage/measured.json")
    t2, t3 = measured.get("tools", {}), measured.get("t3", {})
    # A measurement of other rows than the committed array's says nothing of that array.
    t2_now, t3_now = ({name: v for name, v in level.items() if not on_an_older_array(name, v)} for level in (t2, t3))
    arrays_t3 = len(list((REPO / "tools" / "coverage" / "arrays").glob("*.t3.json")))
    fuzz = load("tools/fuzz/measured.json")["tools"]
    picard = load("tools/dashboard/ports/picard-rs.json")
    htsjdk = load("tools/dashboard/ports/htsjdk-rs.json")

    g_n, g_cases, g_ok, _ = suites(ours)
    p_n, p_cases, p_ok, p_pending = suites(picard["suites"])
    h_n, h_cases, h_ok, _ = suites(htsjdk["suites"])
    t3_text = (f"{len(t3)} measured, {at_one(t3_now)} at 1.000" if t3
               else "none measured yet")
    rows = [
        "| Repo | Scope | State |",
        "|---|---|---|",
        f"| **htsjdk-rs** (vendored at `{htsjdk['commit'][:8]}`) | the I/O and math foundation "
        f"| {h_n} conformance suites over {h_cases} cases, {h_ok} oracle-backed |",
        f"| **picard-rs** (vendored at `{picard['commit'][:8]}`) | {origin['picard']} Picard-origin tools, "
        f"{len(picard['coverage'])} with a covering array | {p_n} suites over {p_cases} cases, {p_ok} "
        f"oracle-backed and {p_pending} golden-pending; t=2 arrays at 1.000: "
        f"{at_one(picard['coverage'])} of {len(picard['coverage'])} |",
        f"| **gatk-rs** | {len(t2)} tools declared ({origin['gatk']} GATK-origin) | {g_n} conformance "
        f"suites over {g_cases} cases, {g_ok} oracle-backed. t=2 arrays at 1.000: {at_one(t2_now)} of "
        f"{len(t2)}. t=3 arrays: {arrays_t3} committed, {t3_text}. Fuzzer: {len(fuzz)} tools, "
        f"{sum(v.get('diverged', 0) for v in fuzz.values())} divergences |",
        "",
        f"Across the three repositories: **{g_ok + p_ok + h_ok} oracle-backed suites**. Inventory: "
        f"**{inventory['counts']['tools']} tools** ({origin['gatk']} GATK-origin, {origin['picard']} "
        f"Picard-origin), ~{inventory['counts']['arguments']:,} arguments.",
        "",
    ]
    return "\n".join(rows)


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    options = parser.parse_args(argv)
    text = ROADMAP.read_text()
    if not BLOCK.search(text):
        raise SystemExit("ROADMAP.md has no counts:begin/counts:end block")
    updated = BLOCK.sub(lambda m: m[1] + block() + m[2], text)
    if options.check:
        if updated != text:
            raise SystemExit("ROADMAP.md's counts are stale: run python3 tools/reports/roadmap_counts.py")
        print("ROADMAP.md counts are current")
        return 0
    ROADMAP.write_text(updated)
    print(f"wrote {ROADMAP.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
