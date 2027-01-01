#!/usr/bin/env python3
"""Turn `run_array.py`'s summary into a committable measurement.

The runner prints what it found; nothing until now kept the NUMBER, so the dashboard's
argument-coverage column has read `not measured` for every tool in this repository. This runs the
array against both sides and writes `tools/coverage/measured.json`, which the dashboard reads.

What is recorded, per tool:

* `rows`: the array's size at the declared strength;
* `array`: a digest of those rows' arguments. A measurement of other rows than the committed array's
  is not one of that array, and the reports say so (`run_array.on_an_older_array`);
* `rejected`: how many rows the REFERENCE refused. A rejected row is not a failed run: the
  reference refuses a block-compressed input whose output is not a `.tbi`, and reproducing that
  refusal is as much a part of the claim as reproducing an index;
* `distinct_outputs`: how many different outputs the accepted rows produced, which is the number
  that says whether the array is testing anything at all;
* `matched`: rows where the port answered exactly as the reference did, refusals included;
* `share`: `matched / rows`, which is what the dashboard prints.

A t=2 run fills `tools`; any other strength fills its own section (`t3`), one tool at a time, so the
critical path's t=3 arrays can be measured by a sharded job without the t=2 job erasing them. A
shard writes `--fragment` instead of the file, and `--merge` folds the fragments in.

What is NOT recorded is the outputs themselves. A Tribble index carries the last-modified time of
the file it was built from, and the corpus is rebuilt on every run, so two runs of this produce two
sets of digests. The comparison inside one run is exact; a golden of those digests would flake.
"""

import argparse
import atexit
import concurrent.futures
import json
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
RUNNER = REPO / "tools" / "coverage" / "run_array.py"
MEASURED = REPO / "tools" / "coverage" / "measured.json"

SUMMARY = re.compile(
    r"tool=(?P<tool>\S+) t=(?P<t>\d+) rows=(?P<rows>\d+) rejected=(?P<rejected>\d+) "
    r"distinct_outputs=(?P<distinct>\d+) matched=(?P<matched>\d+) share=(?P<share>[\d.]+)"
    r"(?: normalised=(?P<normalised>\S+))?"
)

COMMENT = [
    "Produced by tools/coverage/measure.py from run_array.py's own summary, in the pinned",
    "container on real x86-64. `share` is the fraction of the array's rows on which the port",
    "answered exactly as the reference did, refusals included.",
    "",
    "It is not a byte-identity claim over the argument surface: an array covers PAIRS of argument",
    "values, and `distinct_outputs` says how many of those pairs the corpus can actually observe.",
    "A tool whose accepted rows all produce one output has an array that covers its arguments",
    "without testing them.",
]


def main(argv):
    """Run the array for every named tool and write `measured.json` from their summaries.

    Builds the shared corpus once, trains the scorers or builds the R-enabled port when a named
    tool needs them, runs `run_array.py` per tool (up to `--jobs` side by side), and exits with a
    message if any run fails or prints no summary line. Returns 0.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tool", action="append")
    parser.add_argument("--port", help="the linux/amd64 port binary")
    parser.add_argument("--fragment", help="write this run's tools here instead of measured.json")
    parser.add_argument("--merge", nargs="+", help="fragments to fold into measured.json")
    parser.add_argument("--t", type=int, default=2)
    parser.add_argument(
        "--corpus-dir",
        help="where to write each tool's row-by-row corpus, which is what a divergence is "
        "read from",
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=1,
        help="how many tools to run side by side; each row is still one container at a time",
    )
    options = parser.parse_args(argv)
    if options.merge:
        for path in options.merge:
            fragment = json.loads(Path(path).read_text())
            write(fragment["t"], fragment["tools"])
        return 0
    if not options.tool or not options.port:
        parser.error("--tool and --port are required unless --merge is given")

    # The corpus once for every tool. Each array run used to build its own, which was most of a
    # run's time and the same files every time; the containers mount it read-only, so the tools can
    # share one copy and run side by side.
    # Not a TemporaryDirectory: its teardown raises on the root-owned files the containers write.
    shared = Path(tempfile.mkdtemp(prefix="gatk-coverage-fixtures-"))
    atexit.register(shutil.rmtree, shared, ignore_errors=True)
    sys.path.insert(0, str(RUNNER.parent))
    import run_array

    fixtures = run_array.build_fixtures(shared)
    # Before the tools run side by side, so that no two of them train into the corpus at once.
    if any(run_array.past_the_interpreter(tool) == "python" for tool in options.tool):
        run_array.train_scorers(fixtures)
    if any(run_array.uses_gcnv(tool) for tool in options.tool):
        run_array.build_gcnv(fixtures)
    if any(run_array.past_the_interpreter(tool) == "Rscript" for tool in options.tool):
        run_array.build_port_with_r()

    def measure_one(tool):
        """Run `run_array.py` for one tool and return the completed process."""
        command = [
            sys.executable, str(RUNNER), "--tool", tool,
            "--t", str(options.t), "--port", options.port,
            "--fixtures-dir", str(fixtures),
        ]
        if options.corpus_dir:
            corpus = Path(options.corpus_dir)
            corpus.mkdir(parents=True, exist_ok=True)
            command += ["--corpus", str(corpus / f"{tool}.t{options.t}.txt")]
        return subprocess.run(command, capture_output=True, text=True)

    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, options.jobs)) as pool:
        results = list(pool.map(measure_one, options.tool))

    tools, failed = {}, []
    # In the order the tools were named, whatever order they finished in.
    for tool, result in zip(options.tool, results):
        print(result.stdout[-4000:])
        match = None
        for line in result.stdout.split("\n"):
            found = SUMMARY.match(line.strip())
            if found:
                match = found
        # A run that fails is reported, and the others are still written: one tool's crash used to
        # leave every tool's measurement, the masks that fired included, unwritten.
        if result.returncode != 0 or match is None:
            print(result.stderr[-2000:])
            print(f"::error::the array run failed for {tool}")
            failed.append(tool)
            # The committed entry stands for a t=2 run that failed, so the tool is not dropped.
            committed = json.loads(MEASURED.read_text()).get(section(options.t), {}) if MEASURED.exists() else {}
            if tool in committed and not options.fragment:
                tools[tool] = committed[tool]
            continue
        tools[tool] = {
            "rows": int(match["rows"]),
            "array": run_array.array_digest(tool, options.t),
            "accepted": int(match["rows"]) - int(match["rejected"]),
            "rejected": int(match["rejected"]),
            "distinct_outputs": int(match["distinct"]),
            "matched": int(match["matched"]),
            "t": int(match["t"]),
            "share": float(match["share"]),
            # The declared rewrites (run_array.NORMALISATIONS) that changed something on this run.
            "normalised": [] if match["normalised"] in (None, "none") else match["normalised"].split(","),
        }

    if options.fragment:
        Path(options.fragment).write_text(json.dumps({"t": options.t, "tools": tools}, indent=2) + "\n")
        print(f"wrote {options.fragment}: {len(tools)} tools")
        return gate(tools) or (1 if failed else 0)
    write(options.t, tools)
    print(f"wrote {MEASURED.relative_to(REPO)}: {len(tools)} tools at t={options.t}")
    return gate(tools) or (1 if failed else 0)


def gate(tools):
    """Non-zero when any tool measured here has a row the port did not answer as the reference did.

    Written after the measurement, so the artefact still carries the numbers a red build is read from.
    """
    below = sorted(f"{name} {v['matched']}/{v['rows']}" for name, v in tools.items() if v["matched"] != v["rows"])
    for line in below:
        print(f"::error::covering array below 1.000: {line}")
    return 1 if below else 0


def section(t):
    return "tools" if t == 2 else f"t{t}"


def write(t, tools):
    """t=2 replaces `tools`, the whole run's; another strength updates its own section tool by tool.

    Every other section is kept as committed.
    """
    measured = json.loads(MEASURED.read_text()) if MEASURED.exists() else {}
    measured["$comment"] = COMMENT
    if t == 2:
        measured["tools"] = tools
    else:
        level = measured.setdefault(section(t), {})
        level.update(tools)
        measured[section(t)] = dict(sorted(level.items()))
    MEASURED.write_text(json.dumps(measured, indent=2) + "\n")


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
