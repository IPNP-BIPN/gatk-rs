#!/usr/bin/env python3
"""Measure what the port costs against the reference, on rows it is already proven identical on.

    python3 tools/speed/bench.py --port target/release/gatk-rs --out speed.json
    python3 tools/speed/bench.py --port target/release/gatk-rs --tool CountReads --tool FlagStat
    python3 tools/speed/bench.py --merge shard-*.json --out speed.json
    python3 tools/speed/bench.py --compare first.json second.json

Milestone S, S.1 (#108). The conformance harness says what the port PRODUCES; this says what it
COSTS, and it holds itself to the same rules:

* **No row without a golden.** A tool is measured only if its covering array is at share 1.000 in
  `tools/coverage/measured.json`, and only on a row that, in THIS run, the reference accepts and
  the port answers byte for byte (through `run_array.py`'s own comparison). A tool with no such row
  gets no number, and the output says why. A benchmark cannot drift onto an easier case than the
  correctness claim covers, because it runs the correctness claim's own inputs: the corpus is
  `MakeFixtures.java`'s.
* **Both sides in the same container.** The port runs inside the pinned image at the same paths,
  as it does for the arrays, so the comparison is linux/amd64 against linux/amd64 over the same
  mounted files. The timing happens inside the container (`timer.py`), so the container's own start
  is outside both numbers; it is measured once on the host and stated beside them, not subtracted.
* **Three numbers, not one.** Wall clock, CPU time and peak RSS per run, because wall clock alone
  hides a port that wins by using four cores where the reference used one.
* **Cold separately from steady state.** A cold run is one process per invocation, which is how
  GATK is most often run and where the JVM pays class loading and JIT warm-up. The steady state is
  the reference's tool run repeatedly in one JVM (`Steady.java`), median of the second half. The
  port has no JIT and nothing to warm: its steady state is its cold run, and the output says so
  rather than inventing a second number.
* **A ratio, not a time.** `port / oracle`, per row, on one host in one session. Seconds on one
  machine say nothing about another; the ratio travels.
* **Its own noise floor.** Each repetition pairs one run of each side, so each tool has as many
  ratios as repetitions; their spread is the tool's noise, and the run's noise floor is the
  90th percentile of those spreads. `--compare` reads two runs and says how far each ratio moved,
  which is the check that a regression can be told from noise.
"""

import argparse
import json
import math
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
import zipfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SPEED = REPO / "tools" / "speed"
sys.path.insert(0, str(REPO / "tools" / "coverage"))
import run_array  # noqa: E402  (the array runner is the one place rows become command lines)

MEASURED = REPO / "tools" / "coverage" / "measured.json"


def proven_tools():
    """Every tool whose array the port matches on every row, in name order."""
    tools = json.loads(MEASURED.read_text())["tools"]
    return sorted(
        name
        for name, entry in tools.items()
        if entry.get("share") == 1.0 and (run_array.ARRAYS / f"{name}.t{entry['t']}.json").exists()
    )


def median(values):
    return statistics.median(values) if values else None


def spread(values):
    """(max - min) / median: how far apart the repetitions landed, as a fraction."""
    if len(values) < 2:
        return None
    middle = statistics.median(values)
    return (max(values) - min(values)) / middle if middle else None


def ratio(a, b):
    return a / b if a is not None and b else None


def compile_steady(workdir):
    """`Steady.java` against the reference's classpath, once per run, inside the container."""
    classes = workdir / "steady"
    classes.mkdir(exist_ok=True)
    result = subprocess.run(
        [
            "docker", "run", "--rm", "--platform", run_array.PLATFORM,
            "-v", f"{SPEED}:/harness:ro",
            "-v", f"{classes}:/out",
            "-w", "/work", run_array.IMAGE,
            'javac -cp "$ORACLE_CP" -d /out /harness/Steady.java',
        ],
        capture_output=True,
        text=True,
    )
    if result.returncode != 0:
        print(result.stderr[-2000:])
        raise SystemExit("could not compile Steady.java")
    return classes


def container_overhead(samples):
    """What `docker run --rm <image> true` costs on this host, which neither side's number holds."""
    times = []
    for _ in range(samples):
        start = time.perf_counter()
        subprocess.run(
            ["docker", "run", "--rm", "--platform", run_array.PLATFORM, run_array.IMAGE, "true"],
            capture_output=True,
        )
        times.append(time.perf_counter() - start)
    return {"samples": samples, "median_wall": median(times), "spread": spread(times)}


def proven_row(tool, array, workdir, port, max_probe):
    """The first row the reference accepts and the port answers identically, or why there is none.

    `run_array.py`'s comparison, unchanged, decides "identically": the same canonicalisation the
    share was measured with, so a row timed here is a row the claim covers.
    """
    held = array.get("excluded", [])
    positional = run_array.positional_values(tool)
    tagged = run_array.tagged_arguments(tool)
    lists = run_array.list_arguments(tool)
    keep_output = run_array.output_on_failure(tool)
    probed = 0
    for row in array["array"]:
        args = run_array.row_arguments(row, held)
        code, text, error = run_array.run_oracle(tool, args, workdir, positional, tagged, lists)
        if code != 0:
            continue
        probed += 1
        reference = run_array.outcome(code, text, error, keep_output)
        port_code, port_text, port_error = run_array.run_port(
            port, tool, args, workdir, positional, tagged, lists
        )
        if run_array.outcome(port_code, port_text, port_error, keep_output) == reference:
            cli = " ".join(run_array.as_cli(args, positional, tagged, lists))
            return {"row": row["row"], "arguments": args, "cli": cli}, None
        if probed >= max_probe:
            return None, f"none of the first {probed} accepted rows matched in this run"
    if probed == 0:
        return None, "the reference accepts no row of the array"
    return None, f"none of the {probed} accepted rows matched in this run"


def time_tool(tool, row, workdir, port, classes, reps, iterations, timeout):
    """Run `timer.py` once in the container over the chosen row, and summarise what it measured."""
    spec_dir = workdir / "spec"
    spec_dir.mkdir(exist_ok=True)
    binary = Path(port).resolve()
    java = f"java {run_array.JAVA_OPENS}"
    # A tool that runs python runs both sides in the Broad image, and one that runs R runs the port in
    # an image of its own, as their arrays do. The steady loop is compiled against the pinned image's
    # classpath, so there it is not measured.
    past = run_array.past_the_interpreter(tool)
    loader = "/work/glibc/ld-linux-x86-64.so.2 --library-path /work/glibc " if past == "python" else ""
    iterations = 0 if past else iterations
    spec = {
        "reps": reps,
        "timeout": timeout,
        "iterations": iterations,
        "oracle": f'{java} -cp "$ORACLE_CP" org.broadinstitute.hellbender.Main {tool} {row["cli"]}',
        "port": f"{loader}/work/port-binary/{binary.name} {tool} {row['cli']}",
        "steady": (
            f'{java} -cp "/work/steady:$ORACLE_CP" Steady {iterations} @REPORT@ {tool} {row["cli"]}'
            if iterations
            else None
        ),
    }
    out_dir = workdir / "out"
    out_dir.mkdir(exist_ok=True)
    fixtures = run_array.fixtures_of(workdir)
    timer = "python3 /harness/timer.py /work/spec/spec.json"
    containers = [([run_array.IMAGE, timer], ["oracle", "port"])]
    if past:
        broad = [
            "-v", f"{run_array.port_glibc(workdir)}:/work/glibc:ro",
            "-e", f"ORACLE_CP={run_array.BROAD['classpath']}",
            "-e", f"NPY_DISABLE_CPU_FEATURES={run_array.NUMPY_WITHOUT_AVX512}",
            "--entrypoint", "sh", run_array.BROAD["image"], "-c",
            f"{run_array.ENVIRONMENT if run_array.environment(tool) else ''}{timer}",
        ]
        containers = [(broad, ["oracle", "port"])]
        if past == "Rscript":
            containers = [(broad, ["oracle"]), ([run_array.PORT_WITH_R, timer], ["port"])]
    raw = None
    for image, sides in containers:
        (spec_dir / "spec.json").write_text(json.dumps(spec | {"sides": sides}))
        result = subprocess.run(
            [
                "docker", "run", "--rm", "--platform", run_array.PLATFORM,
                "-v", f"{fixtures}:/work/fixtures:ro",
                "-v", f"{out_dir}:/work/out",
                "-v", f"{binary.parent}:/work/port-binary:ro",
                "-v", f"{classes}:/work/steady:ro",
                "-v", f"{spec_dir}:/work/spec:ro",
                "-v", f"{SPEED}:/harness:ro",
                *run_array.frozen_environment(run_array.environment(tool), fixtures),
                "-w", "/work", *image,
            ],
            capture_output=True,
            text=True,
        )
        if result.returncode != 0:
            return None, f"timer failed: {(result.stderr or result.stdout).strip()[-300:]}"
        part = json.loads(result.stdout.strip().splitlines()[-1])
        raw = raw or part
        raw["cold"].update({side: part["cold"][side] for side in sides})
    return summarise(raw), None


def summarise(raw):
    """Medians over repetitions one onwards, the paired ratios, and the reference's steady state."""
    cold = raw["cold"]
    failed = [
        side for side in ("oracle", "port") if any(run["exit"] != 0 for run in cold[side])
    ]
    oracle, port = cold["oracle"][1:], cold["port"][1:]

    def side(runs):
        return {
            "wall": median([r["wall"] for r in runs]),
            "cpu": median([r["cpu"] for r in runs]),
            "rss_kib": median([r["rss_kib"] for r in runs]),
            "tree_rss_kib": median([r.get("tree_rss_kib") for r in runs if r.get("tree_rss_kib")]),
            "wall_spread": spread([r["wall"] for r in runs]),
        }

    paired = [p["wall"] / o["wall"] for o, p in zip(oracle, port) if o["wall"]]
    summary = {
        "oracle_cold": side(oracle),
        "port": side(port),
        "ratio_cold_wall": median(paired),
        "ratio_cold_cpu": ratio(side(port)["cpu"], side(oracle)["cpu"]),
        "ratio_rss": ratio(side(port)["rss_kib"], side(oracle)["rss_kib"]),
        "ratio_tree_rss": ratio(side(port)["tree_rss_kib"], side(oracle)["tree_rss_kib"]),
        "ratio_spread": spread(paired),
        "failed_runs": failed,
        "host": raw["host"],
        "raw": raw,
    }
    steady = raw.get("steady")
    if steady:
        loop = steady["iterations"]
        complete = len(loop) == steady["requested"] and all(i["status"] == "ok" for i in loop)
        if complete:
            warm = loop[len(loop) // 2:]
            summary["oracle_steady"] = {
                "wall": median([i["wall"] for i in warm]),
                "cpu": median([i["cpu"] for i in warm]),
                "first_wall": loop[0]["wall"],
                "iterations": len(loop),
                "wall_spread": spread([i["wall"] for i in warm]),
            }
            summary["ratio_steady_wall"] = ratio(
                summary["port"]["wall"], summary["oracle_steady"]["wall"]
            )
            # The two sides are not paired here, one being a loop and the other separate
            # processes, so the ratio's spread is bounded by the sum of the two spreads.
            if None not in (summary["oracle_steady"]["wall_spread"], summary["port"]["wall_spread"]):
                summary["ratio_steady_spread"] = (
                    summary["oracle_steady"]["wall_spread"] + summary["port"]["wall_spread"]
                )
        else:
            stopped = next((i["status"] for i in loop if i["status"] != "ok"), "no report")
            summary["oracle_steady"] = None
            summary["steady_unavailable"] = (
                f"the in-process loop stopped after {len(loop)} of {steady['requested']}: {stopped}"
            )
    return summary


def percentile(values, fraction):
    values = sorted(v for v in values if v is not None)
    if not values:
        return None
    return values[min(len(values) - 1, math.ceil(fraction * len(values)) - 1)]


def finish(document):
    """The run-level numbers that only exist once every tool is in."""
    measured = [e for e in document["tools"].values() if e.get("ratio_cold_wall") is not None]
    document["noise_floor"] = percentile([e["ratio_spread"] for e in measured], 0.9)
    document["noise_floor_steady"] = percentile(
        [e.get("ratio_steady_spread") for e in measured], 0.9
    )
    document["measured"] = len(measured)
    return document


def table(document):
    print(f"\n{'tool':44} {'cold':>7} {'steady':>7} {'cpu':>7} {'rss':>7} {'tree':>7} {'noise':>6}")
    for tool, entry in sorted(document["tools"].items()):
        if entry.get("ratio_cold_wall") is None:
            print(f"{tool:44} not measured: {entry.get('reason')}")
            continue

        def fmt(value):
            return f"{value:7.3f}" if value is not None else "      -"

        print(
            f"{tool:44} {fmt(entry['ratio_cold_wall'])} {fmt(entry.get('ratio_steady_wall'))} "
            f"{fmt(entry['ratio_cold_cpu'])} {fmt(entry['ratio_rss'])} {fmt(entry.get('ratio_tree_rss'))} "
            f"{fmt(entry['ratio_spread'])[1:]}"
        )
    print(
        f"\n{document['measured']} tools measured; ratios are port / reference; "
        f"noise floor (90th percentile of per-tool spread): cold {fmt_share(document['noise_floor'])}, "
        f"steady {fmt_share(document['noise_floor_steady'])}"
    )
    overhead = document.get("container_overhead") or {}
    if overhead.get("median_wall") is not None:
        print(f"container start, in neither number: {overhead['median_wall']:.3f}s median")


def fmt_share(value):
    return f"{value:.1%}" if value is not None else "-"


def merge(paths, out):
    document = {"tools": {}, "shards": []}
    for path in paths:
        part = json.loads(Path(path).read_text())
        if "steps" in part:
            document.setdefault("steps", {}).update(part["steps"])
            for key in ("scale", "commit", "host"):
                document.setdefault(key, part.get(key))
            continue
        document["tools"].update(part["tools"])
        document["shards"].append(
            {key: part.get(key) for key in ("host", "container_overhead", "reps", "iterations")}
        )
        for key in ("reps", "iterations", "commit"):
            document.setdefault(key, part.get(key))
    if "steps" in document:
        del document["tools"], document["shards"]
        Path(out).write_text(json.dumps(document, indent=1, sort_keys=True) + "\n")
        scale_table(document)
        return 0
    finish(document)
    Path(out).write_text(json.dumps(document, indent=1, sort_keys=True) + "\n")
    table(document)
    return 0


def compare(first, second):
    """How far each tool's ratio moved between two runs, against the noise each run claims."""
    a = json.loads(Path(first).read_text())["tools"]
    b = json.loads(Path(second).read_text())["tools"]
    for key in ("ratio_cold_wall", "ratio_steady_wall"):
        drifts = []
        print(f"\n{key:44} {'first':>7} {'second':>7} {'moved':>7}")
        for tool in sorted(set(a) & set(b)):
            ra, rb = a[tool].get(key), b[tool].get(key)
            if ra is None or rb is None:
                continue
            moved = abs(rb - ra) / ra
            drifts.append(moved)
            print(f"{tool:44} {ra:7.3f} {rb:7.3f} {moved:7.1%}")
        if drifts:
            print(
                f"{len(drifts)} tools: median move {statistics.median(drifts):.1%}, "
                f"90th percentile {percentile(drifts, 0.9):.1%}, largest {max(drifts):.1%}"
            )
    return 0


SCALE = SPEED / "scale.json"
# The masks the comparison applies to a whole output directory, applied here one file at a time.
SCALE_TEXT = (".vcf", ".vcf.gz", ".tsv", ".table", ".metrics", ".interval_list", ".seg", ".tranches",
              ".recal", ".param", ".stats", ".hdf5")


def scale_steps(names):
    spec = json.loads(SCALE.read_text())
    steps = spec["steps"]
    unknown = set(names or ()) - {s["name"] for s in steps}
    if unknown:
        raise SystemExit(f"no such step in scale.json: {', '.join(sorted(unknown))}")
    return [s for s in steps if not names or s["name"] in names]


def plan(names):
    """`group/step` for every step, or only for `names` and the steps they need."""
    steps = {s["name"]: s for s in scale_steps(None)}
    wanted = {s["name"] for s in scale_steps(names)}
    for name in reversed(steps):  # what a step needs comes before it
        if name in wanted:
            wanted.update(steps[name]["needs"])
    return " ".join(f"{s['group']}/{name}" for name, s in steps.items() if name in wanted)


def scale_command(step, side, port, threads):
    """One side's command line, with the step's placeholders resolved inside the container.

    A step runs the tool `tool` names, else the tool its name is; two steps of one tool (a BAM and
    a CRAM input, say) differ by name only.
    """
    args = placed(step["args"], threads)
    tool = step.get("tool", step["name"])
    if side == "oracle":
        heap = json.loads(SCALE.read_text()).get("java_options", "")
        java = f"java {run_array.JAVA_OPENS} {heap} {step.get('java_options', '')}".strip()
        return f'{java} -cp "$ORACLE_CP" org.broadinstitute.hellbender.Main {tool} {args}'
    in_broad = step.get("image") == "broad" and run_array.past_the_interpreter(tool) != "Rscript"
    loader = "/work/glibc/ld-linux-x86-64.so.2 --library-path /work/glibc " if in_broad else ""
    return f"{loader}/work/port-binary/{Path(port).name} {tool} {args}"


def placed(text, threads):
    """A step's `args` or `prepare` with its placeholders resolved inside the container."""
    return text.format(data="/work/data", out="/work/out", prep="/work/prep", threads=threads, **{"in": "/work/in"})


def inventory():
    """Every tool the port answers to: one covering array each, Picard's included."""
    arrays = run_array.ARRAYS
    names = {p.name.split(".")[0] for p in arrays.glob("*.t*.json")}
    names |= {p.name.split(".")[0] for p in (arrays / "picard").glob("*.t*.json")}
    # Picard's MarkDuplicates runs through picard-rs and has no array here.
    return names | {"MarkDuplicates"}


def check_catalogue():
    """Every tool is a step or carries a written reason; a step names a known tool and step."""
    spec = json.loads(SCALE.read_text())
    steps, reasons = spec["steps"], spec["not_measured"]
    names = [s["name"] for s in steps]
    tools = {s.get("tool", s["name"]) for s in steps}
    known = inventory()
    problems = []
    problems += [f"{t}: neither a step nor a reason" for t in sorted(known - tools - set(reasons))]
    problems += [f"{t}: both a step and a reason" for t in sorted(tools & set(reasons))]
    problems += [f"{t}: not a tool of the port" for t in sorted((tools | set(reasons)) - known)]
    problems += [f"{n}: two steps of that name" for n in sorted({n for n in names if names.count(n) > 1})]
    for index, step in enumerate(steps):
        for need in step["needs"]:
            if need not in names[:index]:
                problems.append(f"{step['name']}: needs {need}, which is not an earlier step")
    if problems:
        raise SystemExit("scale.json is incomplete:\n  " + "\n  ".join(problems))
    return len(tools), len(reasons)


def time_step(step, options, budget=None, port_at=None):
    """Both sides of one step in the pinned container, under the memory limit, kept on disk.

    With `port_at`, the port alone at that many threads, the reference's files left as they are.
    """
    threads = port_at or options.threads
    results = Path(options.results).resolve()
    missing = [n for n in step["needs"] if not any((results / n / "oracle").glob("*"))]
    if missing:
        return None, f"no reference output from {', '.join(missing)} to run on"
    here = results / step["name"]
    for side in ("oracle", "port"):
        (here / side).mkdir(parents=True, exist_ok=True)
    broad = step.get("image") == "broad"
    if broad and run_array.PLATFORM != run_array.BROAD["platform"]:
        return None, f"the Broad's image, whose Python and R it runs, is {run_array.BROAD['platform']} only"
    binary = Path(options.port).resolve()
    spec = {
        "scale": True,
        "reps": options.scale_reps or step.get("reps", 3),
        "budget": budget,
        "timeout": options.timeout or step.get("timeout", 10800),
        "out": {side: f"/work/result/{side}" for side in ("oracle", "port")},
        "warm": [f"/work/in/{n}/{f.name}" for n in step["needs"] for f in (results / n / "oracle").iterdir()
                 if f.is_file()]
                + [f"/work/data/{name}" for name in sorted(set(re.findall(r"\{data\}/(\S+)", step["args"])))],
        "oracle": scale_command(step, "oracle", binary, threads),
        "port": scale_command(step, "port", binary, threads),
        "sides": ["port"] if port_at else ["oracle", "port"],
    }
    mounts = []
    for need in step["needs"]:
        mounts += ["-v", f"{results / need / 'oracle'}:/work/in/{need}:ro"]
    # `prepare`: a shell line run once in the container, before either side and outside both numbers.
    command = "python3 /harness/timer.py /work/result/spec.json; chmod -R a+rwX /work/result"
    if "prepare" in step:
        prepare = placed(step["prepare"], threads)
        command = f"mkdir -p /work/prep && {{ {prepare}; }} >/work/result/prepare.log 2>&1 && {{ {command}; }}"
    image = [run_array.IMAGE, command]
    if broad:
        image = [
            "-v", f"{run_array.port_glibc(results.resolve())}:/work/glibc:ro",
            "-v", f"{REPO}/tools/python-tools:/python-tools:ro",
            "-v", f"{REPO}/tools/nvscorevariants:/nvscorevariants:ro",
            "-e", f"ORACLE_CP={run_array.BROAD['classpath']}",
            "-e", f"NPY_DISABLE_CPU_FEATURES={run_array.NUMPY_WITHOUT_AVX512}",
            "--entrypoint", "sh", run_array.BROAD["image"], "-c", command,
        ]
    containers = [(image, spec)]
    if broad and run_array.past_the_interpreter(step.get("tool", step["name"])) == "Rscript":
        # The port's own scripts load ggplot2 and cowplot, which the Broad's image has not and the
        # port would compile: each side runs in the image `run_array.py` gives it.
        run_array.build_port_with_r()
        containers = [(image, spec | {"sides": ["oracle"]}), ([run_array.PORT_WITH_R, command], spec | {"sides": ["port"]})]
        containers = [c for c in containers if c[1]["sides"][0] in spec["sides"]]
    raw = None
    for image, spec in containers:
        (here / "spec.json").write_text(json.dumps(spec, indent=1))
        result = subprocess.run(
            [
                "docker", "run", "--rm", "--platform", run_array.PLATFORM,
                f"--memory={options.memory}", f"--memory-swap={options.memory}",
                f"--cpus={threads}",
                "-e", f"RAYON_NUM_THREADS={threads}",
                "-v", f"{Path(options.data).resolve()}:/work/data:ro",
                *mounts,
                "-v", f"{here}:/work/result",
                "-v", f"{binary.parent}:/work/port-binary:ro",
                "-v", f"{SPEED}:/harness:ro",
                "-w", "/work", *image,
            ],
            capture_output=True,
            text=True,
        )
        if result.returncode != 0 or not result.stdout.strip():
            prepared = log_tail(here / "prepare.log") if "prepare" in step else []
            return None, f"timer failed: {(result.stderr or result.stdout).strip()[-300:]} {' '.join(prepared)[-300:]}".strip()
        part = json.loads(result.stdout.strip().splitlines()[-1])
        raw = raw or part
        for side in spec["sides"]:
            raw["cold"][side] = part["cold"][side]
    return raw, None


def at_other_threads(step, options, here, entry, budget):
    """The port again at each of `--other-threads`: its runs, and whether its files are still GATK's."""
    counts = {options.threads: {"runs": entry["runs"]["port"], "bytes_equal": entry["bytes_equal"]}}
    for threads in sorted(set(options.other_threads) - {options.threads}):
        raw, reason = time_step(step, options, budget, port_at=threads)
        if raw is None:
            counts[threads] = {"reason": reason}
            continue
        runs = raw["cold"]["port"]
        counts[threads] = {"runs": runs, "bytes_equal": runs[0]["exit"] == 0
                           and all(f["equal"] for f in compare_step(here).values())}
    return {str(threads): counts[threads] for threads in sorted(counts)}


def serial_fraction(walls):
    """`s` of T(n) = T(1) * (s + (1 - s) / n), by least squares on every wall time of each n."""
    points = [(1 / n, wall) for n, runs in walls.items() for wall in runs]
    if len({x for x, _ in points}) < 2:
        return None
    slope, intercept = statistics.linear_regression(*zip(*points))
    return intercept / (intercept + slope)


def thread_table(document):
    """The port at each thread count; CPU that rises with n is what the shorter wall time cost."""
    swept = {name: entry["threads"] for name, entry in document["steps"].items() if "threads" in entry}
    if not swept:
        return
    print("\nThe port at each thread count (s: the part of its time at one thread that no thread shortens)\n")
    print("| step | threads: wall s; CPU s; peak RSS GiB | s | bytes equal |")
    print("|---|---|---:|:-:|")
    for name, counts in swept.items():
        done = {int(n): [r for r in c.get("runs", []) if r["exit"] == 0] for n, c in counts.items()}
        cells = "<br>".join(f"{n}: " + ("; ".join(spread_of([r[key] for r in runs], key)
                                                 for key in ("wall", "cpu", "rss_kib")) if runs else "did not finish")
                            for n, runs in done.items())
        serial = serial_fraction({n: [r["wall"] for r in runs] for n, runs in done.items()})
        equal = all(c.get("bytes_equal") for c in counts.values())
        print(f"| {name} | {cells} | {'-' if serial is None else f'{serial:.2f}'} | {'yes' if equal else '**no**'} |")


def one_file(path):
    """`run_array.read_output` on one file alone: the conformance masks, file by file."""
    if path.name.endswith(INDEXES):
        # Judged where it lies, so the file beside it resolves its virtual offsets; alone, an index
        # compared by its raw bytes, and every flate2-written VCF's .tbi read as a divergence.
        judged = run_array.bgzf_content(path, path.read_bytes())
        if judged is not None:
            return judged
    with tempfile.TemporaryDirectory() as tmp:
        if path.suffix == ".zip":
            # An archive of BAMs is its members, not the deflater's bytes.
            with zipfile.ZipFile(path) as archive:
                archive.extractall(tmp)
                return [(name, one_file(Path(tmp) / name)) for name in archive.namelist()]
        (Path(tmp) / path.name).symlink_to(path.resolve())
        return run_array.read_output(Path(tmp))


def check_verdicts():
    """What `target` says of runs whose answer is known: chance must decide none of them."""
    def verdict(oracle, port, failed_repeat=False):
        entry = {"runs": {side: [{"exit": 0, "wall": cpu, "cpu": cpu, "rss_kib": rss * 1048576} for cpu, rss in runs]
                          for side, runs in (("oracle", oracle), ("port", port))}}
        if failed_repeat:
            entry["runs"]["port"][-1]["exit"] = 1
        entry.update({side: median_run(runs) for side, runs in entry["runs"].items()})
        return target(entry)

    gatk = [(10, 4), (11, 4.2), (12, 4.4)]
    cases = [
        ("apart, both low", verdict(gatk, [(1, 0.1), (2, 0.2), (3, 0.3)]), "✅ met"),
        ("apart, both high", verdict(gatk, [(13, 5), (14, 6), (15, 7)]), "❌ neither"),
        ("CPU overlaps", verdict(gatk, [(9, 0.1), (9.5, 0.1), (10, 0.1)]),
         "⚪ undecided: CPU (GATK n=3, 10.0–12.0; port n=3, 9.0–10.0 s), RSS met"),
        ("RSS overlaps", verdict(gatk, [(13, 1), (13, 1), (13, 4.1)]),
         "⚪ undecided: CPU not met, RSS (GATK n=3, 4.00–4.40; port n=3, 1.00–4.10 GiB)"),
        ("two runs", verdict(gatk[:2], [(1, 0.1)] * 2),
         "⚪ undecided: CPU (GATK n=2, 10.0–11.0; port n=2, 1.0–1.0 s), "
         "RSS (GATK n=2, 4.00–4.20; port n=2, 0.10–0.10 GiB)"),
        ("a repeat failed", verdict(gatk, [(1, 0.1)] * 3, True),
         "⚪ undecided: CPU (GATK n=3, 10.0–12.0; port n=2, 1.0–1.0 s), "
         "RSS (GATK n=3, 4.00–4.40; port n=2, 0.10–0.10 GiB)"),
    ]
    walls = {n: [10 * (0.2 + 0.8 / n) + noise for noise in (-0.1, 0, 0.1)] for n in (1, 2, 4)}
    cases.append(("a fifth is serial", f"{serial_fraction(walls):.3f}", "0.200"))
    cases.append(("one thread count", serial_fraction({4: [1, 2]}), None))
    wrong = [f"{name}: {got!r}, not {want!r}" for name, got, want in cases if got != want]
    if wrong:
        raise SystemExit("bench.py calls these wrongly:\n  " + "\n  ".join(wrong))


def first_difference(a, b):
    """Where two outputs first part: a line for text (gzipped or not), a byte offset otherwise."""
    import gzip

    def opener(path):
        with open(path, "rb") as handle:
            gz = handle.read(2) == b"\x1f\x8b"
        return gzip.open(path, "rb") if gz else open(path, "rb")

    if a.name.endswith(SCALE_TEXT) or a.name.endswith(".gz") and a.name[:-3].endswith(SCALE_TEXT):
        with opener(a) as x, opener(b) as y:
            number = 0
            for number, (left, right) in enumerate(zip(x, y), 1):
                if left != right:
                    return {"line": number, "reference": left[:300].decode(errors="replace"),
                            "port": right[:300].decode(errors="replace")}
            return {"line": number + 1, "note": "one file ends first"} if (x.read(1) or y.read(1)) else None
    with opener(a) as x, opener(b) as y:
        offset = 0
        while True:
            left, right = x.read(1 << 20), y.read(1 << 20)
            if left != right:
                at = next((i for i, (p, q) in enumerate(zip(left, right)) if p != q), min(len(left), len(right)))
                return {"decompressed_offset": offset + at}
            if not left:
                return None
            offset += len(left)


def compare_step(here):
    """Per file: both sides' sha256, whether they are equal under the masks, where they part."""
    oracle, port = here / "oracle", here / "port"
    names = sorted({p.relative_to(oracle).as_posix() for p in oracle.rglob("*") if p.is_file()}
                   | {p.relative_to(port).as_posix() for p in port.rglob("*") if p.is_file()})
    files = {}
    for name in names:
        a, b = oracle / name, port / name
        entry = {side: sha256_of(p) for side, p in (("oracle", a), ("port", b)) if p.exists()}
        if not (a.exists() and b.exists()):
            entry["equal"] = False
            entry["missing_on"] = "port" if a.exists() else "reference"
        else:
            entry["equal"] = (entry["oracle"] == entry["port"] or one_file(a) == one_file(b)
                              or name.endswith(".tbi") and run_array.same_tabix_but_cuts(a, b))
            if not entry["equal"]:
                entry["first_difference"] = first_difference(a, b)
        files[name] = entry
    return files


def sha256_of(path):
    import hashlib
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def log_tail(path, lines=5):
    return path.read_text(errors="replace").strip().splitlines()[-lines:] if path.exists() else []


def scale(options):
    """Milestone D, D2: the best-practices chain on chr20, step by step, both sides at scale."""
    results = Path(options.results)
    results.mkdir(parents=True, exist_ok=True)
    document = {
        "scale": {"data": json.loads(SCALE.read_text())["sources"]["reads"]["what"],
                  "threads": options.threads, "memory": options.memory, "timeout": options.timeout},
        "commit": subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True,
                                 cwd=REPO).stdout.strip(),
        "steps": {},
    }
    # Only scale.json catalogues every tool; another chain (tools/giab) runs just its own steps.
    if "not_measured" in json.loads(SCALE.read_text()):
        measured, reasons = check_catalogue()
        print(f"scale.json: {measured} tools as steps, {reasons} with a reason", flush=True)
    needed = {n for s in json.loads(SCALE.read_text())["steps"] for n in s["needs"]}
    steps = scale_steps(options.step)
    started = time.perf_counter()
    for index, step in enumerate(steps):
        name = step["name"]
        print(f"{name}: running", flush=True)
        # The job's remaining time shared among the steps still to run, which caps the repeats.
        budget = None
        if options.job_budget:
            budget = max(0.0, (options.job_budget - (time.perf_counter() - started)) / (len(steps) - index))
            budget /= 1 + len(options.other_threads)
        raw, reason = time_step(step, options, budget)
        if raw is None:
            document["steps"][name] = {"reason": reason}
            print(f"{name}: not measured, {reason}", flush=True)
            continue
        here = results / name
        entry = {"tool": step.get("tool", name), "oracle": median_run(raw["cold"]["oracle"]),
                 "port": median_run(raw["cold"]["port"]), "runs": raw["cold"], "host": raw["host"]}
        entry["repeat_failures"] = {side: sum(r["exit"] != 0 for r in raw["cold"][side][1:]) for side in ("oracle", "port")}
        for side, run in (("oracle", entry["oracle"]), ("port", entry["port"])):
            if run["exit"] != 0:
                run["log_tail"] = log_tail(here / f"{side}.log")
        if entry["oracle"]["exit"] != 0:
            # Nothing below may run on a reference output that did not finish.
            shutil.rmtree(here / "oracle", ignore_errors=True)
        if entry["oracle"]["exit"] == 0 and entry["port"]["exit"] == 0:
            entry["files"] = compare_step(here)
            entry["bytes_equal"] = all(f["equal"] for f in entry["files"].values())
            if options.other_threads:
                entry["threads"] = at_other_threads(step, options, here, entry, budget)
        if name not in needed and not options.keep_port_output:
            # No later step reads it (tools/giab keeps it: hap.py reads the reference's calls): 190 steps' outputs would not fit on a runner's disk.
            shutil.rmtree(here / "oracle", ignore_errors=True)
        document["steps"][name] = entry
        document.setdefault("host", raw["host"])
        print(f"{name}: {scale_row(name, entry)}", flush=True)
        if options.out:
            Path(options.out).write_text(json.dumps(document, indent=1, sort_keys=True) + "\n")
        if not options.keep_port_output:
            shutil.rmtree(here / "port", ignore_errors=True)
    if options.out:
        Path(options.out).write_text(json.dumps(document, indent=1, sort_keys=True) + "\n")
    scale_table(document)
    return 0


def median_run(runs):
    """One side's repetitions as one run: the median of each number, the worst exit."""
    # The first run's output is the one kept and compared, so a failed first run stands for its
    # side; a repeat that failed is counted in `repeat_failures`, never put in the first run's place.
    if runs[0]["exit"] != 0:
        return dict(runs[0], reps=len(runs))
    done = [r for r in runs if r["exit"] == 0]
    return {"wall": median([r["wall"] for r in done]), "cpu": median([r["cpu"] for r in done]),
            "rss_kib": median([r["rss_kib"] for r in done]), "exit": 0, "timed_out": False,
            "oom_killed": False, "reps": len(runs)}


def side_state(run):
    if run["exit"] == 0:
        return None
    if run.get("oom_killed"):
        return "killed: out of memory"
    if run.get("timed_out"):
        return "killed: timeout"
    return f"exit {run['exit']}"


# With fewer finished runs than this on a side, chance may decide a comparison.
ENOUGH_RUNS = 3


def finished(entry, side, key):
    """`key` of each run of `side` that finished."""
    return [r[key] for r in entry.get("runs", {}).get(side) or [entry[side]] if r["exit"] == 0]


def spread_of(values, key):
    if not values:
        return "n=0"
    unit, digits = (1048576, 2) if key == "rss_kib" else (1, 1)
    return f"n={len(values)}, {min(values) / unit:.{digits}f}–{max(values) / unit:.{digits}f}"


def undecided(entry, key):
    """Each side's n and range where the runs do not settle `key` between the sides, else None.

    They do not when the two ranges overlap or a side has fewer than ENOUGH_RUNS finished runs:
    the same binaries measured again could give the other answer.
    """
    o, p = (finished(entry, side, key) for side in ("oracle", "port"))
    if min(len(o), len(p)) >= ENOUGH_RUNS and (max(p) < min(o) or max(o) < min(p)):
        return None
    return f"GATK {spread_of(o, key)}; port {spread_of(p, key)}{' GiB' if key == 'rss_kib' else ' s'}"


def scale_row(name, entry):
    if "reason" in entry:
        return f"| {name} | not run: {entry['reason']} |"
    o, p = entry["oracle"], entry["port"]

    def cell(run, key):
        state = side_state(run)
        if key == "rss_kib":
            value = f"{run[key] / 1048576:.2f} GiB"
        else:
            value = f"{run[key]:.0f} s"
        side = "oracle" if run is o else "port"
        values = finished(entry, side, key)
        if len(values) > 1:
            value += f" ({spread_of(values, key)})"
        return f"{value}{' (' + state + ')' if state and key == 'wall' else ''}"

    ratio_wall = p["wall"] / o["wall"] if o["wall"] and not side_state(o) and not side_state(p) else None
    equal = entry.get("bytes_equal")
    verdict = "-" if equal is None else ("yes" if equal else "**no**")
    return (f"| {name} | {cell(o, 'wall')} | {cell(p, 'wall')} | "
            f"{f'{ratio_wall:.2f}' if ratio_wall else '-'} | {cell(o, 'cpu')} | {cell(p, 'cpu')} | "
            f"{cell(o, 'rss_kib')} | {cell(p, 'rss_kib')} | {verdict} | {target(entry)} |")


# The bar every tool is held to at scale: half GATK's CPU and a quarter of its peak RSS.
CPU_BAR, RSS_BAR = 0.5, 0.25


def target(entry):
    """CPU (user + system) at most half GATK's and peak RSS at most a quarter, at equal threads.

    Neither is called where the runs do not settle which side is lower: the row says undecided.
    """
    o, p = entry["oracle"], entry["port"]
    if side_state(o):
        return "-"
    if side_state(p):
        return "❌ port did not finish"
    cpu = p["cpu"] <= CPU_BAR * o["cpu"]
    rss = p["rss_kib"] <= RSS_BAR * o["rss_kib"]
    doubts = {"CPU": undecided(entry, "cpu"), "RSS": undecided(entry, "rss_kib")}
    if any(doubts.values()):
        return "⚪ undecided: " + ", ".join(
            f"{name} ({doubt})" if doubt else f"{name} {'met' if met else 'not met'}"
            for (name, doubt), met in zip(doubts.items(), (cpu, rss)))
    if cpu and rss:
        return "✅ met"
    if cpu or rss:
        return f"🔴 {'CPU' if cpu else 'RSS'} only"
    return "❌ neither"


INDEXES = (".bai", ".tbi", ".crai", ".sbi", ".idx", ".csi")


def differs(entry):
    """How a step's outputs differ, or None where only the deflater does.

    GATK without GKL (any non-x86 CPU) deflates with the JDK's zlib, so a BGZF output whose
    inflated stream is GATK's, and the index of it whose offsets follow the blocks, differ in bytes
    and not in content. That is a ratio worth reading; any other difference is a divergence.
    """
    unequal = {n: f for n, f in entry.get("files", {}).items() if not f["equal"]}
    inflated_equal = [n for n, f in unequal.items() if f.get("first_difference") is None]
    deflate_only = all("missing_on" not in f for f in unequal.values()) and all(
        n in inflated_equal or n.endswith(INDEXES) for n in unequal)
    if inflated_equal and deflate_only:
        return None
    return "bytes differ"


def rank(paths):
    """The ranked table for targets.md: worst peak RSS ratio first, a port that failed above all.

    Each measurement is one CPU's merged scale run; a step measured on several CPUs gets a row per
    CPU. A row without a ratio (either side failed, or the bytes differ) ranks above every ratio,
    since no ratio is a claim until the port finishes with GATK's bytes. A ratio the runs do not
    settle is not printed either, but its row keeps the medians' place. Of a step measured twice on
    one CPU, the measurement in the later path is kept.
    """
    rows = []
    for path in paths:
        document = json.loads(Path(path).read_text())
        host = document.get("host") or {}
        where = f"{host.get('machine', '?')} {host.get('cpu') or ''}".strip()
        for name, entry in document["steps"].items():
            if "reason" in entry:
                rows.append((3, 0, name, where, f"| {name} | {where} | not run: {entry['reason']} |"))
                continue
            o, p = entry["oracle"], entry["port"]
            if side_state(o):
                rows.append((2, 0, name, where, f"| {name} | {where} | GATK did not finish ({side_state(o)}) |"))
                continue
            cpu = p["cpu"] / o["cpu"] if o["cpu"] else None
            rss = p["rss_kib"] / o["rss_kib"] if o["rss_kib"] else None
            state = side_state(p) or (differs(entry) if entry.get("bytes_equal") is False else None)
            key = (0, -o["rss_kib"]) if state else (1, -(rss or 0))
            reps = f"{min(o.get('reps', 1), p.get('reps', 1))}"
            cpu = None if undecided(entry, "cpu") else cpu
            rss = None if undecided(entry, "rss_kib") else rss
            cells = [f"{o['cpu']:.0f} s", f"{p['cpu']:.0f} s", f"{cpu:.2f}" if cpu else "-",
                     f"{o['rss_kib'] / 1048576:.2f} GiB", f"{p['rss_kib'] / 1048576:.2f} GiB",
                     f"{rss:.2f}" if rss else "-", reps, state or target(entry)]
            rows.append((*key, name, where, f"| {name} | {where} | " + " | ".join(cells) + " |"))
    print("| step | host | GATK CPU | port CPU | CPU ratio | GATK peak RSS | port peak RSS | "
          "RSS ratio | reps | CPU ≤ 0.5x and RSS ≤ 0.25x |")
    print("|---|---|---:|---:|---:|---:|---:|---:|---:|:-:|")
    # A step measured again on the same CPU (a rerun after a fix) replaces its earlier row.
    latest = {(row[2], row[3]): row for row in rows}
    for row in sorted(latest.values(), key=lambda r: r[:4]):
        print(row[4])
    return 0


def host_line(host):
    if not host:
        return "host: unknown"
    avx = {True: "AVX-512", False: "no AVX-512"}.get(host.get("avx512"), "AVX-512 unknown")
    return f"host: {host.get('cpu') or 'unknown'}, {host.get('machine', '?')}, {host.get('cores')} cores, {avx}"


def across(paths):
    """The same step's files on different CPUs: every sha256 must agree, the port's and GATK's."""
    documents = [json.loads(Path(p).read_text()) for p in paths]
    print("| step | file | side | " + " | ".join(host_line(d.get("host")) for d in documents) + " |")
    print("|---|---|---|" + "---|" * len(documents))
    differ = 0
    for step in sorted({s for d in documents for s in d["steps"]}):
        names = sorted({f for d in documents for f in d["steps"].get(step, {}).get("files", {})})
        for name in names:
            for side in ("oracle", "port"):
                digests = [d["steps"].get(step, {}).get("files", {}).get(name, {}).get(side) for d in documents]
                if None in digests or len(set(digests)) > 1:
                    differ += None not in digests
                    print(f"| {step} | {name} | {side} | " + " | ".join((x or "-")[:12] for x in digests) + " |")
    print(f"\n{differ} file(s) whose bytes differ between CPUs; - is a side with no file there")
    return 0


def scale_table(document):
    print(host_line(document.get("host")) + "\n")
    print("\n| step | reference wall | port wall | port / ref | reference CPU | port CPU | "
          "reference peak RSS | port peak RSS | bytes equal | CPU ≤ 0.5x and RSS ≤ 0.25x |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|:-:|:-:|")
    order = [s["name"] for s in json.loads(SCALE.read_text())["steps"]]
    for name in sorted(document["steps"], key=lambda n: order.index(n) if n in order else len(order)):
        print(scale_row(name, document["steps"][name]))
    thread_table(document)


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument("--port", help="the linux/amd64 port binary (gatk-rs)")
    parser.add_argument("--tool", action="append", help="measure this tool (default: every proven one)")
    parser.add_argument("--shard", help="i/n: measure every n-th proven tool from the i-th")
    parser.add_argument("--reps", type=int, default=5, help="cold repetitions per side, after a warm-up")
    parser.add_argument("--iterations", type=int, default=20, help="in-JVM iterations; 0 skips the steady state")
    parser.add_argument("--max-probe", type=int, default=6, help="accepted rows to try before giving up")
    parser.add_argument("--timeout", type=int, help="seconds per run (default 600; with --scale, the step's own)")
    parser.add_argument("--fixtures-dir", help="a corpus MakeFixtures.java already built")
    parser.add_argument("--out", help="write the measurement here")
    parser.add_argument("--merge", nargs="+", help="combine shard outputs into one --out")
    parser.add_argument("--compare", nargs=2, help="two measurements: how far each ratio moved")
    parser.add_argument("--scale", action="store_true", help="the chr20 chain in scale.json, not the fixtures")
    parser.add_argument("--step", action="append", help="with --scale: run this step (default: all)")
    parser.add_argument("--data", help="with --scale: the directory scale_data.py derived")
    parser.add_argument("--results", default="scale-results", help="with --scale: each step's outputs")
    parser.add_argument("--threads", type=int, default=4, help="with --scale: threads, both sides")
    parser.add_argument("--other-threads", type=int, nargs="*", default=[],
                        help="with --scale: the port alone at these thread counts too, for its serial fraction")
    parser.add_argument("--memory", default="14g", help="with --scale: the container's memory limit")
    parser.add_argument("--keep-port-output", action="store_true", help="with --scale: keep both sides' files, every step's")
    parser.add_argument("--platform", help="with --scale: the container platform (default linux/amd64)")
    parser.add_argument("--job-budget", type=float,
                        help="with --scale: seconds the whole job may take; repeats stop to fit it")
    parser.add_argument("--spec", help="with --scale: another chain in scale.json's form (default scale.json)")
    parser.add_argument("--across", nargs="+", help="scale measurements from other CPUs: do the bytes agree?")
    parser.add_argument("--image", help="with --scale: the oracle image (default gatk-rs-oracle:4.7.0.0)")
    parser.add_argument("--rank", nargs="+", help="merged scale measurements: the ranked table, worst RSS first")
    parser.add_argument("--check", action="store_true", help="every tool is a scale step or has a reason, and chance decides no verdict")
    parser.add_argument("--plan", nargs="*", help="print these scale steps (default: all) and those they need")
    parser.add_argument("--scale-reps", type=int, help="with --scale: runs per side (default: the step's, else 3)")
    options = parser.parse_args(argv)

    if options.merge:
        return merge(options.merge, options.out or "speed.json")
    if options.across:
        return across(options.across)
    if options.rank:
        return rank(options.rank)
    if options.check:
        check_verdicts()
        measured, reasons = check_catalogue()
        print(f"scale.json: {measured} tools as steps, {reasons} with a written reason")
        return 0
    if options.plan is not None:
        print(plan(options.plan))
        return 0
    if options.compare:
        return compare(*options.compare)
    if not options.port:
        parser.error("--port is required to measure")
    if options.scale:
        if not options.data:
            parser.error("--scale needs --data")
        run_array.PLATFORM = options.platform or run_array.PLATFORM
        run_array.IMAGE = options.image or run_array.IMAGE
        global SCALE
        SCALE = Path(options.spec).resolve() if options.spec else SCALE
        return scale(options)
    options.timeout = options.timeout or 600

    proven = proven_tools()
    if options.tool:
        refused = [t for t in options.tool if t not in proven]
        if refused:
            raise SystemExit(
                f"no byte-identity claim to measure against for {', '.join(refused)}: "
                "a tool is measured only at share 1.000 in tools/coverage/measured.json"
            )
        tools = options.tool
    else:
        tools = proven
    if options.shard:
        index, count = (int(x) for x in options.shard.split("/"))
        tools = tools[index::count]

    measured = json.loads(MEASURED.read_text())["tools"]
    document = {
        "reps": options.reps,
        "iterations": options.iterations,
        "commit": subprocess.run(
            ["git", "rev-parse", "HEAD"], capture_output=True, text=True, cwd=REPO
        ).stdout.strip(),
        "tools": {},
    }
    with tempfile.TemporaryDirectory(prefix="gatk-speed-", ignore_cleanup_errors=True) as tmp:
        workdir = Path(tmp)
        try:
            if options.fixtures_dir:
                run_array.FIXTURES_DIR = options.fixtures_dir
            else:
                run_array.build_fixtures(workdir)
            if any(run_array.uses_gcnv(tool) for tool in tools):
                run_array.build_gcnv(run_array.fixtures_of(workdir))
            if any(run_array.past_the_interpreter(tool) == "Rscript" for tool in tools):
                run_array.build_port_with_r()
            (workdir / "tmp").mkdir(exist_ok=True)
            classes = compile_steady(workdir) if options.iterations else workdir
            document["container_overhead"] = container_overhead(5)
            for tool in tools:
                array = json.loads(
                    (run_array.ARRAYS / f"{tool}.t{measured[tool]['t']}.json").read_text()
                )
                row, reason = proven_row(tool, array, workdir, options.port, options.max_probe)
                if row is None:
                    document["tools"][tool] = {"reason": reason}
                    print(f"{tool}: not measured, {reason}", flush=True)
                    continue
                summary, reason = time_tool(
                    tool, row, workdir, options.port, classes,
                    options.reps, options.iterations, options.timeout,
                )
                if summary is None:
                    document["tools"][tool] = {"row": row, "reason": reason}
                    print(f"{tool}: not measured, {reason}", flush=True)
                    continue
                if summary["failed_runs"]:
                    reason = f"a timed run failed on the {' and '.join(summary['failed_runs'])} side"
                    document["tools"][tool] = {"row": row, "reason": reason, "raw": summary["raw"]}
                    print(f"{tool}: not measured, {reason}", flush=True)
                    continue
                document["tools"][tool] = {"row": row, **summary}
                document.setdefault("host", summary["host"])
                print(
                    f"{tool}: row {row['row']} cold {summary['ratio_cold_wall']:.3f} "
                    f"steady {summary.get('ratio_steady_wall') or float('nan'):.3f}",
                    flush=True,
                )
            # Written before the teardown, so a teardown that fails cannot take the
            # measurement with it.
            finish(document)
            if options.out:
                Path(options.out).write_text(json.dumps(document, indent=1, sort_keys=True) + "\n")
        finally:
            empty_as_root(workdir)
    table(document)
    return 0


def empty_as_root(workdir):
    """Remove everything the container wrote under `workdir`, as root, which is who owns it.

    The corpus is built by the container, so its subdirectories (`gtrb`, the trio's CSVs) belong
    to root and the host cannot unlink what is inside them: the temporary directory's teardown
    raised on every shard after the last tool had been measured.
    """
    subprocess.run(
        [
            "docker", "run", "--rm", "--platform", run_array.PLATFORM,
            "-v", f"{workdir}:/scratch", run_array.IMAGE, "rm -rf /scratch/* /scratch/.[!.]*",
        ],
        capture_output=True,
    )


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
