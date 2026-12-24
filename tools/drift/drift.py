#!/usr/bin/env python3
"""Upstream drift: replay the conformance bench against GATK, Picard and htsjdk as they are now.

Every golden was produced by GATK 4.7.0.0 (Picard 3.5.0, htsjdk 5.0.0 inside it). This builds a
second oracle from the upstream default branches, replays the suites and covering arrays against it,
and, for each divergence, finds the upstream commit that caused it. The answer goes into one issue
per culprit commit, labelled `upstream-drift`. A divergence is upstream's output moving away from
4.7.0.0, which the port reproduces: it is the revalidation a release of the port would owe.

    drift.py commits                       # the commits since the pins, in bisection order
    drift.py jar   --state STATE --out J   # build the oracle jar for one state
    drift.py image --jar J --tag T         # wrap it in the pinned oracle image (Dockerfile here)
    drift.py replay --image T --suites ".." --arrays ".." --out R.json
    drift.py bisect --results R.json --out B.json
    drift.py report --results R.json --bisect B.json [--dry-run]

A STATE is `gatk=<sha>,htsjdk=<sha>,picard=<sha>`. The jar is GATK built at its sha with
`-DversionOverride=4.7.0.0`; htsjdk and Picard, when not at their pins, are built at their sha and
laid over the GATK fat jar's own `htsjdk/` and `picard/` classes, which is how a newer htsjdk
reaches GATK without GATK's build having to accept it.

Two oracles are replayed. `gatk-head` is GATK's default branch with the htsjdk and Picard it pins,
which is what GATK itself ships; its keys read `suite:<id>`. `head` also lays htsjdk's and Picard's
default branches over it; its keys read `heads:suite:<id>` and count only where `gatk-head` agrees
with 4.7.0.0. The first catches GATK's own changes even while a dependency head breaks GATK.

The bisection runs over one sequence: GATK's first-parent commits since 4.7.0.0, then htsjdk's
since 5.0.0 with GATK at its head, then Picard's since 3.5.0 with both at their heads. State `i`
takes the first `i` commits of that sequence. A `suite:` key is searched among the GATK commits,
a `heads:` key among the rest. Each key is confirmed at its head and checked at its good end before
the search, so a flake is not bisected and an old failure is not blamed on a commit.

Reuses tools/conformance/run_suite.py (`--oracle-image`) and tools/coverage/run_array.py
(`GATK_RS_ORACLE_IMAGE`); it adds no comparison of its own.
"""

import argparse
import itertools
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import zipfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / "tools" / d) for d in ("conformance", "coverage")]
import compare  # noqa: E402
import run_array  # noqa: E402

BASE_IMAGE = "gatk-rs-oracle:4.7.0.0"
PINS = {"gatk": "4.7.0.0", "htsjdk": "5.0.0", "picard": "3.5.0"}
ORDER = ("gatk", "htsjdk", "picard")
UPSTREAM = {
    "gatk": "https://github.com/broadinstitute/gatk.git",
    "htsjdk": "https://github.com/samtools/htsjdk.git",
    "picard": "https://github.com/broadinstitute/picard.git",
}
LABEL = "upstream-drift"
# On a closed issue: the decision is written in it, and its keys stay known until the pins move.
DECIDED = "drift-decided"
PINS_MARK = "<!-- drift-pins: " + ",".join(f"{p}={v}" for p, v in PINS.items()) + " -->"


def sh(cmd, cwd=None, env=None, check=True, capture=True):
    result = subprocess.run(
        cmd, cwd=cwd, env={**os.environ, **(env or {})}, text=True,
        capture_output=capture, check=False,
    )
    if check and result.returncode != 0:
        raise RuntimeError(f"{' '.join(map(str, cmd))} exited {result.returncode}\n"
                           f"{(result.stdout or '')[-3000:]}\n{(result.stderr or '')[-3000:]}")
    return result


def git(clone, *args):
    return sh(["git", "-C", str(clone), *args]).stdout.strip()


# --- the commit sequence -------------------------------------------------------------------------

def clone_dir(clones, project):
    return Path(clones) / project


def ensure_clones(clones):
    """Full clones of the three upstreams, fetched to their default branch.

    Not `--filter=blob:none`: each checkout then fetches its blobs, and GitHub answered 403 to a
    night's worth of them, which the search read as commits that do not build.
    """
    for project, url in UPSTREAM.items():
        path = clone_dir(clones, project)
        if not path.exists():
            sh(["git", "clone", "--no-checkout", url, str(path)])
        git(path, "fetch", "--tags", "--force", "origin")


def head_of(clones, project):
    return git(clone_dir(clones, project), "rev-parse", "origin/HEAD")


def sequence(clones):
    """[(project, sha, subject)] since the pins, oldest first, in bisection order."""
    out = []
    for project in ORDER:
        log = git(clone_dir(clones, project), "log", "--first-parent", "--reverse",
                  "--format=%H %s", f"{PINS[project]}..origin/HEAD")
        out += [(project, *line.split(" ", 1)) for line in log.splitlines() if line]
    return out


def gatk_commits(seq):
    return sum(1 for project, _, _ in seq if project == "gatk")


def state_at(seq, i):
    """The state after the first `i` commits of the sequence."""
    state = {p: PINS[p] for p in ORDER}
    for project, sha, _ in seq[:i]:
        state[project] = sha
    return state


def state_str(state):
    return ",".join(f"{p}={state[p]}" for p in ORDER)


def parse_state(text):
    state = dict(PINS)
    for part in text.split(","):
        key, value = part.split("=", 1)
        state[key] = value
    return state


# --- the oracle jar and image --------------------------------------------------------------------

def checkout(clones, project, rev, work):
    """A clean worktree of `project` at `rev`, with GATK's large resources pulled."""
    tree = Path(work) / f"{project}-{rev[:12]}"
    if tree.exists():
        return tree
    git(clone_dir(clones, project), "worktree", "add", "--detach", str(tree), rev)
    if project == "gatk":
        # GATK's build refuses to start while src/main/resources/large holds git-lfs stubs.
        sh(["git", "lfs", "pull", "--include", "src/main/resources/large"], cwd=tree)
    return tree


def build_component(clones, project, rev, cache):
    """The jar of one component at one commit, cached by commit."""
    sha = git(clone_dir(clones, project), "rev-parse", f"{rev}^{{commit}}")
    target = Path(cache) / f"{project}-{sha}.jar"
    if target.exists():
        return target
    tree = checkout(clones, project, sha, Path(cache) / "trees")
    if project == "gatk":
        sh(["./gradlew", "--no-daemon", "-q", "localJar",
            "-DversionOverride=4.7.0.0", "-Drelease=true"], cwd=tree)
        built = [p for p in (tree / "build/libs").glob("*-local.jar")]
    else:
        sh(["./gradlew", "--no-daemon", "-q", "jar"], cwd=tree)
        built = [p for p in (tree / "build/libs").glob("*.jar")
                 if not re.search(r"-(sources|javadoc|tests)\.jar$", p.name)]
    if len(built) != 1:
        raise RuntimeError(f"{project}@{sha}: expected one jar, found {built}")
    shutil.copy(built[0], target)
    return target


def overlay(fat, layers, out):
    """`fat` with every class under each layer's top-level package replaced by the layer's."""
    replaced, entries = set(), []
    for layer in layers:
        with zipfile.ZipFile(layer) as z:
            for info in z.infolist():
                # Root-level resources (Picard's log4j2.xml) are the fat jar's to keep. The folders'
                # own entries come along: without them Barclay finds no codec and no tool in a package.
                if info.filename.startswith("META-INF/") or "/" not in info.filename:
                    continue
                replaced.add(info.filename.split("/", 1)[0] + "/")
                entries.append((info, z.read(info)))
    with zipfile.ZipFile(fat) as src, zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as dst:
        for info in src.infolist():
            if not any(info.filename.startswith(prefix) for prefix in replaced):
                dst.writestr(info, src.read(info))
        for info, data in entries:
            dst.writestr(info, data)


def in_order(jar, names):
    """List `jar`'s entries in the order of `names`, new ones last. Barclay finds the plugins in a jar's
    own order, and prints the read filters in it, so a rebuilt jar must keep the released one's."""
    rank = {name: i for i, name in enumerate(names)}
    with zipfile.ZipFile(jar, "a") as z:
        z.infolist().sort(key=lambda info: rank.get(info.filename, len(rank)))
        z.comment = z.comment    # has the directory written again, and nothing else


def build_jar(clones, state, cache, out):
    fat = build_component(clones, "gatk", state["gatk"], cache)
    pinned = {p: git(clone_dir(clones, p), "rev-parse", f"{PINS[p]}^{{commit}}") for p in PINS}
    layers = [
        build_component(clones, p, state[p], cache)
        for p in ("htsjdk", "picard")
        if git(clone_dir(clones, p), "rev-parse", f"{state[p]}^{{commit}}") != pinned[p]
    ]
    if layers:
        overlay(fat, layers, out)
    else:
        shutil.copy(fat, out)
    released = Path(cache) / "released-entries.txt"
    if not released.exists():
        released.write_text(sh(["docker", "run", "--rm", "--platform", "linux/amd64", BASE_IMAGE,
                                'jar tf "$GATK_JAR"']).stdout)
    in_order(out, released.read_text().splitlines())
    return Path(out)


def build_image(jar, tag, base=BASE_IMAGE):
    with tempfile.TemporaryDirectory() as ctx:
        shutil.copy(jar, Path(ctx) / "oracle.jar")
        # A busy Docker daemon times BuildKit out ("DeadlineExceeded"); that is not a commit that
        # fails to build, so it is retried rather than reported as one.
        for attempt in range(3):
            result = sh(["docker", "build", "--platform", "linux/amd64", "-q", "-t", tag,
                         "--build-arg", f"BASE={base}", "-f", str(REPO / "tools/drift/Dockerfile"),
                         ctx], check=attempt == 2)
            if result.returncode == 0:
                break
            print(f"docker build of {tag} failed, retrying: {result.stderr.strip()[-200:]}", flush=True)
    return tag


# --- replay --------------------------------------------------------------------------------------

def replay_suite(image, suite):
    """'pass', 'content' (the dump ran and its output differs) or 'harness' (it did not run)."""
    result = sh([sys.executable, str(REPO / "tools/conformance/run_suite.py"),
                 "--oracle-image", image, "--suites", suite], check=False)
    if result.returncode == 0:
        return "pass", ""
    text = result.stdout + result.stderr
    kind = "harness" if re.search(r"\.java:\d+: error:|Exception in thread|could not build", text) \
        else "content"
    said = [line.strip() for line in text.splitlines()
            if re.search(r"^FAIL|error:|Exception|first diff|^(real|committed) *=", line.strip())]
    return kind, " / ".join(said)[:1500] or text[-1500:]


def first_difference(base, head):
    """The first line where two outcomes of an array row part, both sides, from just before they part."""
    for a, b in itertools.zip_longest(base.split("\\n"), head.split("\\n"), fillvalue="(nothing)"):
        if a != b:
            return "`{}` became `{}`".format(*compare.apart(a, b))


def array_corpus(image, tool, t, out, fixtures):
    env = {"GATK_RS_ORACLE_IMAGE": image}
    sh([sys.executable, str(REPO / "tools/coverage/run_array.py"), "--tool", tool, "--t", str(t),
        "--corpus", str(out), "--fixtures-dir", str(fixtures)], env=env)
    rows = {}
    for line in Path(out).read_text().splitlines():
        parts = line.split("\t", 2)
        if len(parts) == 3:
            rows.setdefault(parts[1], {})[parts[0]] = parts[2]
    return rows


def replay(image, suites, arrays, t=2, baseline=BASE_IMAGE):
    """{key: {kind, detail}} for every suite and array that does not reproduce 4.7.0.0."""
    found = {}
    for suite in suites:
        kind, detail = replay_suite(image, suite)
        print(f"suite {suite}: {kind}", flush=True)
        if kind != "pass":
            found[f"suite:{suite}"] = {"kind": kind, "detail": detail}
    tmp = Path(tempfile.mkdtemp(prefix="gatk-drift-"))
    try:
        # One set of inputs, made by the pinned GATK: made on each side, they carry two dates and
        # another tool's changes into every row that passes their header on.
        fixtures = run_array.build_fixtures(tmp) if arrays else None
        for tool in arrays:
            base = array_corpus(baseline, tool, t, tmp / f"{tool}.base", fixtures)
            head = array_corpus(image, tool, t, tmp / f"{tool}.head", fixtures)
            rows = sorted((r for r in base if base[r].get("reference") != head.get(r, {}).get("reference")),
                          key=int)
            print(f"array {tool}: {len(rows)}/{len(base)} rows differ", flush=True)
            if rows:
                found[f"array:{tool}"] = {
                    "kind": "content",
                    "detail": "rows " + ", ".join(rows[:20]) + (" ..." if len(rows) > 20 else "")
                    + f"; row {rows[0]}: "
                    + first_difference(base[rows[0]].get("reference", ""),
                                       head.get(rows[0], {}).get("reference", "")),
                    "rows": len(rows), "of": len(base),
                }
    finally:
        shutil.rmtree(tmp, ignore_errors=True)    # the containers' root owns part of it
    return found


# --- bisect --------------------------------------------------------------------------------------

class OutOfTime(Exception):
    pass


# What a refused or lost download says, from git, git-lfs, Gradle and Docker.
NETWORK = re.compile(r"returned error: (403|429|5\d\d)|status code (403|429|5\d\d)|Could not (GET|HEAD)|"
                     r"unable to access|Could not resolve host|[Tt]oo [Mm]any [Rr]equests|timed out")


def diverges(clones, cache, seq, i, keys, t):
    """{key: bool} at state i, or None when that state does not build."""
    state = state_at(seq, i)
    tag = f"gatk-rs-drift:s{i}"
    try:
        build_image(build_jar(clones, state, cache, Path(cache) / f"state-{i}.jar"), tag)
    except RuntimeError as error:
        if NETWORK.search(str(error)):
            raise OutOfTime(f"state {i} ({state_str(state)}) could not be fetched: {str(error)[-300:]}")
        print(f"state {i} ({state_str(state)}) does not build: {str(error)[-1500:]}", flush=True)
        return None
    plain = {k: k.removeprefix("heads:") for k in keys}
    suites = [v.split(":", 1)[1] for v in plain.values() if v.startswith("suite:")]
    arrays = [v.split(":", 1)[1] for v in plain.values() if v.startswith("array:")]
    bad = replay(tag, suites, arrays, t)
    return {k: plain[k] in bad for k in keys}


def signature(item):
    """The failure line shared by every suite one cause breaks the same way, or None."""
    for part in (item or {}).get("detail", "").split(" / "):
        if re.search(r"Exception|Error\b|NoSuch", part) and not re.search(r"\.java:\d+: error:", part):
            return re.sub(r"\d+", "#", part)[:200]
    return None


def bisect(clones, cache, keys, t, details=None, budget=None):
    """{key: verdict}; one search shared by every key. Keys left when `budget` seconds run out get
    no verdict and are searched again on the next run.

    Keys that fail with the same exception line in the same range are searched once, through the
    first of them: a dependency head that breaks GATK breaks every suite that touches the class.
    """
    seq = sequence(clones)
    n_gatk = gatk_commits(seq)
    span = {k: (n_gatk, len(seq)) if k.startswith("heads:") else (0, n_gatk) for k in keys}
    deadline = None if budget is None else time.monotonic() + budget
    memo = {}
    result = {}
    groups = {}
    for k in keys:
        sig = signature((details or {}).get(k))
        groups.setdefault((span[k], sig or k), []).append(k)
    leads = {members[0]: members for members in groups.values()}
    # GATK's own keys first: the search advances the first open key, and a budget spent on a
    # dependency head must not starve them.
    keys = sorted(leads, key=lambda k: k.startswith("heads:"))

    def at(i, todo):
        need = [k for k in todo if (i, k) not in memo]
        if need:
            if deadline is not None and time.monotonic() > deadline:
                raise OutOfTime("the budget is spent")
            answer = diverges(clones, cache, seq, i, need, t)
            for k in need:
                memo[(i, k)] = None if answer is None else answer[k]
        return {k: memo[(i, k)] for k in todo}

    try:
        # Both ends of every range at once, so a state that ends one range and starts another is
        # built once. A divergence the nightly replay saw once must be seen again at the head before
        # it is blamed on anyone: a replay starved by a busy runner can fail a suite that then passes.
        ends = {}
        for k in keys:
            for i in span[k]:
                ends.setdefault(i, []).append(k)
        for i in sorted(ends):
            at(i, ends[i])
        at_head = {k: memo[(span[k][1], k)] for k in keys}
        at_pins = {k: memo[(span[k][0], k)] for k in keys}
        result.update({k: {"verdict": "did not reproduce at the head"} for k in keys if at_head[k] is False})
        keys = [k for k in keys if at_head[k] is not False]
        result.update({k: {"verdict": "diverges at the pins already"} for k in keys if at_pins[k]})
        result.update({k: {"verdict": "the good end does not build"} for k in keys if at_pins[k] is None})
        bounds = {k: list(span[k]) for k in keys if at_pins[k] is False}  # lo reproduces, hi diverges
        search(seq, bounds, at, result)
    except OutOfTime as why:
        print(f"{why}: {len(leads) - len(result)} search(es) left for the next run", flush=True)
    for lead, members in leads.items():
        if lead in result:
            for k in members[1:]:
                result[k] = {**result[lead], "via": lead}
    return result


def search(seq, bounds, at, result):
    while any(hi - lo > 1 for lo, hi in bounds.values()):
        open_ = [k for k, (lo, hi) in bounds.items() if hi - lo > 1]
        lo, hi = bounds[open_[0]]
        mid = (lo + hi) // 2
        answer = at(mid, [k for k in open_ if bounds[k][0] < mid < bounds[k][1]])
        if all(v is None for v in answer.values()):
            # An unbuildable state: step to its neighbours before giving the range up.
            for probe in (mid + 1, mid - 1):
                if lo < probe < hi:
                    answer = at(probe, list(answer))
                    if any(v is not None for v in answer.values()):
                        mid = probe
                        break
            else:
                for k in answer:
                    result[k] = {"verdict": "unbuildable range", "range": [seq[lo][1:] if lo else None,
                                                                         seq[hi - 1][1:]]}
                    bounds.pop(k)
                continue
        for k, bad in answer.items():
            if bad is None:
                continue
            bounds[k][1 if bad else 0] = mid
        for k in [k for k, (lo, hi) in bounds.items() if hi - lo == 1]:
            lo, hi = bounds.pop(k)
            project, sha, subject = seq[hi - 1]
            result[k] = {"verdict": "culprit", "project": project, "sha": sha, "subject": subject,
                         "state": state_str(state_at(seq, hi)), "candidates": 1}
    for k, (lo, hi) in bounds.items():
        project, sha, subject = seq[hi - 1]
        result[k] = {"verdict": "culprit", "project": project, "sha": sha, "subject": subject,
                     "state": state_str(state_at(seq, hi)), "candidates": hi - lo}


# --- report --------------------------------------------------------------------------------------

def gh(*args):
    return sh(["gh", *args]).stdout


def open_issues(repo, label=LABEL, state="open"):
    return json.loads(gh("issue", "list", "--repo", repo, "--label", label, "--state", state,
                         "--limit", "500", "--json", "number,title,body"))


def decided_keys(repo):
    """The keys of the closed issues whose decision was taken at the present pins."""
    return {key for issue in open_issues(repo, DECIDED, "closed") if PINS_MARK in (issue["body"] or "")
            for key in marker_keys(issue["body"])}


def marker_keys(body):
    return set(re.findall(r"<!-- drift-key: (\S+) -->", body or ""))


def issue_body(culprit, items, heads):
    lines = []
    if culprit.get("verdict") == "culprit":
        lines += [
            f"Upstream {culprit['project']} commit `{culprit['sha'][:12]}` "
            f"`{culprit['subject'].replace('`', '')}` changes output that 4.7.0.0 produced and the "
            "port reproduces.",
            "",
            "Found by bisection over the upstream commits since the pins "
            "(GATK 4.7.0.0, htsjdk 5.0.0, Picard 3.5.0); the culprit's own state diverges and the "
            "state before it does not.",
        ]
    else:
        lines += [f"Bisection gave no single commit: {culprit.get('verdict')}."]
    lines += ["", "| what diverges | kind | detail |", "|---|---|---|"]
    for key, item in sorted(items.items()):
        detail = re.sub(r"\s+", " ", item.get("detail", ""))[:600].replace("|", "/").replace("`", "'")
        if item.get("via"):
            detail = f"same failure line as {item['via']}, not searched itself: {detail}"
        lines.append(f"| `{key}` | {item['kind']} | `{detail}` |")
    lines += [
        "",
        "Upstream heads at this run: " + ", ".join(f"{p} `{s[:12]}`" for p, s in heads.items()) + ".",
        "",
        "To reproduce: `python3 tools/drift/drift.py jar --state "
        + culprit.get("state", "head")
        + " --out oracle.jar`, then `drift.py image` and `tools/conformance/run_suite.py "
        "--oracle-image <tag> --suites <id>`. A divergence here is a measurement of upstream, not a "
        "failure of the port: decide whether the port follows, write it here, and close with the label "
        f"`{DECIDED}`, which keeps these checks known until the pins move.",
        "",
        PINS_MARK,
    ]
    lines += [f"<!-- drift-key: {k} -->" for k in sorted(items)]
    if culprit.get("sha"):
        lines.append(f"<!-- drift-culprit: {culprit['sha']} -->")
    return "\n".join(lines) + "\n"


def report(repo, covered, results, bisected, heads, dry_run):
    """Open one issue per culprit, add new divergences to it, close what no longer diverges.

    An issue is closed only when this run replayed every key it holds, so a partial run (a
    dispatch with a few suites) never closes what it did not look at.
    """
    issues = [] if dry_run and not repo else open_issues(repo)
    by_culprit, known = {}, {key: None for key in (decided_keys(repo) if repo else ())}
    for issue in issues:
        culprit = re.search(r"<!-- drift-culprit: (\w+) -->", issue["body"] or "")
        if culprit:
            by_culprit[culprit.group(1)] = issue
        for key in marker_keys(issue["body"]):
            known[key] = issue
    groups = {}
    for key, item in results.items():
        if key in known:
            continue  # in an open issue, which stays as it is, or decided
        verdict = bisected.get(key)
        if verdict is None:
            print(f"{key}: not bisected yet; searched on a later run, no issue", flush=True)
            continue
        if verdict["verdict"] == "did not reproduce at the head":
            print(f"{key}: diverged once, not on the retry; no issue", flush=True)
            continue
        group = verdict.get("sha") or verdict["verdict"]
        groups.setdefault(group, (verdict, {}))[1][key] = {**item, "via": verdict.get("via")}
    actions = []
    for group, (verdict, items) in groups.items():
        existing = by_culprit.get(group)
        if existing:
            items = {**{k: {"kind": "content", "detail": "reported earlier"}
                        for k in marker_keys(existing["body"])}, **items}
            actions.append(("edit", existing["number"], None, issue_body(verdict, items, heads)))
        else:
            title = (f"Upstream drift: {verdict['project']} {verdict['sha'][:10]} changes "
                     f"{len(items)} conformance check(s)" if verdict.get("sha")
                     else f"Upstream drift: {len(items)} check(s), {verdict['verdict']}")
            actions.append(("create", None, title, issue_body(verdict, items, heads)))
    for issue in issues:
        keys = marker_keys(issue["body"])
        if keys and keys <= covered and not keys & set(results):
            heads_text = ", ".join(f"{p} `{s[:12]}`" for p, s in heads.items())
            actions.append(("close", issue["number"], None,
                            f"No longer diverges at upstream heads {heads_text}."))
    if actions and not dry_run:
        gh("label", "create", LABEL, "--repo", repo, "--force", "--color", "d93f0b",
           "--description", "upstream GATK, Picard or htsjdk output moved away from the pins")
    for verb, number, title, body in actions:
        print(f"--- {verb} {number or ''} {title or ''}\n{body}", flush=True)
        if dry_run:
            continue
        if verb == "create":
            gh("issue", "create", "--repo", repo, "--label", LABEL, "--title", title, "--body", body)
        elif verb == "edit":
            gh("issue", "edit", str(number), "--repo", repo, "--body", body)
        else:
            gh("issue", "close", str(number), "--repo", repo, "--comment", body)
    return actions


# --- command line --------------------------------------------------------------------------------

def main(argv):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--clones", default=os.environ.get("DRIFT_CLONES", "/tmp/drift/clones"))
    ap.add_argument("--cache", default=os.environ.get("DRIFT_CACHE", "/tmp/drift/cache"))
    sub = ap.add_subparsers(dest="command", required=True)
    sub.add_parser("commits")
    p = sub.add_parser("jar")
    p.add_argument("--state", default="head",
                   help="`head`, `gatk-head`, `pins`, or gatk=..,htsjdk=..,picard=..")
    p.add_argument("--out", required=True)
    p = sub.add_parser("image")
    p.add_argument("--jar", required=True)
    p.add_argument("--tag", required=True)
    p = sub.add_parser("replay")
    p.add_argument("--image", required=True)
    p.add_argument("--suites", default="")
    p.add_argument("--arrays", default="")
    p.add_argument("--t", type=int, default=2)
    p.add_argument("--prefix", default="", help="`heads:` for the replay of the all-heads oracle")
    p.add_argument("--out", required=True)
    p = sub.add_parser("bisect")
    p.add_argument("--results", nargs="+", required=True)
    p.add_argument("--known", help="keys to skip, one per line (already in an open issue)")
    p.add_argument("--t", type=int, default=2)
    p.add_argument("--budget-minutes", type=float, help="start no new state after this long")
    p.add_argument("--out", required=True)
    p = sub.add_parser("report")
    p.add_argument("--results", nargs="+", required=True)
    p.add_argument("--bisect")
    p.add_argument("--repo", default=os.environ.get("GITHUB_REPOSITORY", ""))
    p.add_argument("--dry-run", action="store_true")
    p = sub.add_parser("known", help="print the keys open or decided issues hold")
    p.add_argument("--repo", default=os.environ.get("GITHUB_REPOSITORY", ""))
    args = ap.parse_args(argv)
    Path(args.cache).mkdir(parents=True, exist_ok=True)

    def merged(paths):
        """(covered keys, {key: divergence}) over every shard's replay output."""
        covered, diverged = set(), {}
        for path in paths:
            shard = json.loads(Path(path).read_text())
            covered |= set(shard["covered"])
            diverged.update(shard["diverged"])
        # A key the GATK-head oracle already moves is GATK's doing, whatever the dependency heads do.
        diverged = {k: v for k, v in diverged.items()
                    if not (k.startswith("heads:") and k.removeprefix("heads:") in diverged)}
        return covered, diverged

    if args.command == "commits":
        ensure_clones(args.clones)
        for project, sha, subject in sequence(args.clones):
            print(f"{project} {sha[:12]} {subject}")
        print("heads: " + json.dumps({p: head_of(args.clones, p) for p in ORDER}))
    elif args.command == "jar":
        ensure_clones(args.clones)
        if args.state == "head":
            state = {p: head_of(args.clones, p) for p in ORDER}
        elif args.state == "gatk-head":
            state = {**PINS, "gatk": head_of(args.clones, "gatk")}
        elif args.state == "pins":
            state = dict(PINS)
        else:
            state = parse_state(args.state)
        build_jar(args.clones, state, args.cache, args.out)
        print(state_str(state))
    elif args.command == "image":
        build_image(args.jar, args.tag)
    elif args.command == "replay":
        suites, arrays = args.suites.split(), args.arrays.split()
        found = {args.prefix + k: v for k, v in replay(args.image, suites, arrays, args.t).items()}
        covered = [f"{args.prefix}suite:{s}" for s in suites] + [f"{args.prefix}array:{a}" for a in arrays]
        Path(args.out).write_text(json.dumps({"covered": covered, "diverged": found}, indent=1) + "\n")
    elif args.command == "bisect":
        _, results = merged(args.results)
        known = set(Path(args.known).read_text().split()) if args.known else set()
        keys = sorted(set(results) - known)
        ensure_clones(args.clones)
        budget = args.budget_minutes * 60 if args.budget_minutes else None
        out = bisect(args.clones, args.cache, keys, args.t, results, budget) if keys else {}
        Path(args.out).write_text(json.dumps(out, indent=1) + "\n")
    elif args.command == "report":
        covered, results = merged(args.results)
        bisected = json.loads(Path(args.bisect).read_text()) if args.bisect else {}
        heads = {p: head_of(args.clones, p) for p in ORDER} if Path(args.clones).exists() else {}
        report(args.repo, covered, results, bisected, heads, args.dry_run)
    elif args.command == "known":
        open_keys = {key for issue in open_issues(args.repo) for key in marker_keys(issue["body"])}
        print("\n".join(sorted(open_keys | decided_keys(args.repo))))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
