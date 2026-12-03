#!/usr/bin/env python3
"""Generate t-wise covering arrays over a tool's arguments, from the generated inventory.

Why this exists: HaplotypeCaller has 174 arguments, so "every parameter" cannot mean every
combination (2^174 of them for the booleans alone). Combinatorial interaction testing is the
established answer: cover every *t-way* interaction at least once, with a number of rows that
grows logarithmically in the number of arguments rather than exponentially. The program commits to
t=2 everywhere and t=3 on the critical path, and this is what produces those rows.

The algorithm is IPOG (In-Parameter-Order-General, Lei et al.), which builds a t-way array for the
first t parameters and then grows it one parameter at a time: horizontally, by extending existing
rows with the value that covers the most still-uncovered tuples, and vertically, by adding rows for
whatever is left. It is deterministic here: ties break on the first candidate in declared order, so
the same inventory always yields the same array and a regenerated array is diffable.

Correctness is not assumed. `--verify` enumerates every t-way tuple of the domain and asserts the
array covers it; that check is exhaustive rather than sampled, and it is what makes a coverage
claim a measurement.

    python3 tools/coverage/covering.py --tool CollectQualityYieldMetrics --t 2
    python3 tools/coverage/covering.py --tool CollectQualityYieldMetrics --t 2 --verify
    python3 tools/coverage/covering.py --tool CollectQualityYieldMetrics --json out.json
"""

import argparse
import itertools
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import domains  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
INVENTORY = REPO / "tools" / "inventory" / "generated" / "inventory.json"


def load_tool(name, inventory_path=None):
    """The inventory entry for the tool `name`; exits with a message when there is none."""
    with open(inventory_path or INVENTORY) as fh:
        inventory = json.load(fh)
    for tool in inventory["tools"]:
        if tool["name"] == name:
            return tool
    raise SystemExit(f"no tool {name!r} in the inventory")


def tuples_of(params, domain, t):
    """Every t-way combination of values, as (parameter-tuple, value-index-tuple)."""
    for combo in itertools.combinations(params, t):
        index_ranges = [range(len(domain[p])) for p in combo]
        for indices in itertools.product(*index_ranges):
            yield combo, indices


def _covered_by(row, combo, indices):
    """Whether `row` assigns every parameter of `combo` its value index from `indices`."""
    return all(row.get(p) == i for p, i in zip(combo, indices))


def constraints_for(declared, tool_name):
    """The clauses that apply to this tool.

    A clause without `tools` is global. Scoping matters: a queryname-sorted BAM is an invalid input
    for a coordinate-requiring collector and a perfectly ordinary one for SortSam or SamToFastq, so
    forbidding it everywhere would delete a dimension those tools need.
    """
    out = []
    for clause in declared:
        scope = clause.get("tools")
        if scope is None or tool_name in scope:
            out.append(clause)
    return out


def compile_constraints(declared, domain, excluded):
    """Turn declared value constraints into index constraints over the array's parameters.

    A constraint forbids a *combination*: `--FLOW_MODE=true` alone, or a queryname input together
    with `--ASSUME_SORTED=false`. Without them, an array over a tool that refuses such rows spends
    most of its rows being rejected: eight of `CollectQualityYieldMetrics`'s eleven were, and a
    coverage figure that counts rows which could never produce output overstates itself
    (picard-rs decision 0009).

    Three cases for a constraint that names a parameter the array does not vary:

    * the parameter is held at the forbidden value, so the clause is always half-satisfied and the
      remaining keys carry it;
    * the parameter is held at some other value, so the clause can never fire and is dropped;
    * the parameter is not in the tool at all, so the clause is dropped.

    All three are reported rather than applied silently, because a constraint that quietly does
    nothing is indistinguishable from one that works.
    """
    held = {e["argument"]: e.get("held_at") for e in excluded}
    compiled, notes = [], []
    for clause in declared:
        forbid = clause.get("forbid", {})
        indices, drop = {}, None
        for name, value in forbid.items():
            if name in domain:
                match = [i for i, (_, v) in enumerate(domain[name]) if str(v) == str(value)]
                if not match:
                    drop = f"{name}={value} is not in that argument's domain"
                    break
                indices[name] = match[0]
            elif name in held:
                if str(held[name]) != str(value):
                    drop = f"{name} is held at {held[name]}, so the clause can never fire"
                    break
                notes.append(
                    f"{name} is held at the forbidden value {value}; clause still applies"
                )
            else:
                drop = f"{name} is not an argument of this tool"
                break
        if drop:
            notes.append(f"dropped constraint {forbid}: {drop}")
            continue
        if not indices:
            # Every key was held at its forbidden value: the whole tool is forbidden, which is a
            # statement about the fixtures rather than about the array.
            notes.append(f"constraint {forbid} is satisfied by the held values alone")
            continue
        compiled.append({"indices": indices, "why": clause.get("why", "")})
    return compiled, notes


def violates(assignment, constraints):
    """True when a (possibly partial) assignment satisfies every key of some forbidden clause."""
    for clause in constraints:
        indices = clause["indices"]
        if all(assignment.get(p) == i for p, i in indices.items()):
            return True
    return False


class Feasibility:
    """Which partial rows can still be completed into a row that fires no clause.

    A partial row that fires no clause can still have no completion: `counts.tsv` forbids HDF5 and
    `other.fasta` forbids TSV, so a row holding both leaves `--format` no value. The generator used
    to fill such a parameter with its first value anyway, emitting a row the clauses forbid. Asking
    this instead of `violates` before a value goes into a row keeps every row completable.

    The clauses split the parameters into groups that share none, and each group is solved alone,
    so a conflict between two parameters never makes the search walk every parameter between them.
    """

    def __init__(self, params, domain, constraints):
        self.domain = domain
        group_of = {}
        for clause in constraints:
            merged = set(clause["indices"])
            for k in clause["indices"]:
                merged |= group_of.get(k, set())
            for k in merged:
                group_of[k] = merged
        self.group_of = {p: frozenset(g) for p, g in group_of.items()}
        self.groups = {}
        for p in params:
            g = self.group_of.get(p)
            if g is not None and g not in self.groups:
                self.groups[g] = (
                    [q for q in params if q in g],
                    [c for c in constraints if next(iter(c["indices"])) in g],
                )
        self.cache = {}
        if any(self._solve(g, {}) is None for g in self.groups):
            raise SystemExit("the constraints forbid every row")

    def _solve(self, group, row):
        """The first values, in declared order, for `group`'s parameters `row` leaves unset that
        fire none of its clauses; None when there are none."""
        members, clauses = self.groups[group]
        fixed = tuple(row.get(p) for p in members)
        key = (group, fixed)
        if key not in self.cache:
            current = {p: v for p, v in zip(members, fixed) if v is not None}
            free = [p for p in members if p not in current]

            def search(n):
                if n == len(free):
                    return True
                for value in range(len(self.domain[free[n]])):
                    current[free[n]] = value
                    if not violates(current, clauses) and search(n + 1):
                        return True
                del current[free[n]]
                return False

            ok = not violates(current, clauses) and search(0)
            self.cache[key] = {p: current[p] for p in free} if ok else None
        return self.cache[key]

    def feasible(self, row, changed):
        """Whether `row` has a completion, given that it had one before `changed` were set."""
        groups = {self.group_of[p] for p in changed if p in self.group_of}
        return all(self._solve(g, row) is not None for g in groups)

    def completion(self, row):
        """The first permitted values, in declared order, for every clause-bound parameter `row`
        leaves unset; None when there are none."""
        out = {}
        for group in self.groups:
            fill = self._solve(group, row)
            if fill is None:
                return None
            out.update(fill)
        return out


def ipog(params, domain, t, constraints=()):
    """Build a t-way covering array. Rows are {parameter: value index}; None means unset."""
    if len(params) < t:
        raise SystemExit(f"{len(params)} parameters cannot support t={t}")
    can = Feasibility(params, domain, constraints)

    # Step 1: the exhaustive array over the first t parameters, minus the forbidden rows.
    head, rest = params[:t], params[t:]
    rows = [
        dict(zip(head, indices))
        for indices in itertools.product(*[range(len(domain[p])) for p in head])
        if can.feasible(dict(zip(head, indices)), head)
    ]
    if not rows:
        raise SystemExit(
            f"the constraints forbid every combination of the first {t} arguments "
            f"({', '.join(head)}); reorder or relax them"
        )

    for param in rest:
        covered_params = [p for p in rows[0]]
        # The tuples this new parameter introduces: it, paired with any t-1 of the covered ones.
        pending = set()
        for others in itertools.combinations(covered_params, t - 1):
            for indices in itertools.product(*[range(len(domain[p])) for p in others]):
                for value in range(len(domain[param])):
                    assignment = dict(zip(others + (param,), indices + (value,)))
                    # A tuple no permitted row can hold is left out; verify reports it as forbidden.
                    if not can.feasible(assignment, assignment):
                        continue
                    pending.add((others + (param,), indices + (value,)))

        # Horizontal growth: extend each existing row with its best value. Every row is completable,
        # so some value of this parameter keeps it so.
        for row in rows:
            if not pending:
                break
            best_value, best_gain, best_hit = None, -1, set()
            for value in range(len(domain[param])):
                if not can.feasible({**row, param: value}, (param,)):
                    continue
                hit = {
                    (combo, indices)
                    for combo, indices in pending
                    if indices[-1] == value
                    and all(row.get(p) == i for p, i in zip(combo[:-1], indices[:-1]))
                }
                if len(hit) > best_gain:
                    best_value, best_gain, best_hit = value, len(hit), hit
            row[param] = best_value
            pending -= best_hit

        # Vertical growth: one row per tuple still uncovered, merged where rows do not conflict.
        for combo, indices in sorted(pending, key=lambda x: (tuple(x[0]), x[1])):
            assignment = dict(zip(combo, indices))
            for row in rows:
                if all(row.get(p) in (None, v) for p, v in assignment.items()) and can.feasible(
                    {**row, **assignment}, assignment
                ):
                    row.update(assignment)
                    break
            else:
                rows.append(dict(assignment))

    # Any parameter left unset in a row takes its first permitted value, in declared order (the
    # first permitted completion): an unset parameter would mean the tool runs with the argument
    # absent, which is a different test than the array claims.
    for row in rows:
        fill = can.completion(row)
        for param in params:
            row.setdefault(param, fill.get(param, 0))
    return rows


def verify(rows, params, domain, t, constraints=()):
    """Exhaustively check that every permitted t-way tuple appears in some row.

    Forbidden tuples are counted separately and never reported missing: a tuple the tool refuses is
    not coverage that was skipped, it is coverage that does not exist. Reporting it as missing
    would make a correct array look broken; folding it into the denominator would make an
    incomplete one look finished.

    A tuple no clause names alone but that no permitted row can hold (the clauses together forbid
    it) is forbidden too; `implied` names the smallest part of each such tuple that is, which is
    the clause nobody declared. `violating` lists the rows that fire a clause or leave a parameter
    unset: the array claims those runs, and the tool refuses them or runs something else.
    """
    can = Feasibility(params, domain, constraints)
    missing, forbidden, total, implied = [], 0, 0, set()
    for combo, indices in tuples_of(params, domain, t):
        if violates(dict(zip(combo, indices)), constraints):
            forbidden += 1
            continue
        if any(_covered_by(row, combo, indices) for row in rows):
            total += 1
        elif not can.feasible(dict(zip(combo, indices)), combo):
            forbidden += 1
            pairs = list(zip(combo, indices))
            implied.add(next(
                sub for k in range(1, t + 1) for sub in itertools.combinations(pairs, k)
                if not can.feasible(dict(sub), dict(sub))
            ))
        else:
            total += 1
            missing.append((combo, indices))
    violating = [
        n for n, row in enumerate(rows)
        if any(row.get(p) is None for p in params) or violates(row, constraints)
    ]
    return total, missing, forbidden, sorted(implied), violating


def as_arguments(row, domain):
    """Render one row as the argument list a runner would pass."""
    return [f"{param}={domain[param][index][1]}" for param, index in sorted(row.items())]


def report(tool, domain, excluded, rows, t, total_tuples, missing, numeric_policy,
           forbidden=0, constraint_notes=()):
    """The JSON report for one tool's array: its counts, coverage share, exclusions and rows."""
    covered = total_tuples - len(missing)
    return {
        "tool": tool["name"],
        "origin": tool["origin"],
        "t": t,
        "numeric_policy": numeric_policy,
        "arguments_total": len(tool["arguments"]),
        "arguments_in_array": len(domain),
        "arguments_excluded": len(excluded),
        "excluded": excluded,
        "rows": len(rows),
        "tuples_total": total_tuples,
        "tuples_covered": covered,
        "tuples_forbidden": forbidden,
        "constraint_notes": list(constraint_notes),
        "coverage": round(covered / total_tuples, 6) if total_tuples else 0.0,
        "array": [
            {
                "row": n,
                "labels": {p: domain[p][i][0] for p, i in sorted(row.items())},
                "arguments": as_arguments(row, domain),
            }
            for n, row in enumerate(rows)
        ],
    }


def summarize_all(inventory_path, t, fixtures, numeric_policy, limit=None, excluded_by_hand=None,
                  declared_constraints=(), per_tool_fixtures=None):
    """Size the whole coverage programme: rows per tool, and the total across the inventory.

    This is the number the plan needs and did not have. A tool's row count is how many oracle runs
    its t-wise claim costs, so the sum is the size of the coverage programme in runs, and the
    excluded-argument column says how much of each tool the claim leaves out.
    """
    with open(inventory_path or INVENTORY) as fh:
        inventory = json.load(fh)

    rows_total = args_in = args_out = 0
    per_tool = []
    for tool in inventory["tools"][:limit]:
        # A tool that declares its own fixture values gets them here, so sizing the programme
        # counts the array a tool will actually run rather than the one its shared paths imply.
        own = domains.for_tool(fixtures, per_tool_fixtures or {}, tool["name"])
        tool = domains.with_hidden(tool, per_tool_fixtures or {})
        domain, excluded = domains.build(tool, own, numeric_policy, excluded_by_hand)
        params = sorted(domain)
        if len(params) < t:
            per_tool.append(
                {"tool": tool["name"], "rows": None, "in_array": len(params),
                 "excluded": len(excluded), "note": f"fewer than t={t} usable arguments"}
            )
            args_out += len(excluded)
            continue
        constraints, _ = compile_constraints(
            constraints_for(declared_constraints, tool["name"]), domain, excluded
        )
        rows = ipog(params, domain, t, constraints)
        rows_total += len(rows)
        args_in += len(params)
        args_out += len(excluded)
        per_tool.append(
            {"tool": tool["name"], "rows": len(rows), "in_array": len(params),
             "excluded": len(excluded), "note": None}
        )
    return {
        "t": t,
        "numeric_policy": numeric_policy,
        "tools": len(per_tool),
        "tools_sized": sum(1 for e in per_tool if e["rows"] is not None),
        "oracle_runs": rows_total,
        "arguments_in_arrays": args_in,
        "arguments_excluded": args_out,
        "per_tool": per_tool,
    }


def verify_committed(paths, fixtures_path, inventory_path=None):
    """The rows of the committed arrays at `paths` that fire a clause of `fixtures_path`, as text.

    `--verify` checks the rows the generator writes now; the runners read the committed ones, and
    a committed row that fires a clause is a run the tool refuses before it measures anything. A
    row whose labels the domain no longer has is reported too: the fixtures moved and the array
    was not regenerated, so no clause can be checked against it.
    """
    raw = json.load(open(fixtures_path))
    fixtures, hand_excluded, per_tool = domains.load_fixtures(raw)
    with open(inventory_path or INVENTORY) as fh:
        tools = {tool["name"]: tool for tool in json.load(fh)["tools"]}
    problems = []
    for path in paths:
        array = json.load(open(path))
        if array["tool"] not in tools:
            problems.append(f"{path}: no tool {array['tool']!r} in the inventory")
            continue
        tool = domains.with_hidden(tools[array["tool"]], per_tool)
        own = domains.for_tool(fixtures, per_tool, tool["name"])
        domain, excluded = domains.build(tool, own, array["numeric_policy"], hand_excluded)
        constraints, _ = compile_constraints(
            constraints_for(raw.get("constraints", []), tool["name"]), domain, excluded
        )
        labels = {p: [label for label, _ in domain[p]] for p in domain}
        for entry in array["array"]:
            try:
                row = {p: labels[p].index(entry["labels"][p]) for p in domain}
            except (KeyError, ValueError):
                problems.append(f"{path} row {entry['row']}: its labels are not the domain's; "
                                "regenerate the array")
                continue
            for clause in constraints:
                if all(row[p] == i for p, i in clause["indices"].items()):
                    fired = " ".join(f"{p}={domain[p][i][1]}" for p, i in clause["indices"].items())
                    problems.append(f"{path} row {entry['row']} fires {fired}: {clause['why']}")
    return problems


def self_test():
    """Plant what the checks exist to catch, and assert each is caught."""
    import tempfile

    # --a=x forbids --b=x and --c=x forbids --b=y, so no row holds --a=x with --c=x. IPOG used to
    # leave --b unset in such a row and then fill it with x anyway, firing the first clause.
    domain = {p: [("x", "x"), ("y", "y")] for p in ("--a", "--b", "--c")}
    params = sorted(domain)
    clauses = [{"indices": {"--a": 0, "--b": 0}}, {"indices": {"--b": 1, "--c": 0}}]
    rows = ipog(params, domain, 2, clauses)
    total, missing, forbidden, implied, violating = verify(rows, params, domain, 2, clauses)
    assert (total, missing, forbidden, violating) == (9, [], 3, []), (total, missing, violating)
    assert implied == [(("--a", 0), ("--c", 0))], implied
    planted = verify(rows + [{"--a": 0, "--b": 0, "--c": 0}], params, domain, 2, clauses)
    assert planted[4] == [len(rows)], planted

    fixtures = REPO / "tools" / "coverage" / "fixtures.json"
    committed = REPO / "tools" / "coverage" / "arrays" / "CollectReadCounts.t2.json"
    assert verify_committed([committed], fixtures) == [], "the committed array fires a clause"
    array = json.load(open(committed))
    raw = json.load(open(fixtures))
    values, hand_excluded, per_tool = domains.load_fixtures(raw)
    tool = domains.with_hidden(load_tool(array["tool"]), per_tool)
    own = domains.for_tool(values, per_tool, tool["name"])
    built, _ = domains.build(tool, own, array["numeric_policy"], hand_excluded)
    clause = next(c["forbid"] for c in raw["constraints"] if array["tool"] in c.get("tools", ()))
    for name, value in clause.items():
        array["array"][0]["labels"][name] = next(
            label for label, v in built[name] if str(v) == str(value)
        )
    with tempfile.TemporaryDirectory() as tmp:
        planted_path = Path(tmp) / committed.name
        planted_path.write_text(json.dumps(array))
        problems = verify_committed([planted_path], fixtures)
    planted_text = " ".join(f"{name}={value}" for name, value in clause.items())
    assert any(f" row 0 fires {planted_text}:" in p for p in problems), problems
    print("covering: self-test passed")
    return 0


def main(argv):
    """Build and print one tool's covering array, or size every tool with `--all`.

    With `--json` the full report (or the `--all` summary) is also written. Returns 0 on success,
    and 1 when the tool has fewer usable arguments than `--t` or a checked array misses a tuple or
    holds a row that fires a clause. `--verify-committed` checks the committed arrays' rows instead,
    and `--self-test` plants a violation for each check to catch.
    """
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tool")
    ap.add_argument("--all", action="store_true", help="size every tool in the inventory")
    ap.add_argument("--t", type=int, default=2)
    ap.add_argument(
        "--numeric-policy",
        choices=("strict", "perturb"),
        default="strict",
        help="what to do with a numeric argument that has a default and no declared bounds. "
        "strict holds it at its default and excludes it; perturb also offers default +/- one step "
        "(see domains.py for why that is legitimate in a differential test)",
    )
    ap.add_argument("--inventory")
    ap.add_argument(
        "--fixtures",
        help="JSON mapping argument name to the values a repository is willing to pass for it. "
        "Path-typed arguments have no domain without one.",
    )
    ap.add_argument("--verify", action="store_true", help="exhaustively check the array")
    ap.add_argument(
        "--verify-committed",
        action="store_true",
        help="check every committed array (or --tool's) against the --fixtures clauses: "
        "exit 1 when a row fires one",
    )
    ap.add_argument("--self-test", action="store_true", help="plant violations and catch them")
    ap.add_argument("--json", help="write the full report here")
    args = ap.parse_args(argv)
    if args.self_test:
        return self_test()
    if args.verify_committed:
        if not args.fixtures:
            ap.error("--verify-committed needs --fixtures")
        arrays = REPO / "tools" / "coverage" / "arrays"
        paths = sorted(arrays.glob("*.json")) + sorted((arrays / "picard").glob("*.json"))
        if args.tool:
            paths = [p for p in paths if p.name.split(".")[0] == args.tool]
        problems = verify_committed(paths, args.fixtures, args.inventory)
        for problem in problems:
            print(f"  VIOLATING {problem}")
        print(f"{len(paths)} committed arrays, clauses fired by their rows={len(problems)}")
        return 1 if problems or not paths else 0
    if not args.tool and not args.all:
        ap.error("pass --tool <name> or --all")

    raw_fixtures = json.load(open(args.fixtures)) if args.fixtures else {}
    fixtures, hand_excluded, per_tool_fixtures = domains.load_fixtures(raw_fixtures)
    declared_constraints = (
        raw_fixtures.get("constraints", []) if isinstance(raw_fixtures, dict) else []
    )

    if args.all:
        summary = summarize_all(
            args.inventory, args.t, fixtures, args.numeric_policy,
            excluded_by_hand=hand_excluded, declared_constraints=declared_constraints,
            per_tool_fixtures=per_tool_fixtures,
        )
        print(
            f"t={summary['t']} policy={summary['numeric_policy']} "
            f"tools sized={summary['tools_sized']}/{summary['tools']} "
            f"oracle runs={summary['oracle_runs']} "
            f"arguments in arrays={summary['arguments_in_arrays']} "
            f"excluded={summary['arguments_excluded']}"
        )
        widest = sorted(
            (e for e in summary["per_tool"] if e["rows"]), key=lambda e: -e["rows"]
        )[:10]
        print(f"\n{'tool':44} {'rows':>6} {'in array':>9} {'excluded':>9}")
        for entry in widest:
            print(
                f"{entry['tool']:44} {entry['rows']:>6} {entry['in_array']:>9} "
                f"{entry['excluded']:>9}"
            )
        if args.json:
            with open(args.json, "w") as fh:
                json.dump(summary, fh, indent=2)
            print(f"\nwrote {args.json}")
        return 0

    tool = domains.with_hidden(load_tool(args.tool, args.inventory), per_tool_fixtures)
    fixtures = domains.for_tool(fixtures, per_tool_fixtures, tool["name"])
    domain, excluded = domains.build(tool, fixtures, args.numeric_policy, hand_excluded)
    params = sorted(domain)

    if len(params) < args.t:
        print(
            f"{tool['name']}: only {len(params)} of {len(tool['arguments'])} arguments have a "
            f"declared domain, which is fewer than t={args.t}. Supply fixtures."
        )
        for entry in excluded[:10]:
            print(f"  excluded {entry['argument']} ({entry['type']}): {entry['reason']}")
        return 1

    constraints, notes = compile_constraints(
        constraints_for(declared_constraints, tool["name"]), domain, excluded
    )
    rows = ipog(params, domain, args.t, constraints)
    total, missing, forbidden, implied, violating = (0, [], 0, [], [])
    if args.verify or args.json:
        total, missing, forbidden, implied, violating = verify(
            rows, params, domain, args.t, constraints
        )
    notes += [
        "forbidden by the clauses together, so no row holds it: "
        + " ".join(f"{p}={domain[p][i][1]}" for p, i in sub)
        for sub in implied
    ]

    for note in notes:
        print(f"constraint note: {note}")
    print(
        f"{tool['name']}: t={args.t} policy={args.numeric_policy} "
        f"constraints={len(constraints)} rows={len(rows)} "
        f"arguments in array={len(params)}/{len(tool['arguments'])} excluded={len(excluded)}"
    )
    if args.verify:
        print(
            f"tuples={total} covered={total - len(missing)} missing={len(missing)} "
            f"forbidden by constraints={forbidden} rows violating a clause={len(violating)}"
        )
        for combo, indices in missing[:5]:
            print(f"  MISSING {combo} = {indices}")
        for n in violating[:5]:
            print(f"  VIOLATING row {n}: {' '.join(as_arguments(rows[n], domain))}")
    if excluded:
        print("excluded arguments (each one narrows the claim):")
        for entry in excluded[:10]:
            print(f"  {entry['argument']} ({entry['type']}): {entry['reason']}")
        if len(excluded) > 10:
            print(f"  ... and {len(excluded) - 10} more")

    if args.json:
        with open(args.json, "w") as fh:
            json.dump(
                report(
                    tool, domain, excluded, rows, args.t, total, missing, args.numeric_policy,
                    forbidden, notes,
                ),
                fh,
                indent=2,
            )
        print(f"wrote {args.json}")

    return 1 if missing or violating else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
