#!/usr/bin/env python3
"""Replay Picard's own tests on both sides: the `tests` criterion for the Picard-origin tools.

`test_resources.py` reads GATK's `*IntegrationTest.java`; this reads Picard 3.5.0's test classes
with the same partial evaluator and replays what they run the same way. Picard's tests differ in
how they run a tool, and only that is here:

* `runPicardCommandLine(args)` of a `CommandLineProgramTest`, the tool being the class's
  `getCommandLineProgramName()`; `new PicardCommandLine().instanceMain(args)`, the tool being the
  first argument; `new Tool().instanceMain(args)` or a tester's `getProgram().instanceMain(args)`;
* a tool's fields set from Java and `doWork()` called: the fields become `NAME=value` arguments,
  which is what Picard's parser would have set them from;
* relative `testdata/...` paths, which Picard's tests read from the checkout's root.

The 17 Picard tools gatk-rs carries are replayed against the GATK image, `gatk <Tool>`: GATK
4.7.0.0 bundles Picard 3.5.0 and htsjdk 5.0.0 (its build.gradle), the same code picard-rs's oracle
runs, and `gatk <Tool>` is the command line the gatk-rs port claims, the one its covering arrays
already run. The other 104 are picard-rs's and replayed there, from this same `picard.json`.

A test that builds its input in Java, or that the sources cannot be read for, is taken from a
capture of Picard's own test run (`--capture`): `capture.jsonl` (each run's arguments and copies of
its non-testdata inputs), `exits.jsonl` (what each run returned, which a passing test accepted) and
the JUnit reports. The copies a replayed row needs are `picard-inputs/`, kept for this repository's
ported tools only unless `--all-inputs` (picard-rs) asks for every tool's.

    python3 tools/coverage/picard_tests.py extract --picard ../picard --capture DIR   # tree-sitter, once per release
    python3 tools/coverage/picard_tests.py run --picard picard-src --port target/release/gatk-rs --shard 0/2
    python3 tools/coverage/picard_tests.py merge shard-*.json
    python3 tools/coverage/picard_tests.py check
"""

import argparse
import concurrent.futures
import json
import re
import shlex
import shutil
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_array  # noqa: E402
import test_resources as tr  # noqa: E402
from test_resources import NOT_NATIVE, Obj, Unresolved, jstr  # noqa: E402

INVOCATIONS = tr.DATA / "picard.json"
INAPPLICABLE = tr.DATA / "picard-inapplicable.json"
MEASURED = tr.MEASURED
INVENTORY = HERE.parent / "inventory" / "generated" / "inventory.json"
TESTDATA = re.compile(r"(?<![\w/.])testdata/")
# Picard's own build excludes these groups from its test task (build.gradle `useTestNG`).
EXCLUDED_GROUPS = {"broken"}
# The JDK's own constants a Picard test hands a tool.
JDK_CONSTANTS = {
    ("Integer", "MAX_VALUE"): 2**31 - 1, ("Integer", "MIN_VALUE"): -2**31,
    ("Long", "MAX_VALUE"): 2**63 - 1, ("Long", "MIN_VALUE"): -2**63,
    ("Short", "MAX_VALUE"): 2**15 - 1, ("Short", "MIN_VALUE"): -2**15,
    ("Double", "MAX_VALUE"): 1.7976931348623157e308, ("Double", "NaN"): float("nan"),
    ("Double", "POSITIVE_INFINITY"): float("inf"), ("Double", "NEGATIVE_INFINITY"): float("-inf"),
}
# The test-class side of a tool run that `test_resources` does not know: Picard's.
RUNNERS = {"runPicardCommandLine", "doWork"}


def picard_tools():
    """The Picard-origin tools, the ones this replay measures."""
    inventory = json.loads(INVENTORY.read_text())
    return {t["name"] for t in inventory["tools"] if t.get("origin") != "gatk"}


def kids_count(node):
    arguments = node.child_by_field_name("arguments")
    return len(tr.kids(arguments)) if arguments is not None else 0


def is_program(sources, info):
    return any(owner.name == "CommandLineProgram" for owner in sources.chain(info))


def argument_name(sources, info, field):
    """The name Picard's parser takes a field under: its `@Argument(fullName)`, else the field's.
    `REFERENCE_SEQUENCE` is a plain field the reference argument collection's `R` sets."""
    if field == "REFERENCE_SEQUENCE":
        return field
    for owner in sources.chain(info):
        if field in owner.fields:
            marks = tr.annotations(owner.fields[field][0])
            for mark in ("Argument", "PositionalArguments"):
                if mark in marks:
                    full = tr.element_strings(marks[mark].get("fullName"))
                    return full[0] if full else field
    raise Unresolved(f"{info.name}.{field} is not an argument")


class Exit(int):
    """What a tool run returns to the test: 0 to the evaluator, and the run it came from, so an
    `assertEquals(run, 1)` can say which exit code the test expects of it."""

    def __new__(cls, invocation):
        value = super().__new__(cls, 0)
        value.invocation = invocation
        return value


class ExitTest(int):
    """`run(...) == 0` (or `!=`): the boolean the evaluator gives it, and what it compared, so an
    `assertEquals(run(...) == 0, areEqual)` or an `assertTrue` says what exit the test expects."""

    def __new__(cls, invocation, value, equal):
        test = super().__new__(cls, int((value == 0) == equal))
        test.invocation, test.value, test.equal = invocation, value, equal
        return test

    def expect(self, truth):
        """The test asserts this comparison is `truth`."""
        self.invocation["expected_exit" if truth == self.equal else "unexpected_exit"] = self.value


class PicardInterpreter(tr.Interpreter):
    def tool_name(self):
        for owner in self.sources.chain(self.this):
            if owner.name == "CommandLineProgramTest":
                break
            for method in owner.methods.get("getCommandLineProgramName", []):
                return jstr(self.call(method, [], owner))
            for method in owner.methods.get("getProgram", []):
                program = self.call(method, [], owner)
                if isinstance(program, Obj):
                    return program.info.name
        return self.tested_class_name()

    def native(self, name, args):
        if name == "getTempOutputDir":
            key = ("CommandLineProgramTest", "tempOutputDir")
            if key not in self.run.instance:
                self.run.instance[key] = self.run.temp("picard-test", "", directory=True)
            return self.run.instance[key]
        if name == "getTempOutputFile":
            return self.temp_in(self.native("getTempOutputDir", []), args[0], args[1])
        return super().native(name, args)

    def temp_in(self, directory, prefix, suffix):
        """`File.createTempFile(prefix, suffix, directory)`: a new, empty file in that directory."""
        self.run.counter += 1
        path = f"{jstr(directory)}/{re.sub(r'[^\w.+-]', '_', jstr(prefix))}{self.run.counter}{'' if suffix is None else jstr(suffix)}"
        self.run.touch.append(path)
        return path

    def runner(self, name, args):
        if name == "runPicardCommandLine":
            if len(args) == 2:
                tool, tokens = jstr(args[0]), args[1]
            else:
                tool, tokens = self.tool_name(), args[0]
            if isinstance(tokens, dict):
                tokens = [f"{jstr(k)}={jstr(v)}" for k, v in tokens.items()]
            return self.record(tool, [jstr(t) for t in tokens])
        return super().runner(name, args)

    def record(self, tool, tokens):
        tokens = [jstr(t) for t in tokens]
        if tool == "PicardCommandLine":
            tool, tokens = tokens[0], tokens[1:]
        before = [{"tool": i["tool"], "args": i["args"]} for i in self.run.invocations]
        super().record(tool, [self.written(TESTDATA.sub(f"{tr.ROOT}/testdata/", t)) for t in tokens])
        if before:
            # A later run of the same test reads what the earlier ones wrote: the replay runs them
            # first, with the reference, on both sides.
            self.run.invocations[-1]["before"] = before
        return Exit(self.run.invocations[-1])

    def written(self, token):
        """A path into the checkout that is not there is one the test writes (beside its inputs, in
        a checkout of its own); the corpus is read-only, so it goes under the output directory."""
        def move(match):
            path = match.group(0)
            if (tr.CHECKOUT / path.removeprefix(f"{tr.ROOT}/")).exists():
                return path
            moved = f"{tr.OUT}/checkout/{path.removeprefix(f'{tr.ROOT}/')}"
            parent = moved.rsplit("/", 1)[0]
            if parent not in self.run.mkdir:
                self.run.mkdir.append(parent)
            return moved
        return re.sub(rf"{re.escape(tr.ROOT)}/[^\s,:;=]+", move, token)

    def dispatch(self, name, args, super_call=False):
        try:
            return super().dispatch(name, args, super_call)
        except Unresolved:
            # `import static java.util.Arrays.asList;` then `asList(a, b)` (CompareMetricsTest).
            for _, owner, member in self.this.static_imports:
                if member in (name, "*"):
                    try:
                        return self.static(tr.ClassRef(owner), name, args)
                    except Unresolved:
                        continue
            raise

    def member(self, target, name, args, arg_nodes, env):
        if isinstance(target, Obj) and name in ("doWork", "instanceMain") and is_program(self.sources, target.info):
            # The fields a test set from Java, as the arguments Picard's parser would set them from.
            tokens = []
            for field, value in getattr(target, "assigned", {}).items():
                key = argument_name(self.sources, target.info, field)
                for item in value if isinstance(value, list) else [value]:
                    tokens.append(f"{key}={'null' if item is None else jstr(item)}")
            if name == "instanceMain":
                tokens += args[0].tokens if isinstance(args[0], tr.Builder) else [jstr(a) for a in args[0]]
            return self.record(target.info.name, tokens)
        if isinstance(target, Obj) and name == "instanceMain":
            return self.record(target.info.name, args[0].tokens if isinstance(args[0], tr.Builder) else args[0])
        if isinstance(target, Obj) and name == "setReferenceSequence" and is_program(self.sources, target.info):
            # `FilterSamReads.setReferenceSequence`: `this.REFERENCE_SEQUENCE = referenceSequence`.
            target.__dict__.setdefault("assigned", {})["REFERENCE_SEQUENCE"] = args[0]
            return None
        if isinstance(target, Obj) and name == "customCommandLineValidation" and is_program(self.sources, target.info):
            # Called before `instanceMain`, which runs it again on the same fields (CompareMetricsTest).
            return None
        if isinstance(target, Obj) and name != "instanceMain" and is_program(self.sources, target.info):
            raise Unresolved(f"calls {target.info.name}.{name} from Java")
        return super().member(target, name, args, arg_nodes, env)

    def binary(self, node, env):
        operator = node.child_by_field_name("operator").text.decode()
        if operator not in ("==", "!="):
            return super().binary(node, env)
        left, right = self.eval(node.child_by_field_name("left"), env), self.eval(node.child_by_field_name("right"), env)
        for ran, value in ((left, right), (right, left)):
            if isinstance(ran, Exit) and isinstance(value, int) and not isinstance(value, (bool, Exit)):
                return ExitTest(ran.invocation, int(value), operator == "==")
        same = left is right if not isinstance(left, (int, float, str, type(None), bool)) else left == right
        if isinstance(left, tr.EnumValue) and isinstance(right, tr.EnumValue):
            same = left.name == right.name
        return same if operator == "==" else not same

    def eval_assignment(self, node, env):
        # `tool.INPUT = file`: a field a test sets before `doWork()`.
        if node.type == "assignment_expression":
            left = node.child_by_field_name("left")
            if left.type == "field_access" and left.child_by_field_name("object").type != "this" \
                    and node.child_by_field_name("operator").text.decode() == "=":
                owner = self.eval(left.child_by_field_name("object"), env)
                if isinstance(owner, Obj):
                    value = self.eval(node.child_by_field_name("right"), env)
                    field = left.child_by_field_name("field").text.decode()
                    owner.fields[(owner.info.name, field)] = value
                    if not hasattr(owner, "assigned"):
                        owner.assigned = {}
                    owner.assigned[field] = value
                    return value
        return super().eval(node, env)

    def eval(self, node, env):
        # `"/dev/fd/" + fd`: a tool writing to a stream the test opened, by its descriptor
        # (UpdateVcfSequenceDictionaryTest); the replay's stream is standard output.
        if node.type == "binary_expression" and node.text.decode().startswith('"/dev/fd/"'):
            return "/dev/stdout"
        if node.type == "method_invocation" and node.child_by_field_name("name").text.decode() == "clear":
            # `tool.ERROR_METRICS.clear()` before `instanceMain` (CollectSamErrorMetricsTest): the
            # parser's way to empty a list argument is a `null` value ahead of the others.
            holder = node.child_by_field_name("object")
            if holder is not None and holder.type == "field_access":
                owner = self.eval(holder.child_by_field_name("object"), env)
                if isinstance(owner, Obj) and is_program(self.sources, owner.info):
                    field = holder.child_by_field_name("field").text.decode()
                    owner.fields[(owner.info.name, field)] = []
                    owner.__dict__.setdefault("assigned", {})[field] = [None]
                    return None
        return self.eval_assignment(node, env)

    def field_access(self, node, env):
        target = node.child_by_field_name("object")
        key = (target.text.decode(), node.child_by_field_name("field").text.decode())
        if key in JDK_CONSTANTS:
            return JDK_CONSTANTS[key]
        return super().field_access(node, env)

    def construct(self, node, env):
        type_node = node.child_by_field_name("type")
        if type_node.text.decode() == "ReadStructure" and kids_count(node) == 1:
            # An argument Picard parses from its string, which `toString` gives back.
            return jstr(self.arguments(node, env)[0])
        if type_node.text.decode() == "File" and kids_count(node) == 2:
            # `new File(parent, "/child")` is parent/child in Java, unlike `Path.resolve`.
            parent, child = self.arguments(node, env)
            return tr.normalized(jstr(child) if parent is None else f"{jstr(parent)}/{jstr(child)}")
        return super().construct(node, env)

    def static(self, target, name, args):
        cls = target.name
        if (cls, name) in (("Files", "createTempFile"), ("IOUtil", "createTempFile")) and len(args) >= 2:
            if len(args) == 3 and not (cls == "IOUtil"):  # Files.createTempFile(dir, prefix, suffix)
                return self.temp_in(args[0], args[1], args[2])
            return self.run.temp(args[0], args[1])
        if (cls, name) in (("Files", "createTempDirectory"), ("IOUtil", "createTempDir"), ("TestUtil", "getTempDirectory")):
            return self.run.temp(args[-1] if cls == "Files" else args[0], "", directory=True)
        if cls == "Assert" and name in ("assertTrue", "assertFalse") and args and isinstance(args[0], ExitTest):
            args[0].expect(name == "assertTrue")
        if cls == "Assert" and name in ("assertEquals", "assertNotEquals") and len(args) >= 2:
            for ran, expected in ((args[0], args[1]), (args[1], args[0])):
                if isinstance(ran, ExitTest) and isinstance(expected, bool):
                    ran.expect(expected == (name == "assertEquals"))
                if isinstance(ran, Exit) and isinstance(expected, int) and not isinstance(expected, Exit):
                    ran.invocation["expected_exit" if name == "assertEquals" else "unexpected_exit"] = int(expected)
        if cls == "Class" and name == "forName" and jstr(args[0]) in self.sources.qualified:
            info = self.sources.qualified[jstr(args[0])]
            return tr.ClassRef(info.name, info)
        if name in ("getDeclaredConstructor", "getConstructor") and target.info is not None:
            return target
        if name == "newInstance" and target.info is not None:
            return self.instantiate(target.info, list(args))
        if cls == "File" and name == "createTempFile" and len(args) == 3:
            # A null directory is the default temporary directory.
            return self.run.temp(args[0], args[1]) if args[2] is None else self.temp_in(args[2], args[0], args[1])
        return super().static(target, name, args)


# The evaluator builds new interpreters by the module's name for `Interpreter` (on every call, a
# constructor, a lambda): Picard's has to be the one it builds.
tr.Interpreter = PicardInterpreter
tr.RUNNERS |= RUNNERS


def test_classes(picard):
    tests = picard / "src" / "test" / "java"
    return sorted(p for p in tests.rglob("*.java") if p.stem.endswith("Test") or p.stem.startswith("Test"))


def attribute(sources, info, tools):
    """The Picard tool a test class tests: what it runs, else the one it is named for."""
    try:
        name = PicardInterpreter(tr.Run(info.name, sources), info).tool_name()
        if name in tools:
            return name
    except (Unresolved, tr.Thrown, tr.Return, RecursionError, LookupError, TypeError, ValueError, AttributeError):
        pass
    # The one Picard tool the class constructs (`new CollectIlluminaLaneMetrics()`).
    built = {name for name in re.findall(r"\bnew (\w+)\(", info.path.read_text()) if name in tools}
    if len(built) == 1:
        return built.pop()
    stem = info.name.removeprefix("Test").removesuffix("Test")
    for candidate in (stem, stem.removesuffix("s"), stem.removesuffix("CommandLine")):
        if candidate in tools:
            return candidate
    return None


PROVIDED = set()  # the tests that take a data provider's rows, whose ids carry `[row]`
TESTS = set()  # every test method read, `Class#method`


DIRECT = set()  # tests that reach a `doWork()` call, which the capture's hook does not see


def reaching(sources, seed=None):
    """Names of the test sources' methods that run a tool, directly or through others (by name,
    which over-reaches: a test that reaches one and records no run is counted, not dropped)."""
    bodies = {}
    for info in sources.qualified.values():
        if "/src/test/" not in info.path.as_posix():
            continue
        for name, methods in info.methods.items():
            for method in methods:
                body = method.child_by_field_name("body")
                if body is not None:
                    calls = {c.child_by_field_name("name").text.decode() for c in tr.walk(body) if c.type == "method_invocation"}
                    bodies.setdefault(name, set()).update(calls)
    found = set(seed) if seed else set(tr.RUNNERS) | {"instanceMain"}
    while True:
        more = {name for name, calls in bodies.items() if name not in found and calls & found}
        if not more:
            return found
        found |= more


def extract_class(sources, info, relative, reaches, direct=frozenset()):
    """`test_resources.extract_class`, except that a row which reaches a tool run and records none
    is listed instead of dropped: a `throw` the evaluator took, a branch it could not see."""
    invocations, unextracted = [], []
    setups_recorded = False
    tests, class_test = tr.test_methods(sources, info)
    for owner, method, values in tests:
        name = method.child_by_field_name("name").text.decode()
        base = f"{info.name}#{name}"
        merged = {**class_test, **values}
        groups = set(tr.element_strings(merged.get("groups")))
        enabled = merged.get("enabled")
        if enabled is not None and enabled.type not in ("true", "false"):
            try:
                enabled = PicardInterpreter(tr.Run(base, sources), info).eval(enabled, {"scopes": []})
            except tr.EVALUATION_ERRORS + (tr.Thrown,):
                pass
        if enabled is False or getattr(enabled, "type", None) == "false":
            unextracted.append({"id": base, "reason": "disabled (enabled = false)"})
            continue
        if groups & tr.CLOUD_GROUPS:
            unextracted.append({"id": base, "reason": f"reads a bucket (groups {sorted(groups & tr.CLOUD_GROUPS)})"})
            continue
        if groups & EXCLUDED_GROUPS:
            unextracted.append({"id": base, "reason": f"disabled (group {sorted(groups & EXCLUDED_GROUPS)[0]}, which Picard's build excludes)"})
            continue
        TESTS.add(base)
        if "dataProvider" in merged:
            PROVIDED.add(base)
        body = method.child_by_field_name("body")
        calls = {c.child_by_field_name("name").text.decode() for c in tr.walk(body) if c.type == "method_invocation"} \
            if body is not None else set()
        runs = bool(calls & reaches)
        if calls & direct:
            DIRECT.add(base)
        # TestNG runs `@BeforeTest`/`@BeforeClass` before it asks a provider for its rows.
        provider = PicardInterpreter(tr.Run(base, sources), info)
        for setup_owner, setup in tr.setup_methods(sources, info):
            try:
                provider.call(setup, [], setup_owner)
            except tr.EVALUATION_ERRORS + (tr.Return, tr.Thrown, RecursionError):
                pass
        try:
            rows = tr.provider_rows(sources, info, method, merged, provider)
        except tr.EVALUATION_ERRORS + (tr.Return, tr.Thrown, RecursionError) as error:
            if runs:
                unextracted.append({"id": base, "reason": f"data provider: {error}"})
            continue
        for index, row in enumerate(rows):
            test_id = base if row is None else f"{base}[{index}]"
            run = tr.Run(test_id, sources)
            interpreter = PicardInterpreter(run, info)
            thrown = None
            try:
                made = []  # each setup method and the runs it made
                for setup_owner, setup in tr.setup_methods(sources, info):
                    start = len(run.invocations)
                    try:
                        interpreter.call(setup, [], setup_owner)
                    except (Unresolved, tr.Thrown):
                        pass
                    made.append((setup.child_by_field_name("name").text.decode(), run.invocations[start:]))
                interpreter.call(method, row or [], owner)
            except tr.Thrown as error:
                thrown = error
            except tr.EVALUATION_ERRORS + (RecursionError,) as error:
                if runs:
                    unextracted.append({"id": test_id, "reason": str(error) or type(error).__name__})
                continue
            if runs and not run.invocations and not (thrown and "expectedExceptions" in merged):
                why = f"threw {thrown}" if thrown else "took no branch that runs it"
                unextracted.append({"id": test_id, "reason": f"reaches a tool run the evaluation did not record ({why})"})
            if not runs:
                # A test that calls no tool itself: its runs are the class's setup's (TestNG runs a
                # @BeforeTest once, not once per row), recorded once under the setup's name.
                if not setups_recorded:
                    setups_recorded = True
                    for setup_name, setup_runs in made:
                        for k, invocation in enumerate(setup_runs):
                            setup_id = f"{info.name}#{setup_name}" + ("" if len(setup_runs) == 1 else f".{k}")
                            invocations.append({"id": setup_id, "source": relative, **invocation})
                continue
            for k, invocation in enumerate(run.invocations):
                invocation_id = test_id if len(run.invocations) == 1 else f"{test_id}.{k}"
                extra = {"expects_exception": True} if "expectedExceptions" in merged else {}
                invocations.append({"id": invocation_id, "source": relative, **invocation, **extra})
    return invocations, unextracted


# ---------------------------------------------------------------------------------------------
# The capture: what Picard's own test suite ran, logged by a capture-only hook in
# `CommandLineProgram.instanceMain` (tools/coverage/picard_capture/, run once per release). A test
# that builds its input in Java (`SamFileTester`, `SAMRecordSetBuilder`: the MarkDuplicates family)
# has no input the sources hold; the capture has it, byte for byte, as Picard's tests wrote it.

TEMP_ROOT = re.compile(r"^(?:/private)?/var/folders/[^/]+/[^/]+/T/|^/tmp/")
TEMP_INSIDE = re.compile(rb"(?:/private)?/var/folders/[^/\s]+/[^/\s]+/T/")
INPUTS = tr.DATA / "picard-inputs"  # captured input files, by content digest
STORED = "replay-inputs"  # where `run` puts them, under the mounted checkout


def captured_runs(capture):
    """{test id: [captured run, ...]} in the order the test made them, and the tests that passed."""
    import xml.etree.ElementTree as ElementTree
    rows = {}
    # What each run returned (`exits.jsonl`); a run of a process that logged exits and has none threw.
    exits = {}
    if (capture / "exits.jsonl").is_file():
        exits = {e["id"]: e["exit"] for e in map(json.loads, (capture / "exits.jsonl").read_text().splitlines())}
    logged = {i.split("-")[0] for i in exits}
    for line in (capture / "capture.jsonl").read_text().splitlines():
        record = json.loads(line)
        if record["id"].split("-")[0] in logged:
            record["exit"] = exits.get(record["id"], "threw")
        if record["test"] not in TESTS:
            continue  # a `@BeforeClass`'s run, or a test the sources hold no `@Test` for
        base = record["test"]
        key = f"{base}[{record['row']}]" if base in PROVIDED else base
        rows.setdefault(key, []).append(record)
    passed = set()
    for report in (capture / "results").glob("TEST-*.xml"):
        for case in ElementTree.parse(report).getroot().iter("testcase"):
            if not any(child.tag in ("failure", "error", "skipped") for child in case):
                # A row is reported as `method[row](its values)`.
                passed.add(f"{case.get('classname').rsplit('.', 1)[-1]}#{re.sub(r'[(].*$', '', case.get('name'))}")
    return rows, passed


def from_capture(record, k, earlier, checkout, stored):
    """A captured run as an invocation: the checkout's paths under the mount, the temporary
    directory's under the output directory, each file it read that the test made copied there."""
    copied = record["copied"]
    produced = {t.split("=", 1)[-1] for r in earlier for t in r["argv"]}
    touch, mkdir, copy, args = [], [], [], []

    def place(value):
        if value.startswith("file:/"):
            # A URI the test built with `toURI()`: moved like the path it names, and kept a URI.
            rest = value[len("file:"):]
            authority = "//" if rest.startswith("///") else ""  # `file:///p` is `file:/p` with an empty host
            return "file:" + authority + place(rest[len(authority):])
        absolute = value if value.startswith("/") else f"{checkout}/{value}"
        if absolute.startswith(f"{checkout}/"):
            relative = absolute[len(checkout) + 1:]
            return value if not relative.startswith("testdata/") else f"{tr.ROOT}/{relative}"
        temp = TEMP_ROOT.match(absolute)
        if not temp:
            return value
        moved = f"{tr.OUT}/{absolute[temp.end():]}"
        parent = moved.rsplit("/", 1)[0]
        if parent != tr.OUT and parent not in mkdir:
            mkdir.append(parent)
        if absolute in copied:
            source = Path(copied[absolute])
            if source.is_file() and source.stat().st_size == 0:
                touch.append(moved)
            else:
                digest = stored(source)
                copy.append([f"{tr.ROOT}/{STORED}/{digest}", moved])
        return moved

    for token in record["argv"]:
        key, sep, value = token.partition("=")
        args.append(f"{key}={place(value)}" if sep and not key.startswith("-") else place(token))
    filled = any(path not in produced and Path(copied[path]).is_file() and Path(copied[path]).stat().st_size
                 for path in copied)
    invocation = {"tool": record["tool"], "args": args, "touch": touch, "mkdir": mkdir, "captured": True}
    if copy:
        invocation["copy"] = copy
    return invocation, filled


def merge_capture(capture, checkout, invocations, unextracted, classes, kept_tools=None):
    """Fold the capture into the static extraction, which stays the source where it can be read:
    a row it could not read takes the captured runs; a row whose input the test filled from Java
    takes them too (the static row would replay an empty file); a row that reaches no run in a
    test that passed in the capture runs no tool, and is no longer counted as unread."""
    import hashlib
    import shutil
    rows, passed = captured_runs(capture)
    INPUTS.mkdir(exist_ok=True)

    def stored(source):
        if source.is_dir():
            digest = hashlib.sha256("".join(sorted(
                f"{p.relative_to(source)}:{hashlib.sha256(p.read_bytes()).hexdigest()}"
                for p in source.rglob("*") if p.is_file())).encode()).hexdigest()[:20]
            if not (INPUTS / digest).exists():
                shutil.copytree(source, INPUTS / digest)
        else:
            data = source.read_bytes()
            # A file the test wrote can name its temporary directory (a library params file lists
            # its outputs there): that directory is the output directory in the replay.
            data = TEMP_INSIDE.sub(f"{tr.OUT}/".encode(), data)
            digest = hashlib.sha256(data).hexdigest()[:20]
            if not (INPUTS / digest).exists():
                (INPUTS / digest).write_bytes(data)
        return digest

    def converted(key):
        runs, made = [], False
        for k, record in enumerate(rows[key]):
            invocation, filled = from_capture(record, k, rows[key][:k], checkout, stored)
            made |= filled
            runs.append({"id": key if len(rows[key]) == 1 else f"{key}.{k}", **invocation})
        return runs, made

    static = {}
    for invocation in invocations:
        static.setdefault(invocation["id"].rsplit(".", 1)[0] if re.search(r"\.\d+$", invocation["id"]) else invocation["id"], []).append(invocation)
    kept, taken, no_run = [], set(), []
    for key in rows:
        if any(not record["argv"] for record in rows[key]):
            continue  # the test set the program's fields from Java: the hook saw no argument
        runs, filled = converted(key)
        if key in static and not filled:
            continue
        same = static.get(key, [])
        for k, run in enumerate(runs):
            run["source"] = same[0]["source"] if same else None
            if same and same[0].get("expects_exception"):
                run["expects_exception"] = True
            # What the test asserts of each run, read statically from its provider's row; else what
            # the run returned in a test that passed, which the test accepted.
            if len(same) == len(runs):
                run.update({e: same[k][e] for e in ("expected_exit", "unexpected_exit") if e in same[k]})
            elif key in passed and "exit" in rows[key][k]:
                if rows[key][k]["exit"] == "threw":
                    run["expects_exception"] = True
                else:
                    run["expected_exit"] = rows[key][k]["exit"]
        # A list the test emptied from Java before `instanceMain` is not in the argv the hook saw;
        # the static rows carry it as `NAME=null` (CollectSamErrorMetricsTest). Taken only when the
        # tool's static runs agree on one such set.
        for run in runs:
            nulls = {tuple(t for t in s["args"] if t.endswith("=null")) for s in same if s["tool"] == run["tool"]} - {()}
            if len(nulls) == 1:
                run["args"] = [t for t in next(iter(nulls)) if t not in run["args"]] + run["args"]
        taken.add(key)
        kept += runs
        if classes.get(key.split("#")[0]) is None:
            classes[key.split("#")[0]] = runs[0]["tool"]
    invocations[:] = [i for i in invocations if (i["id"].rsplit(".", 1)[0] if re.search(r"\.\d+$", i["id"]) else i["id"]) not in taken] + kept
    remaining = []
    for missed in unextracted:
        if missed["id"] in taken or any(key.startswith(f"{missed['id']}[") for key in taken):
            continue  # the row, or every row of a provider the sources could not read
        if missed["reason"].startswith("reaches a tool run") and missed["id"] not in rows and missed["id"] in passed \
                and missed["id"].split("[")[0] not in DIRECT:
            no_run.append(missed["id"])
            continue
        remaining.append(missed)
    unextracted[:] = remaining
    # The inputs this repository replays: its ported tools' unless every tool's is asked for.
    used = {c[0].rsplit("/", 1)[1] for i in invocations for c in i.get("copy", []) if f"/{STORED}/" in c[0]
            and (kept_tools is None or i["tool"] in kept_tools)}
    for path in INPUTS.iterdir():
        if path.name not in used:
            shutil.rmtree(path) if path.is_dir() else path.unlink()
    return sorted(taken), sorted(no_run)


def picard_capture_root(options):
    """The checkout the captured test run ran in, as its paths name it."""
    return json.loads((Path(options.capture) / "root.json").read_text())["checkout"]


def extract(options):
    picard = tr.CHECKOUT = Path(options.picard).resolve()
    roots = [picard / "src" / "main" / "java", picard / "src" / "test" / "java"]
    sources = tr.Sources([r for r in roots if r.is_dir()] + [Path(c) for c in options.constants])
    tools = picard_tools()
    reaches = reaching(sources)
    direct = reaching(sources, {"doWork"})
    invocations, unextracted, classes = [], [], {}
    files = test_classes(picard)
    texts = [p.read_text() for p in (picard / "src" / "test" / "java").rglob("*.java")]
    for path in files:
        info = sources.classes.get(path.stem)
        if info is None or info.abstract or info.path != path:
            continue
        found, missed = extract_class(sources, info, path.relative_to(picard).as_posix(), reaches, direct)
        tool = attribute(sources, info, tools)
        if tool or found or missed:
            classes[info.name] = tool
        invocations += found
        unextracted += missed
    captured, no_run = merge_capture(Path(options.capture), picard_capture_root(options), invocations, unextracted,
                                     classes, None if options.all_inputs else tr.ported_tools()) \
        if options.capture else ([], [])
    payload = {
        "$comment": "Generated by tools/coverage/picard_tests.py extract from the pinned Picard sources; do not edit.",
        "source": {"repository": "broadinstitute/picard", "tag": options.tag, "sha": tr.sha_of(picard),
                   "classes": len(files)},
        "classes": dict(sorted(classes.items())),
        # No test source names these tools at all: nothing to replay, not a test left unread.
        "untested": sorted(t for t in tools if not any(re.search(rf"\b{t}\b", text) for text in texts)),
        # Rows read from the capture, not the sources; tests that passed and ran no tool there.
        "captured": captured,
        "no_run": no_run,
        "invocations": invocations,
        "unextracted": unextracted,
    }
    INVOCATIONS.write_text(json.dumps(payload, indent=1) + "\n")
    named = {i["tool"] for i in invocations}
    print(f"classes={len(files)} invocations={len(invocations)} tools={len(named & tools)} "
          f"other-tools={sorted(named - tools)} unextracted={len(unextracted)}")
    return 0


# ---------------------------------------------------------------------------------------------
# Replay, on the Picard tools gatk-rs carries; picard-rs replays the rest from the same picard.json.


def reproduced(invocation, exit_code):
    """Whether the reference did what the test expects of it: a run that fails where the test
    expects success did not run what the test ran (an input it filled from Java, say).

    Only zero against non-zero is comparable: under `gatk <Tool>` a Picard return of 1 is status 4
    (`PicardNonZeroExitException`) and an exception is status 3, where the test saw 1 or a throw.
    """
    if invocation.get("expects_exception"):
        return exit_code != 0
    if "expected_exit" in invocation:
        return (exit_code == 0) == (invocation["expected_exit"] == 0)
    if "unexpected_exit" in invocation:
        return (exit_code == 0) != (invocation["unexpected_exit"] == 0)
    return exit_code == 0


def inapplicable(missed):
    if missed["reason"].startswith(("disabled (", "reads a bucket (")):
        return missed["reason"]
    listed = json.loads(INAPPLICABLE.read_text())["tests"] if INAPPLICABLE.is_file() else {}
    return listed.get(missed["id"])


def exclusions():
    return json.loads(INAPPLICABLE.read_text()).get("excluded", {}) if INAPPLICABLE.is_file() else {}


def chosen(options, carried):
    data = json.loads(INVOCATIONS.read_text())
    excluded = exclusions()
    picked = [i for i in data["invocations"] if i["tool"] in carried and i["id"] not in excluded
              and (not options.tool or i["tool"] in options.tool)]
    index, count = (int(x) for x in options.shard.split("/"))
    return picked[index::count]


def setup_command(invocation):
    """The files the test made before the run, then the test's earlier runs, by the reference."""
    earlier = "".join(
        f'java {run_array.JAVA_OPENS} -cp "$ORACLE_CP" org.broadinstitute.hellbender.Main {step["tool"]} '
        f'{" ".join(shlex.quote(a) for a in step["args"])} >/dev/null 2>&1; '
        for step in invocation.get("before", []))
    return tr.setup_command(invocation) + earlier


def replay(invocation, port):
    """`test_resources.replay`, with this setup and whether the reference did what the test expects."""
    with tempfile.TemporaryDirectory(prefix="picard-tests-", ignore_cleanup_errors=True) as tmp:
        workdir = Path(tmp)
        (workdir / "tmp").mkdir()
        try:
            # Picard's tests write beside their inputs, in a checkout that is theirs; the corpus is
            # mounted read-only, so an input the tool must be able to write is a copy (`$writable`).
            # `$writable` names the arguments the arrays' way (`--INPUT`), the test the legacy way.
            copies, args = run_array.writable_copies(invocation["tool"], [f"--{a}" for a in invocation["args"]])
            args = [a.removeprefix("--") for a in args]
            setup = setup_command(invocation) + copies
            # Picard's `KEY=value` words, as the test wrote them: positional, so not rewritten.
            code, text, error = run_array.run_oracle(invocation["tool"], [], workdir, args, setup=setup)
            reference = run_array.outcome(code, text, error)
            port_code, port_text, port_error = run_array.run_port(port, invocation["tool"], [], workdir, args, setup=setup)
            ours = run_array.outcome(port_code, port_text, port_error)
        finally:
            run_array.empty_output_in_container(workdir)
    result = {"id": invocation["id"], "tool": invocation["tool"], "reference_exit": code, "port_exit": port_code,
              "matched": ours == reference, "reproduced": reproduced(invocation, code),
              "reference": reference[:4000], "port": ours[:4000]}
    if ours != reference:
        result["first_difference"] = tr.first_difference(reference, ours)
    return result


def run(options):
    run_array.FIXTURES_DIR = str(Path(options.picard).resolve())
    picked = chosen(options, tr.ported_tools())
    # The inputs a test made from Java, captured once: placed under the mount, which is read-only.
    needed = {source.rsplit("/", 1)[1] for i in picked for source, _ in i.get("copy", []) if f"/{STORED}/" in source}
    stored = Path(run_array.FIXTURES_DIR) / STORED
    for digest in needed:
        stored.mkdir(exist_ok=True)
        if not (stored / digest).exists():
            (shutil.copytree if (INPUTS / digest).is_dir() else shutil.copyfile)(INPUTS / digest, stored / digest)
    results = []
    with concurrent.futures.ThreadPoolExecutor(options.jobs) as pool:
        for result in pool.map(lambda i: replay(i, options.port), picked):
            state = "match" if result["matched"] else "DIFFERS"
            if not result["reproduced"]:
                state += ", NOT REPRODUCED"
            print(f"{result['id']}: {state} (reference exit {result['reference_exit']})", flush=True)
            results.append(result)
    Path(options.out).write_text(json.dumps({"shard": options.shard, "results": results}, indent=1) + "\n")
    print(f"replayed={len(results)} matched={sum(r['matched'] and r['reproduced'] for r in results)}")
    return 0


def fold(results, carried):
    """Per tool: what Picard's tests ran, what was replayed, matched, and why the rest was not.

    `matched` counts a row whose outputs agree AND whose reference did what the test expects; a
    row the reference did not reproduce is `unreproduced`, never matched. A tool no test source
    names is `{}`: no invocation to replay.
    """
    data = json.loads(INVOCATIONS.read_text())
    excluded = exclusions()
    tools, unattributed = {}, []

    def entry(tool):
        return tools.setdefault(tool, {"extracted": 0, "replayed": 0, "matched": 0, "excluded": 0, "unextracted": 0,
                                       "inapplicable": 0, "diverged": [], "unreproduced": []})

    for invocation in data["invocations"]:
        if invocation["tool"] in carried:
            entry(invocation["tool"])["extracted"] += 1
            entry(invocation["tool"])["excluded"] += invocation["id"] in excluded
    for missed in data["unextracted"]:
        tool = data["classes"].get(missed["id"].split("#")[0])
        if tool in carried:
            entry(tool)["inapplicable" if inapplicable(missed) else "unextracted"] += 1
        elif tool is None:
            unattributed.append(missed["id"])
    for result in results:
        found = entry(result["tool"])
        found["replayed"] += 1
        if not result.get("reproduced", True):
            found["unreproduced"].append(result["id"])
        elif result["matched"]:
            found["matched"] += 1
        else:
            found["diverged"].append(result["id"])
    for found in tools.values():
        found["diverged"].sort()
        found["unreproduced"].sort()
    for tool in sorted(set(data.get("untested", [])) & set(carried)):
        tools.setdefault(tool, {})
    return {"source": data["source"], "tools": dict(sorted(tools.items())), "unattributed": sorted(unattributed)}


def merge(options):
    """Fold the shards into `measured.json`'s `picard` section, beside GATK's own."""
    results = [r for path in options.shards for r in json.loads(Path(path).read_text())["results"]]
    measured = json.loads(MEASURED.read_text()) if MEASURED.is_file() else {}
    measured["picard"] = fold(results, tr.ported_tools() & picard_tools())
    MEASURED.write_text(json.dumps(measured, indent=1) + "\n")
    print(f"tools={len(measured['picard']['tools'])} replayed={len(results)} "
          f"matched={sum(r['matched'] and r.get('reproduced', True) for r in results)}")
    return 0


def compare(options):
    """Hold a CI replay to the committed `picard` section, as `test_resources.compare` does GATK's."""
    committed = json.loads(Path(options.committed).read_text()).get("picard", {})
    candidate = json.loads(Path(options.candidate).read_text()).get("picard", {})
    wrap = lambda section: {"tools": section.get("tools", {})}  # noqa: E731
    Path(options.committed + ".picard").write_text(json.dumps(wrap(committed)))
    Path(options.candidate + ".picard").write_text(json.dumps(wrap(candidate)))
    options.committed, options.candidate = options.committed + ".picard", options.candidate + ".picard"
    return tr.compare(options)


def check(options):
    """Without the oracle: the committed `picard` section is this extraction's."""
    committed = json.loads(MEASURED.read_text()).get("picard")
    if committed is None:
        print("measured.json has no picard section")
        return 1
    data = json.loads(INVOCATIONS.read_text())
    ids, missed = {i["id"] for i in data["invocations"]}, {m["id"] for m in data["unextracted"]}
    listed = json.loads(INAPPLICABLE.read_text()) if INAPPLICABLE.is_file() else {}
    problems = [f"picard-inapplicable.json: {i} is not an unextracted test" for i in listed.get("tests", {}) if i not in missed]
    problems += [f"picard-inapplicable.json: {i} is not an invocation" for i in listed.get("excluded", {}) if i not in ids]
    carried = set(committed["tools"])
    problems += [f"{i['id']}: its captured input {source} is not in picard-inputs" for i in data["invocations"]
                 if i["tool"] in carried for source, _ in i.get("copy", [])
                 if f"/{STORED}/" in source and not (INPUTS / source.rsplit("/", 1)[1]).exists()]
    replayed = [{"id": i, "tool": tool, "matched": False, "reproduced": key == "diverged"}
                for tool, v in committed["tools"].items() for key in ("diverged", "unreproduced") for i in v.get(key, [])]
    expected = fold(replayed, carried)
    if committed.get("source") != expected["source"]:
        problems.append("measured.json's picard section was measured on another extraction than picard.json")
    for tool in sorted(carried | set(expected["tools"])):
        old, new = committed["tools"].get(tool), expected["tools"].get(tool)
        if old is None or new is None or bool(old) != bool(new):
            problems.append(f"{tool}: not the same in picard.json and measured.json")
            continue
        if not old:
            continue
        for key in ("extracted", "excluded", "unextracted", "inapplicable"):
            if old[key] != new[key]:
                problems.append(f"{tool}: {key} {old[key]} committed, {new[key]} from the sources")
        if old["replayed"] + old["excluded"] != old["extracted"]:
            problems.append(f"{tool}: {old['replayed']} replayed + {old['excluded']} excluded != {old['extracted']} extracted")
        if old["matched"] + len(old["diverged"]) + len(old["unreproduced"]) != old["replayed"]:
            problems.append(f"{tool}: matched + diverged + unreproduced != replayed")
    for line in problems:
        print(line)
    print(f"{len(committed['tools'])} tools, {len(problems)} problems")
    return 1 if problems else 0


def self_check():
    assert reproduced({}, 0) and not reproduced({}, 1) and reproduced({"expects_exception": True}, 3)
    assert not reproduced({"expects_exception": True, "expected_exit": 0}, 0)
    assert reproduced({"expected_exit": 1}, 4) and not reproduced({"expected_exit": 0}, 2)
    assert not reproduced({"unexpected_exit": 0}, 0)
    assert TESTDATA.sub("/x/testdata/", "I=testdata/a O=/b/testdata/c") == "I=/x/testdata/a O=/b/testdata/c"


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    one = commands.add_parser("extract")
    one.add_argument("--picard", required=True, help="the pinned Picard checkout")
    one.add_argument("--constants", action="append", default=[], help="another source tree (htsjdk's src/main/java)")
    one.add_argument("--tag", default="3.5.0")
    one.add_argument("--capture", help="the capture of Picard's test run (capture.jsonl, files/, results/)")
    one.add_argument("--all-inputs", action="store_true",
                     help="keep every tool's captured inputs (picard-rs), not only this port's tools'")
    two = commands.add_parser("run")
    two.add_argument("--picard", required=True)
    two.add_argument("--port", required=True)
    two.add_argument("--shard", default="0/1")
    two.add_argument("--jobs", type=int, default=2)
    two.add_argument("--tool", action="append")
    two.add_argument("--out", default="picard-tests-shard.json")
    three = commands.add_parser("merge")
    three.add_argument("shards", nargs="+")
    compared = commands.add_parser("compare")
    compared.add_argument("committed")
    compared.add_argument("candidate")
    compared.add_argument("shards", nargs="*")
    commands.add_parser("check")
    options = parser.parse_args(argv)
    self_check()
    return {"extract": extract, "run": run, "merge": merge, "compare": compare, "check": check}[options.command](options)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
