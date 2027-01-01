#!/usr/bin/env python3
"""Replay the reference's own integration tests on both sides: criterion (1) of a bit-identical tool.

The ROADMAP asks for every applicable input under the pinned clone's `src/test/resources`. The
inputs that apply to a tool are the ones its `*IntegrationTest.java`, or a unit test that runs the
tool, hands it, with the arguments it hands them with, so this reads those invocations out of the
test sources and runs each one against the pinned oracle and against the port, comparing what they
write the way `run_array.py` compares a covering array's rows (the same runners, the same masks).

The invocations are read STATICALLY: the test classes are parsed (tree-sitter) and their test
methods partially evaluated -- constants, `ArgumentsBuilder`, `IntegrationTestSpec`, String
arrays, helper methods, `@DataProvider` rows, loops and branches whose condition is known. Running
the Java tests instead would need their whole classpath and would run the reference's assertions
rather than ours. A test whose arguments cannot be evaluated is listed under `unextracted` with
the reason, so what the harness does not replay is counted rather than missed.

The sources alone do not say what a test WRITES before its command reads it (a map of sample names,
a table of counts, a BAM of records it builds), nor what it reads back from one command to give the
next. Those tests are run once in the oracle's image by `test_resources/record.sh`, which writes
down each command and its inputs; `record` keeps them in recorded.json and inputs/, and `extract`
takes them in place of what it read.

Every replayed command runs in a process and a container of its own, on both sides, and so does
each earlier command of its test that it needs (`chained`). GATK's generator (`Utils`' static
`Random(47382911)`) is therefore fresh for each command, whichever others the shard holds; it is
not what a later command of the same test sees in GATK's own suite, where one JVM runs them all.

    # once per pinned release, on a host with the sources; the result is committed
    tools/coverage/test_resources/record.sh ../gatk-4.7.0.0 gatk-package-4.7.0.0-local.jar /tmp/recording
    python3 tools/coverage/test_resources.py record --gatk gatk-src /tmp/recording
    python3 tools/coverage/test_resources.py extract --gatk ../gatk-4.7.0.0
    # what CI runs (stdlib only), one shard of the replay
    python3 tools/coverage/test_resources.py run --gatk gatk-src --port target/release/gatk --shard 0/8
    python3 tools/coverage/test_resources.py merge shard-*.json

`extract` needs `pip install tree-sitter==0.26.1 tree-sitter-java==0.23.5`; nothing else does.
"""

import argparse
import concurrent.futures
import datetime
import glob
import gzip
import hashlib
import json
import posixpath
import re
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_array  # noqa: E402

DATA = HERE / "test_resources"
INVOCATIONS = DATA / "gatk.json"
EXCLUSIONS = DATA / "exclusions.json"
INAPPLICABLE = DATA / "inapplicable.json"
MEASURED = DATA / "measured.json"
RECORDED = DATA / "recorded.json"
INPUTS = DATA / "inputs"  # what recorded tests wrote, by the SHA-1 of its content
MANIFEST = HERE.parent / "conformance" / "manifest.json"
LIMITS = HERE.parent / "reports" / "limits.json"

# Where the reference's checkout is mounted on both sides; GATK's tests run with it as `user.dir`.
ROOT = "/work/fixtures"
CHECKOUT = Path(".")  # the checkout `extract` reads, for the archives a test unpacks
TARBALLS = {}  # archive: the fasta it holds
OUT = "/work/out"
INPUTS_MOUNT = "/work/inputs"
# TestNG groups whose tests read from a bucket or need credentials, which neither side has.
CLOUD_GROUPS = {"cloud", "bucket", "gcs", "spark_cloud", "cloud_requester_pays"}
RELATIVE_RESOURCE = re.compile(r"(?<![\w/.])src/(test|main)/resources/")
RESOURCE = re.compile(rf"{ROOT}/+(src/(?:test|main)/resources/[^\s,:;]+)")
# The random part of a temporary name (`File.createTempFile`, `Files.createTempDirectory`).
RANDOM = re.compile(r"\d{12,}")
POINTER = b"version https://git-lfs.github.com/spec/"


# ---------------------------------------------------------------------------------------------
# Values of the partial evaluator.


class Unresolved(Exception):
    """An expression whose value the sources alone do not determine."""


class Lost(Exception):
    """A statement that runs the tool and cannot be evaluated: the test is read up to it, since what
    follows may read what it writes. No handler of a statement around it may take it for its own."""


class Return(Exception):
    def __init__(self, value):
        self.value = value


class Thrown(Exception):
    """A `throw` reached: the test method ends there."""


class Jump(Exception):
    """A `continue` or a `break`, up to the loop it is in."""


class Poison:
    """A variable whose value could not be computed; reading it is what fails, not binding it."""

    def __init__(self, reason):
        self.reason = reason


class ClassRef:
    def __init__(self, name, info=None):
        self.name, self.info = name, info


class EnumValue:
    def __init__(self, name):
        self.name = name

    def __eq__(self, other):
        return isinstance(other, EnumValue) and other.name == self.name

    def __hash__(self):
        return hash(self.name)


class Builder:
    """`ArgumentsBuilder`: a list of command-line tokens."""

    def __init__(self, tokens=()):
        self.tokens = list(tokens)

    def raw(self, value):
        if isinstance(value, str):
            self.tokens += value.split()
        else:
            self.tokens.append(jstr(value))
        return self

    def add(self, name, value):
        # Only `add(name, File)` makes the path absolute, and a String can be `%s`; a relative
        # resource path is made absolute where the invocation is recorded instead.
        self.raw("--" + jstr(name))
        return self.raw(jstr(value))


class Spec:
    """`IntegrationTestSpec`: an argument string whose `%s` are the outputs it creates."""

    def __init__(self, args, outputs, fails=False):
        self.args, self.outputs, self.extension, self.fails = args, outputs, ".tmp", fails


class Lambda:
    def __init__(self, node, env, this):
        self.node, self.env, self.this = node, env, this


class MethodRef:
    """`Type::method` or `value::method`, called like a lambda."""

    def __init__(self, target, name):
        self.target, self.name = target, name


class Composed:
    """`Function.identity()` and `f.andThen(g)`: functions applied in order."""

    def __init__(self, functions=()):
        self.functions = list(functions)


class Joining:
    """`Collectors.joining(separator)`."""

    def __init__(self, separator=""):
        self.separator = separator


class StringBuilder:
    def __init__(self, text=""):
        self.text = text


class LazyValue:
    """htsjdk's `Lazy`: the supplier runs at the first `get`."""

    def __init__(self, supplier):
        self.supplier, self.value, self.done = supplier, None, False


class Optional:
    def __init__(self, value=None, present=False):
        self.value, self.present = value, present


class MapBuilder(dict):
    """`ImmutableMap.builder()`: `put` chains, `build` is the map."""


class Entry:
    def __init__(self, key, value):
        self.key, self.value = key, value


class Obj:
    """An instance of a class the sources hold: a test's case holder, or a tool it runs."""

    def __init__(self, info):
        self.info, self.fields = info, {}


class ObjRun:
    """The run, with an object's own fields in place of the test class's."""

    def __init__(self, run, fields):
        object.__setattr__(self, "_run", run)
        object.__setattr__(self, "instance", fields)

    def __getattr__(self, name):
        return getattr(self._run, name)

    def __setattr__(self, name, value):
        setattr(self._run, name, value)


def jdouble(value):
    """`Double.toString`, for the doubles a test concatenates into an argument."""
    if value != value or value in (float("inf"), float("-inf")):
        return {True: "NaN"}.get(value != value, "Infinity" if value > 0 else "-Infinity")
    if value == 0:
        return "0.0"
    if 1e-3 <= abs(value) < 1e7:
        text = repr(value)
        return text if "." in text or "e" in text else text + ".0"
    mantissa, exponent = f"{value:.17e}".split("e")
    shortest = repr(value)
    digits = shortest.replace("-", "").split("e")[0].replace(".", "").lstrip("0").rstrip("0") or "0"
    sign = "-" if value < 0 else ""
    return f"{sign}{digits[0]}.{digits[1:] or '0'}E{int(exponent)}"


def widened(declaration, value):
    """An int given to what `declaration` types as a floating-point number is one from there on."""
    declared = declaration.child_by_field_name("type")
    floating = declared is not None and declared.text in (b"float", b"double")
    return float(value) if floating and type(value) is int else value


def jstr(value):
    """`String.valueOf`."""
    if isinstance(value, Poison):
        raise Unresolved(value.reason)
    if value is None:
        return "null"
    if value is True:
        return "true"
    if value is False:
        return "false"
    if isinstance(value, float):
        return jdouble(value)
    if isinstance(value, (int, str)):
        return str(value)
    if isinstance(value, EnumValue):
        return value.name
    if isinstance(value, ClassRef):
        return f"class {value.name}"
    if isinstance(value, list):
        return "[" + ", ".join(jstr(v) for v in value) + "]"
    if isinstance(value, Builder):
        return " ".join(value.tokens)
    if isinstance(value, StringBuilder):
        return value.text
    if isinstance(value, dict):
        return "{" + ", ".join(f"{jstr(k)}={jstr(v)}" for k, v in value.items()) + "}"
    raise Unresolved(f"no string form for {type(value).__name__}")


def absolute(value):
    """`File.getAbsolutePath()`: GATK's tests run from the checkout's root."""
    text = jstr(value)
    if text.startswith(("/", "gs://", "gendb", "hdfs:", "file:", "http")) or not text:
        return text
    return f"{ROOT}/{text}"


def normalized(path):
    """What `new File(path)` and `Paths.get(path)` keep: no repeated or trailing separator."""
    if "://" in path:
        return path
    path = re.sub(r"/+", "/", path)
    return path.rstrip("/") if len(path) > 1 else path


def join_path(parent, child):
    parent, child = jstr(parent), jstr(child)
    if child.startswith("/") or not parent:
        return normalized(child)
    return normalized(parent + "/" + child)


def jformat(fmt, args):
    """`String.format` for the conversions tests use."""
    args = list(args)
    position = 0

    def one(match):
        nonlocal position
        index, flags, width, precision, conversion = match.groups()
        if conversion == "%":
            return "%"
        if conversion == "n":
            return "\n"
        if index:
            value = args[int(index[:-1]) - 1]
        else:
            if position >= len(args):
                raise Unresolved("String.format with too few arguments")
            value = args[position]
            position += 1
        if conversion in "sS":
            text = jstr(value)
        elif conversion == "d":
            text = str(int(value))
        elif conversion == "f":
            text = f"{float(value):.{int(precision[1:]) if precision else 6}f}"
        elif conversion == "b":
            text = jstr(bool(value))
        else:
            raise Unresolved(f"String.format conversion %{conversion}")
        if width:
            flags = flags or ""
            text = text.ljust(int(width)) if "-" in flags else text.zfill(int(width)) if "0" in flags else text.rjust(int(width))
        return text.upper() if conversion == "S" else text

    return re.sub(r"%(\d+\$)?([-#+ 0,(<]*)?(\d+)?(\.\d+)?([a-zA-Z%])", one, fmt)


def escape_expressions(args):
    """`Utils.escapeExpressions`: split on spaces, keeping a quoted expression whole."""
    for delimiter in ("'", '"'):
        if delimiter in args:
            out, split = [], args.split(delimiter)
            for i in range(0, len(split) - 1, 2):
                if split[i].strip():
                    out += split[i].strip().split()
                out.append(split[i + 1])
            if len(split) % 2 == 1 and split[-1].strip():
                out += split[-1].strip().split()
            return out
    return args.split()


def java_string(node):
    """A string literal's value, text blocks included."""
    raw = node.text.decode()
    if raw.startswith('"""'):
        body = raw[3:-3].split("\n", 1)[1] if "\n" in raw[3:-3] else raw[3:-3]
        lines = body.split("\n")
        indent = min((len(l) - len(l.lstrip()) for l in lines if l.strip()), default=0)
        body = "\n".join(l[indent:].rstrip() for l in lines)
    else:
        body = raw[1:-1]
    return re.sub(
        r"\\(u+[0-9a-fA-F]{4}|[0-7]{1,3}|.)",
        lambda m: (
            chr(int(m.group(1).lstrip("u"), 16)) if m.group(1)[0] == "u"
            else chr(int(m.group(1), 8)) if m.group(1)[0] in "01234567"
            else {"n": "\n", "t": "\t", "r": "\r", "b": "\b", "f": "\f", "s": " ", "\n": ""}.get(m.group(1), m.group(1))
        ),
        body,
    )


# ---------------------------------------------------------------------------------------------
# The sources: every class of the checkout's main and test trees, by simple name.


class ClassInfo:
    def __init__(self, node, package, path, outer=None, static_imports=()):
        self.node, self.package, self.path, self.outer = node, package, path, outer
        self.static_imports = static_imports
        self.name = node.child_by_field_name("name").text.decode()
        superclass = node.child_by_field_name("superclass")
        self.superclass = None
        if superclass is not None:
            type_node = kids(superclass)[0]
            if type_node.type == "generic_type":
                type_node = kids(type_node)[0]
            self.superclass = type_node.text.decode().split(".")[-1]
        self.fields, self.methods, self.enum_constants, self.static_blocks = {}, {}, [], []
        self.constructors = []
        self.annotations = annotations(node)
        self.abstract = has_modifier(node, "abstract")
        body = node.child_by_field_name("body")
        members = []
        for child in kids(body) if body is not None else ():
            # An enum's fields, methods and `static {}` sit in its body declarations.
            members += kids(child) if child.type == "enum_body_declarations" else [child]
        for child in members:
            if child.type == "field_declaration":
                for declarator in child.children_by_field_name("declarator"):
                    self.fields[declarator.child_by_field_name("name").text.decode()] = (child, declarator)
            elif child.type == "method_declaration":
                self.methods.setdefault(child.child_by_field_name("name").text.decode(), []).append(child)
            elif child.type == "constructor_declaration":
                self.constructors.append(child)
            elif child.type == "static_initializer":
                self.static_blocks += [c for c in kids(child) if c.type == "block"]
            elif child.type == "enum_constant":
                self.enum_constants.append(child.child_by_field_name("name").text.decode())


def kids(node):
    """Named children, comments left out: a comment inside an array initializer is a child too."""
    return [c for c in node.named_children if c.type not in ("line_comment", "block_comment")]


def has_modifier(node, word):
    for child in node.children:
        if child.type == "modifiers":
            return any(c.type == word for c in child.children)
    return False


def annotations(node):
    """{name: {key: value node}} of a declaration's annotations."""
    found = {}
    for child in node.children:
        if child.type != "modifiers":
            continue
        for annotation in kids(child):
            if annotation.type not in ("annotation", "marker_annotation"):
                continue
            name = annotation.child_by_field_name("name").text.decode().split(".")[-1]
            values = {}
            arguments = annotation.child_by_field_name("arguments")
            for pair in kids(arguments) if arguments is not None else ():
                if pair.type == "element_value_pair":
                    values[pair.child_by_field_name("key").text.decode()] = pair.child_by_field_name("value")
                else:
                    values["value"] = pair
            found[name] = values
    return found


class Sources:
    def __init__(self, roots):
        import tree_sitter
        import tree_sitter_java

        self.parser = tree_sitter.Parser(tree_sitter.Language(tree_sitter_java.language()))
        self.classes, self.nested, self.qualified, self.known_sites = {}, {}, {}, {}
        for root in roots:
            for path in sorted(Path(root).rglob("*.java")):
                self.load(path)

    def load(self, path):
        tree = self.parser.parse(path.read_bytes())
        package, static_imports, imports = "", [], {}
        for child in kids(tree.root_node):
            if child.type == "package_declaration":
                package = kids(child)[0].text.decode()
            if child.type == "import_declaration" and not any(c.type in ("static", "asterisk") for c in child.children):
                dotted = kids(child)[0].text.decode()
                imports[dotted.split(".")[-1]] = dotted
            if child.type == "import_declaration" and any(c.type == "static" for c in child.children):
                parts = kids(child)[0].text.decode().split(".")
                star = any(c.type == "asterisk" for c in child.children)
                # (the class's outer class, the class, the member): a nested class's simple name is
                # not unique, `Mode` alone names several.
                static_imports.append((parts[-2], parts[-1], "*") if star else (parts[-3], parts[-2], parts[-1]))

        def walk(node, outer):
            for child in kids(node):
                if child.type in ("class_declaration", "enum_declaration", "interface_declaration", "record_declaration"):
                    info = ClassInfo(child, package, path, outer, static_imports)
                    info.imports = imports
                    qualified = f"{outer.qualified}.{info.name}" if outer is not None else f"{package}.{info.name}"
                    info.qualified = qualified
                    self.qualified.setdefault(qualified, info)
                    self.classes.setdefault(info.name, info)
                    if outer is not None:
                        self.nested.setdefault((outer.name, info.name), info)
                    body = child.child_by_field_name("body")
                    if body is not None:
                        walk(body, info)
                        for inner in kids(body):
                            if inner.type == "enum_body_declarations":
                                walk(inner, info)

        walk(tree.root_node, None)

    def resolve(self, name, info):
        """A class by its simple name as `info` sees it: its own nested classes and its outers',
        then its file's imports and its package, then any class of that name, since a simple
        name (`TestCase`, `VariantType`) is not unique across the sources."""
        here = info
        while here is not None:
            for owner in self.chain(here):
                if (owner.name, name) in self.nested:
                    return self.nested[(owner.name, name)]
            here = here.outer
        if info is not None:
            imported = getattr(info, "imports", {}).get(name)
            if imported in self.qualified:
                return self.qualified[imported]
            if f"{info.package}.{name}" in self.qualified:
                return self.qualified[f"{info.package}.{name}"]
        return self.classes.get(name)

    def chain(self, info):
        """The class and its superclasses that the sources hold, nearest first."""
        seen = []
        while info is not None and info not in seen:
            seen.append(info)
            info = self.classes.get(info.superclass) if info.superclass else None
        return seen

    def runners(self, info):
        """The methods a class runs the tool with: the framework's, and its helpers that reach one."""
        if not hasattr(info, "runners"):
            helpers = {}
            for owner in self.chain(info):
                for name, methods in owner.methods.items():
                    helpers.setdefault(name, set()).update(*map(called, methods))
            info.runners = set(RUNNERS)
            while more := {name for name, calls in helpers.items() if calls & info.runners} - info.runners:
                info.runners |= more
        return info.runners

    def sites(self, method, info):
        """The calls in a method that run the tool."""
        if (method.id, info.name) not in self.known_sites:
            self.known_sites[method.id, info.name] = [
                c for c in walk(method)
                if c.type == "method_invocation" and c.child_by_field_name("name").text.decode() in self.runners(info)]
        return self.known_sites[method.id, info.name]


# ---------------------------------------------------------------------------------------------
# The evaluator.


class Run:
    """One test method's execution: the temporary files it made and the commands it ran."""

    def __init__(self, test, sources):
        self.test, self.sources = test, sources
        self.counter, self.touch, self.mkdir, self.invocations, self.copy = 0, [], [], [], []
        # Inside an `assertThrows` lambda: what runs there is expected to fail.
        self.throwing = 0
        self.steps = 0
        self.instance = {}
        # The methods being evaluated: an overload of the same arity (`f(String)` calling
        # `f(File)`) cannot be told apart without types, and must not be taken for itself.
        self.stack = []
        # For each of them, whether a statement we could not evaluate may already have returned.
        self.unsure = []
        # The methods evaluated, the calls made, and the code the test goes past without running it.
        self.called, self.seen, self.passed = {}, set(), []

    def unreached(self):
        """A call that runs the tool, in a method the test goes through, which was not made and
        which nothing we evaluated goes past."""
        passed = {child.id for node in self.passed for child in walk(node)}
        return next((call for method, info in self.called.values() for call in self.sources.sites(method, info)
                     if call.id not in self.seen and call.id not in passed), None)

    def temp(self, prefix, suffix, directory=False):
        self.counter += 1
        name = re.sub(r"[^\w.+-]", "_", f"{jstr(prefix)}{self.counter}{'' if suffix is None else jstr(suffix)}")
        path = f"{OUT}/{name}"
        (self.mkdir if directory else self.touch).append(path)
        return path


def absolute(text):
    """The checkout's files by their path in the container, where the tests name them from its root."""
    return RELATIVE_RESOURCE.sub(lambda m: f"{ROOT}/src/{m.group(1)}/resources/", text)


def gatk_extension(extension):
    """`IOUtils.createTempFile`/`createTempPath` prepend the dot an extension lacks, unlike
    `File.createTempFile`: `createTempFile("test", "fasta")` is `test<n>.fasta`."""
    extension = jstr(extension)
    return extension if extension.startswith(".") else f".{extension}"


class Interpreter:
    def __init__(self, run, this):
        self.run, self.this, self.sources = run, this, run.sources

    # --- names --------------------------------------------------------------------------------

    def tool_name(self):
        for info in self.sources.chain(self.this):
            if info.name in FRAMEWORK:
                break
            for method in info.methods.get("getTestedToolName", []):
                return jstr(self.call(method, [], info))
        return self.tested_class_name()

    def overridden(self, name, args):
        """A test class's own definition of a framework helper, which wins as it does in Java."""
        for owner in self.sources.chain(self.this):
            if owner.name in FRAMEWORK:
                return NOT_NATIVE
            for method in sorted(owner.methods.get(name, []), key=lambda m: not fits(m, args)):
                if len(kids(method.child_by_field_name("parameters"))) == len(args) and method not in self.run.stack:
                    return self.call(method, args, owner)
        return NOT_NATIVE

    def tested_class_name(self):
        value = self.overridden("getTestedClassName", [])
        if value is not NOT_NATIVE:
            return jstr(value)
        name = self.this.name
        for suffix in ("IntegrationTest", "UnitTest", "Test"):
            if name.endswith(suffix):
                return name[: -len(suffix)]
        return name

    def field(self, info, name):
        """A field's value, looked up through the class chain and the enclosing classes."""
        for owner in self.sources.chain(info):
            key = (owner.name, name)
            if key in self.run.instance:
                return self.run.instance[key]
            if name in owner.enum_constants:
                return EnumValue(name)
            if name in owner.fields:
                declaration, declarator = owner.fields[name]
                value_node = declarator.child_by_field_name("value")
                if value_node is None:
                    # A `static {}` block assigns it, as the class's first use runs it in Java.
                    if owner.static_blocks and (owner.name, "<clinit>") not in self.run.instance:
                        self.run.instance[(owner.name, "<clinit>")] = True
                        for block in owner.static_blocks:
                            try:
                                Interpreter(self.run, owner).statement(block, {"scopes": []})
                            except (Unresolved, Return, Thrown, ArithmeticError, LookupError, TypeError, ValueError, AttributeError):
                                pass
                        if key in self.run.instance:
                            return self.run.instance[key]
                    raise Unresolved(f"field {owner.name}.{name} has no initializer")
                try:
                    value = widened(declaration, Interpreter(self.run, owner).eval(value_node, {"scopes": []}))
                except (Unresolved, Return, Thrown, ArithmeticError, LookupError, TypeError, ValueError, AttributeError) as error:
                    value = Poison(str(error))
                self.run.instance[key] = value
                return value
        if info is not None and info.outer is not None:
            return self.field(info.outer, name)
        for outer, owner, member in info.static_imports if info is not None else ():
            imported = self.sources.nested.get((outer, owner)) or self.sources.classes.get(owner)
            if member in (name, "*") and imported is not None and imported is not info:
                try:
                    return self.field(imported, name)
                except Unresolved:
                    continue
        raise Unresolved(f"unknown name {name}")

    def lookup(self, name, env):
        for scope in reversed(env["scopes"]):
            if name in scope:
                return scope[name]
        try:
            return self.field(self.this, name)
        except Unresolved:
            if self.sources.resolve(name, self.this) is not None:
                return ClassRef(name, self.sources.resolve(name, self.this))
            if name[:1].isupper() and not name.isupper():
                return ClassRef(name)
            raise

    # --- statements ---------------------------------------------------------------------------

    def call(self, method, args, owner, scopes=None):
        params = method.child_by_field_name("parameters")
        scope = {}
        names = []
        for param in kids(params) if params is not None else ():
            if param.type == "formal_parameter":
                names.append((param.child_by_field_name("name").text.decode(), False))
                if len(names) <= len(args):
                    args = [*args[:len(names) - 1], widened(param, args[len(names) - 1]), *args[len(names):]]
            elif param.type == "spread_parameter":
                names.append((kids(param)[-1].child_by_field_name("name").text.decode(), True))
        for i, (name, spread) in enumerate(names):
            if spread:
                rest = args[i:]
                scope[name] = rest[0] if len(rest) == 1 and isinstance(rest[0], list) else rest
            elif i < len(args):
                scope[name] = args[i]
        body = method.child_by_field_name("body")
        if body is None:
            raise Unresolved(f"abstract method {owner.name}.{method.child_by_field_name('name').text.decode()}")
        inner = Interpreter(self.run, owner if has_modifier(method, "static") else self.this)
        env = {"scopes": (scopes or []) + [scope]}
        self.run.stack.append(method)
        self.run.unsure.append(False)
        self.run.called[method.id, inner.this.name] = method, inner.this
        try:
            inner.block(body, env)
        except Return as done:
            return done.value
        finally:
            self.run.stack.pop()
            self.run.unsure.pop()
        returns = method.child_by_field_name("type")
        if returns is not None and returns.type != "void_type":
            return Poison(f"what {method.child_by_field_name('name').text.decode()} returns")
        return None

    def block(self, node, env):
        env["scopes"].append({})
        statements = kids(node)
        try:
            for k, statement in enumerate(statements):
                try:
                    self.statement(statement, env)
                except Return:
                    self.run.passed += statements[k + 1:]
                    raise
        finally:
            env["scopes"].pop()

    def bind(self, env, name, value):
        env["scopes"][-1][name] = value

    def assign(self, env, name, value):
        for scope in reversed(env["scopes"]):
            if name in scope:
                scope[name] = value
                return
        for owner in self.sources.chain(self.this):
            if name in owner.fields:
                self.run.instance[(owner.name, name)] = value
                return
        self.bind(env, name, value)

    def poison(self, node, env, reason):
        """Every variable a statement we cannot evaluate might change."""
        for child in walk(node):
            target = None
            if child.type == "assignment_expression":
                target = child.child_by_field_name("left")
            elif child.type in ("method_invocation", "method_reference"):
                target = child.child_by_field_name("object") if child.type == "method_invocation" else kids(child)[0]
                # A call may change the local it is made on; a field (a constant, mostly) stays.
                if target is not None and not any(target.text.decode() in scope for scope in env["scopes"]):
                    target = None
            elif child.type == "variable_declarator":
                target = child.child_by_field_name("name")
            if target is not None and target.type == "identifier":
                self.assign(env, target.text.decode(), Poison(reason))
        if self.runs_the_tool(node):
            raise Lost(reason)
        if self.run.unsure and any(child.type == "return_statement" for child in own(node)):
            self.run.unsure[-1] = True

    def runs_the_tool(self, node):
        """Whether a statement runs the tool, itself or in a helper of the test's classes."""
        return bool(called(node) & self.sources.runners(self.this))

    def statement(self, node, env):
        self.run.steps += 1
        if self.run.steps > 200_000:
            raise Unresolved("evaluation budget exhausted")
        kind = node.type
        if kind in ("line_comment", "block_comment", "empty_statement", "assert_statement",
                    "local_class_declaration", "class_declaration", "labeled_statement_"):
            return
        if kind in ("block", "constructor_body"):
            return self.block(node, env)
        if kind == "explicit_constructor_invocation":
            # `super(...)` builds what no test reads; `this(...)` is the other constructor.
            if kids(node)[0].type == "this":
                args = self.arguments(node, env)
                for constructor in self.this.constructors:
                    if constructor not in self.run.stack and len([p for p in kids(constructor.child_by_field_name("parameters")) if p.type == "formal_parameter"]) == len(args):
                        return self.call(constructor, args, self.this)
            return None
        if kind == "local_variable_declaration":
            for declarator in node.children_by_field_name("declarator"):
                name = declarator.child_by_field_name("name").text.decode()
                value = declarator.child_by_field_name("value")
                try:
                    self.bind(env, name, None if value is None else widened(node, self.eval(value, env)))
                except EVALUATION_ERRORS as error:
                    self.bind(env, name, Poison(str(error) or type(error).__name__))
                    if self.runs_the_tool(value):
                        raise Lost(str(error) or type(error).__name__)
            return
        if kind == "expression_statement":
            try:
                self.eval(kids(node)[0], env)
            except EVALUATION_ERRORS as error:
                self.poison(node, env, str(error) or type(error).__name__)
            return
        if kind == "if_statement":
            try:
                condition = truthy(self.eval(node.child_by_field_name("condition"), env))
            except EVALUATION_ERRORS as error:
                return self.poison(node, env, f"branch on {error}")
            branch, other = (node.child_by_field_name(b) for b in ("consequence", "alternative")[::1 if condition else -1])
            if other is not None:
                self.run.passed.append(other)
            if branch is not None:
                self.statement(branch, env)
            return
        if kind == "enhanced_for_statement":
            try:
                items = self.eval(node.child_by_field_name("value"), env)
                if isinstance(items, Poison):
                    raise Unresolved(items.reason)
                items = list(items)
            except (Unresolved, TypeError) as error:
                return self.poison(node, env, f"loop over {error}")
            name = node.child_by_field_name("name").text.decode()
            if not items:
                self.run.passed.append(node)
            for item in items:
                env["scopes"].append({name: item})
                try:
                    self.statement(node.child_by_field_name("body"), env)
                except Jump as jump:
                    if str(jump) == "break_statement":
                        break
                finally:
                    env["scopes"].pop()
            return
        if kind == "for_statement":
            env["scopes"].append({})
            try:
                for init in node.children_by_field_name("init"):
                    self.statement(init, env) if init.type.endswith("declaration") else self.eval(init, env)
                for turn in range(10_000):
                    condition = node.child_by_field_name("condition")
                    if condition is not None and not truthy(self.eval(condition, env)):
                        if turn == 0:
                            self.run.passed.append(node)
                        break
                    try:
                        self.statement(node.child_by_field_name("body"), env)
                    except Jump as jump:
                        if str(jump) == "break_statement":
                            break
                    for update in node.children_by_field_name("update"):
                        self.eval(update, env)
            except Unresolved as error:
                self.poison(node, env, f"loop on {error}")
            finally:
                env["scopes"].pop()
            return
        if kind == "try_statement":
            try:
                self.statement(node.child_by_field_name("body"), env)
            finally:
                for child in kids(node):
                    if child.type == "finally_clause":
                        self.statement(kids(child)[-1], env)
            return
        if kind == "try_with_resources_statement":
            env["scopes"].append({})
            try:
                resources = node.child_by_field_name("resources")
                for resource in kids(resources):
                    if resource.type == "resource" and resource.child_by_field_name("name") is not None:
                        try:
                            value = self.eval(resource.child_by_field_name("value"), env)
                        except Unresolved as error:
                            value = Poison(str(error))
                        self.bind(env, resource.child_by_field_name("name").text.decode(), value)
                self.statement(node.child_by_field_name("body"), env)
            finally:
                env["scopes"].pop()
            return
        if kind == "return_statement":
            unsure = self.run.unsure and self.run.unsure[-1]
            try:
                value = self.eval(kids(node)[0], env) if kids(node) else None
            except EVALUATION_ERRORS as error:
                # What the method did is done; only its value is unknown.
                self.poison(node, env, str(error) or type(error).__name__)
                value = Poison(str(error) or type(error).__name__)
            raise Return(Poison("a return before this one") if unsure else value)
        if kind == "throw_statement":
            if self.run.unsure and self.run.unsure[-1]:
                raise Unresolved("a return before this throw")
            raise Thrown()
        if kind in ("break_statement", "continue_statement") and not kids(node):
            raise Jump(kind)
        if kind in ("while_statement", "do_statement", "switch_expression", "switch_statement",
                    "synchronized_statement", "yield_statement", "break_statement", "continue_statement"):
            return self.poison(node, env, f"{kind} is not evaluated")
        raise Unresolved(f"statement {kind}")

    # --- expressions --------------------------------------------------------------------------

    def eval(self, node, env):
        kind = node.type
        if kind == "string_literal":
            return java_string(node)
        if kind == "character_literal":
            return java_string(node)
        if kind in ("decimal_integer_literal", "hex_integer_literal", "octal_integer_literal", "binary_integer_literal"):
            return int(node.text.decode().rstrip("lL").replace("_", ""), 0 if kind != "decimal_integer_literal" else 10)
        if kind == "decimal_floating_point_literal":
            return float(node.text.decode().rstrip("fFdD").replace("_", ""))
        if kind == "true":
            return True
        if kind == "false":
            return False
        if kind == "null_literal":
            return None
        if kind == "this":
            return ClassRef("this", self.this)
        if kind == "identifier":
            value = self.lookup(node.text.decode(), env)
            if isinstance(value, Poison):
                raise Unresolved(value.reason)
            return value
        if kind in ("parenthesized_expression", "cast_expression"):
            value = self.eval(kids(node)[-1] if kind == "cast_expression" else kids(node)[0], env)
            return widened(node, value) if kind == "cast_expression" else value
        if kind == "class_literal":
            name = kids(node)[0].text.decode().split(".")[-1].split("<")[0]
            return ClassRef(name, self.sources.resolve(name, self.this))
        if kind == "field_access":
            return self.field_access(node, env)
        if kind == "array_access":
            return self.eval(node.child_by_field_name("array"), env)[int(self.eval(node.child_by_field_name("index"), env))]
        if kind == "binary_expression":
            return self.binary(node, env)
        if kind == "unary_expression":
            operand = self.eval(node.child_by_field_name("operand"), env)
            operator = node.child_by_field_name("operator").text.decode()
            return {"!": lambda v: not v, "-": lambda v: -v, "+": lambda v: v}[operator](operand)
        if kind == "ternary_expression":
            condition = truthy(self.eval(node.child_by_field_name("condition"), env))
            self.run.passed.append(node.child_by_field_name("alternative" if condition else "consequence"))
            return self.eval(node.child_by_field_name("consequence" if condition else "alternative"), env)
        if kind == "assignment_expression":
            left, right = node.child_by_field_name("left"), node.child_by_field_name("right")
            operator = node.child_by_field_name("operator").text.decode()
            value = self.eval(right, env)
            if operator == "+=":
                current = self.eval(left, env)
                value = current + value if isinstance(current, (int, float)) and isinstance(value, (int, float)) else jstr(current) + jstr(value)
            elif operator != "=":
                raise Unresolved(f"assignment {operator}")
            if left.type == "identifier":
                self.assign(env, left.text.decode(), value)
            elif left.type == "field_access" and left.child_by_field_name("object").type == "this":
                # `this.x = x`: the field, not the parameter that shadows it.
                self.assign({"scopes": []}, left.child_by_field_name("field").text.decode(), value)
            elif left.type == "array_access":
                self.eval(left.child_by_field_name("array"), env)[int(self.eval(left.child_by_field_name("index"), env))] = value
            else:
                raise Unresolved("assignment to an expression")
            return value
        if kind == "update_expression":
            target = next(c for c in kids(node))
            delta = 1 if "++" in node.text.decode() else -1
            value = self.eval(target, env)
            self.assign(env, target.text.decode(), value + delta)
            return value
        if kind == "array_initializer":
            return [self.eval(child, env) for child in kids(node)]
        if kind == "array_creation_expression":
            value = node.child_by_field_name("value")
            if value is not None:
                return self.eval(value, env)
            dimensions = node.child_by_field_name("dimensions")
            sizes = [c for c in kids(node) if c.type == "dimensions_expr"]
            if sizes:
                return [None] * int(self.eval(sizes[0].named_children[0], env))
            return []
        if kind == "object_creation_expression":
            return self.construct(node, env)
        if kind == "method_invocation":
            return self.invoke(node, env)
        if kind == "lambda_expression":
            return Lambda(node, env, self.this)
        if kind == "method_reference":
            parts = kids(node)
            name = parts[1].text.decode() if len(parts) > 1 else "new"
            try:
                target = self.eval(parts[0], env)
            except Unresolved:
                if any(parts[0].text.decode() in scope for scope in env["scopes"]):
                    raise
                target = ClassRef(parts[0].text.decode().split(".")[-1], self.sources.resolve(parts[0].text.decode().split(".")[-1], self.this))
            return MethodRef(target, name)
        if kind == "instanceof_expression":
            raise Unresolved("instanceof")
        raise Unresolved(f"expression {kind}")

    def binary(self, node, env):
        operator = node.child_by_field_name("operator").text.decode()
        left = self.eval(node.child_by_field_name("left"), env)
        if operator == "&&":
            return truthy(left) and truthy(self.eval(node.child_by_field_name("right"), env))
        if operator == "||":
            return truthy(left) or truthy(self.eval(node.child_by_field_name("right"), env))
        right = self.eval(node.child_by_field_name("right"), env)
        if operator == "+":
            if isinstance(left, (int, float)) and isinstance(right, (int, float)) and not isinstance(left, bool):
                return left + right
            return jstr(left) + jstr(right)
        if operator in ("==", "!="):
            same = left is right if not isinstance(left, (int, float, str, type(None), bool)) else left == right
            if isinstance(left, EnumValue) and isinstance(right, EnumValue):
                same = left.name == right.name
            return same if operator == "==" else not same
        numbers = {"-": lambda a, b: a - b, "*": lambda a, b: a * b, "<": lambda a, b: a < b,
                   ">": lambda a, b: a > b, "<=": lambda a, b: a <= b, ">=": lambda a, b: a >= b,
                   "%": lambda a, b: a % b,
                   "/": lambda a, b: a // b if isinstance(a, int) and isinstance(b, int) else a / b}
        if operator in numbers:
            return numbers[operator](left, right)
        raise Unresolved(f"operator {operator}")

    def field_access(self, node, env):
        target, name = node.child_by_field_name("object"), node.child_by_field_name("field").text.decode()
        if target.type in ("this", "super"):
            return self.field(self.this, name)
        try:
            owner = self.eval(target, env)
        except Unresolved:
            # A qualified class name: `org.x.Tool.CONSTANT`.
            owner = ClassRef(target.text.decode().split(".")[-1], self.sources.resolve(target.text.decode().split(".")[-1], self.this))
        if isinstance(owner, ClassRef):
            if (owner.name, name) in (("File", "separator"), ("File", "pathSeparator")):
                return "/" if name == "separator" else ":"
            if (owner.name, name) in (("Collections", "EMPTY_LIST"), ("Collections", "EMPTY_SET")):
                return []
            if owner.info is None and owner.name in ("StandardCopyOption", "LinkOption", "StandardOpenOption"):
                return EnumValue(name)
            if owner.info is None:
                raise Unresolved(f"constant {owner.name}.{name} is outside the sources")
            if (owner.info.name, name) in self.sources.nested:
                return ClassRef(name, self.sources.nested[(owner.info.name, name)])
            return self.field(owner.info, name)
        if name == "length" and isinstance(owner, (list, str)):
            return len(owner)
        if isinstance(owner, Obj):
            return Interpreter(ObjRun(self.run, owner.fields), owner.info).field(owner.info, name)
        raise Unresolved(f"field {name} of a {type(owner).__name__}")

    def arguments(self, node, env):
        arguments = node.child_by_field_name("arguments")
        return [self.eval(child, env) for child in kids(arguments)] if arguments is not None else []

    def construct(self, node, env):
        type_node = node.child_by_field_name("type")
        name = type_node.text.decode().split("<")[0].split(".")[-1]
        if kids(node)[-1].type == "class_body":
            if name in ("ArgumentsBuilder",):
                raise Unresolved("anonymous ArgumentsBuilder")
        return self.made(name, self.arguments(node, env), anonymous=kids(node)[-1].type == "class_body")

    def made(self, name, args, anonymous=False):
        """`new name(args)`."""
        if name == "File":
            # `new File(parent, "/child")` is under the parent, unlike `Path.resolve`.
            return normalized(jstr(args[0])) if len(args) == 1 else join_path(args[0], jstr(args[1]).lstrip("/"))
        if name in ("GATKPath", "PicardHtsPath", "HtsPath", "URI"):
            return jstr(args[0])
        if name == "ArgumentsBuilder":
            builder = Builder()
            for arg in (args[0] if args else []):
                builder.raw(arg)
            return builder
        if name == "IntegrationTestSpec":
            outputs = len(args[1]) if isinstance(args[1], list) else int(args[1])
            # `IntegrationTestSpec(args, n, SomeException.class)`: the run is expected to throw.
            return Spec(jstr(args[0]), outputs, fails=len(args) > 2)
        if name in ("ArrayList", "LinkedList", "HashSet", "LinkedHashSet", "TreeSet"):
            items = list(args[0]) if args and isinstance(args[0], (list, tuple)) else []
            return sorted(items) if name == "TreeSet" else items
        if name in ("HashMap", "LinkedHashMap", "TreeMap"):
            items = dict(args[0]) if args and isinstance(args[0], dict) else {}
            return dict(sorted(items.items(), key=lambda kv: jstr(kv[0]))) if name == "TreeMap" else items
        if name == "Lazy":
            return LazyValue(args[0])
        if name == "StringBuilder":
            return StringBuilder(jstr(args[0]) if args and isinstance(args[0], (str, StringBuilder)) else "")
        if name == "String":
            return jstr(args[0]) if args else ""
        if name == "SimpleInterval":
            if len(args) == 1:
                return jstr(args[0])
            return f"{jstr(args[0])}:{jstr(args[1])}-{jstr(args[2])}"
        if name in ("Main",):
            return ClassRef("Main")
        if name in self.sources.classes and name.endswith("IntegrationTest"):
            return ClassRef("this", self.sources.classes[name])
        info = self.sources.resolve(name, self.this)
        if info is not None and not anonymous:
            return self.instantiate(info, args)
        raise Unresolved(f"new {name}")

    def instantiate(self, info, args):
        obj = Obj(info)
        components = info.node.child_by_field_name("parameters") if info.node.type == "record_declaration" else None
        if components is not None and not info.constructors:
            # A record: its canonical constructor stores each component.
            names = [c.child_by_field_name("name").text.decode() for c in kids(components) if c.type == "formal_parameter"]
            obj.fields.update({(info.name, n): v for n, v in zip(names, args)})
            return obj
        inner = Interpreter(ObjRun(self.run, obj.fields), info)
        for constructor in info.constructors:
            if len([p for p in kids(constructor.child_by_field_name("parameters")) if p.type == "formal_parameter"]) == len(args):
                inner.call(constructor, args, info)
                break
        else:
            if args:
                raise Unresolved(f"new {info.name}/{len(args)}")
        return obj

    def invoke(self, node, env):
        self.run.seen.add(node.id)
        name = node.child_by_field_name("name").text.decode()
        target_node = node.child_by_field_name("object")
        arguments = node.child_by_field_name("arguments")
        arg_nodes = kids(arguments) if arguments is not None else []
        if target_node is None or target_node.type in ("this", "super"):
            return self.own_method(name, arg_nodes, env, super_call=target_node is not None and target_node.type == "super")
        try:
            target = self.eval(target_node, env)
        except Unresolved:
            if target_node.type in ("identifier", "field_access", "scoped_identifier") and target_node.text.decode().split(".")[-1][:1].isupper():
                target = ClassRef(target_node.text.decode().split(".")[-1], self.sources.resolve(target_node.text.decode().split(".")[-1], self.this))
            else:
                self.lambdas(arg_nodes, env)
                raise
        if isinstance(target, ClassRef) and target.name == "this":
            return Interpreter(self.run, target.info).own_method(name, arg_nodes, env, interpreter=self)
        args = [self.eval(child, env) for child in arg_nodes] if name not in LAZY else None
        if isinstance(target, (type(None), list, dict, tuple)) and not target:
            self.run.passed += [child for child in arg_nodes if child.type == "lambda_expression"]
        try:
            return self.member(target, name, args, arg_nodes, env)
        except Unresolved:
            self.lambdas(arg_nodes, env)
            raise

    def lambdas(self, arg_nodes, env):
        """Run the zero-argument lambdas of a call we cannot evaluate: `assertThrows(X.class, () -> runCommandLine(args))`."""
        for child in arg_nodes:
            if child.type == "lambda_expression":
                self.run_lambda(Lambda(child, env, self.this))

    def run_lambda(self, fn, args=()):
        if isinstance(fn, Composed):
            value = args[0]
            for function in fn.functions:
                value = self.run_lambda(function, [value])
            return value
        if isinstance(fn, MethodRef):
            if fn.name == "new":
                return self.made(fn.target.name, list(args))
            if isinstance(fn.target, ClassRef) and fn.target.name == "this":
                return Interpreter(self.run, fn.target.info or self.this).dispatch(fn.name, list(args))
            if isinstance(fn.target, ClassRef):
                if args and not (fn.target.info and fn.target.info.methods.get(fn.name)):
                    return self.member(args[0], fn.name, list(args[1:]), [], {"scopes": []})
                return self.static(fn.target, fn.name, list(args))
            return self.member(fn.target, fn.name, list(args), [], {"scopes": []})
        body = fn.node.child_by_field_name("body")
        params = fn.node.child_by_field_name("parameters")
        names = [n.text.decode() for n in ([params] if params is not None and params.type == "identifier" else walk(params))
                 if n.type == "identifier"] if params is not None else []
        names = names[-len(args):] if args else []
        env = {"scopes": fn.env["scopes"] + [dict(zip(names, args))]}
        inner = Interpreter(self.run, fn.this)
        try:
            if body.type == "block":
                inner.block(body, env)
                return None
            return inner.eval(body, env)
        except Return as done:
            return done.value
        except Thrown:
            return None

    def own_method(self, name, arg_nodes, env, super_call=False, interpreter=None):
        caller = interpreter or self
        return self.dispatch(name, [caller.eval(child, env) for child in arg_nodes], super_call)

    def dispatch(self, name, args, super_call=False):
        if name == "values" and not args and self.this.enum_constants:
            return [EnumValue(c) for c in self.this.enum_constants]
        if name in RUNNERS and name != "executeTest":
            return self.runner(name, args)
        native = self.native(name, args)
        if native is not NOT_NATIVE:
            return native
        chain = self.sources.chain(self.this)
        if super_call:
            chain = chain[1:]
        for owner in chain + ([self.this.outer] if self.this.outer else []):
            for method in sorted(owner.methods.get(name, []), key=lambda m: not fits(m, args)):
                params = method.child_by_field_name("parameters")
                count = len([p for p in kids(params) if p.type in ("formal_parameter", "spread_parameter")])
                spread = any(p.type == "spread_parameter" for p in kids(params))
                if count == len(args) or (spread and len(args) >= count - 1):
                    if method.child_by_field_name("body") is None or method in self.run.stack:
                        continue
                    return Interpreter(self.run, self.this).call(method, args, owner)
        raise Unresolved(f"method {name}/{len(args)}")

    def native(self, name, args):
        """The test framework's own helpers, unless the test class overrides them."""
        if name not in ("getTestedClassName", "getTestedToolName", "getClass", "extractFastaTarGzToTemp",
                        "makeCommandLineArgs"):
            value = self.overridden(name, args)
            if value is not NOT_NATIVE:
                return value
        if name in ("createTempFile", "createTempPath"):
            return self.run.temp(args[0] if args else "default", gatk_extension(args[1]) if len(args) > 1 else ".tmp")
        if name == "createTempDir":
            return self.run.temp(args[0] if args else "tmp", "", directory=True)
        if name == "makeCommandLineArgs" and args:
            tokens = args[0].tokens if isinstance(args[0], Builder) else [jstr(a) for a in args[0]]
            return [jstr(args[1]) if len(args) > 1 else self.tool_name()] + inject_verbosity(tokens)
        if name == "extractFastaTarGzToTemp":
            # Funcotator's tests untar a reference before the run; the replay does the same.
            archive, destination = jstr(args[0]), jstr(args[1])
            import tarfile
            archive = absolute(archive)
            if archive not in TARBALLS:
                with tarfile.open(CHECKOUT / archive.removeprefix(f"{ROOT}/")) as members:
                    TARBALLS[archive] = [m.name for m in members if m.name.endswith(".fasta")][-1]
            fasta = TARBALLS[archive]
            self.run.copy.append((archive, destination, "untar"))
            return f"{destination}/{fasta}"
        if name in ("getSafeNonExistentFile", "getSafeNonExistentPath", "getSafeNonExistentGATKPath"):
            directory = self.run.temp("nonExistentFileHolder", "", directory=True)
            return f"{directory}/{jstr(args[0])}"
        if name == "getToolTestDataDir":
            return f"src/test/resources/{self.this.package.replace('.', '/')}/{self.tested_class_name()}/"
        if name == "getTestFile":
            return join_path(self.native("getToolTestDataDir", []), args[0])
        if name == "getTestFileGATKPath":
            return f"{self.native('getToolTestDataDir', [])}/{jstr(args[0])}"
        if name == "getTestedClassName":
            return self.tested_class_name()
        if name == "getTestedToolName":
            return self.tool_name()
        if name == "getClass":
            return ClassRef(self.this.name, self.this)
        return NOT_NATIVE

    def runner(self, name, args):
        """`runCommandLine` and its relatives: the invocation this harness exists to read."""
        if name in ("runCommandLine", "runCommandLineWithoutVerbosity") or name == "runToolInNewJVM":
            if name == "runToolInNewJVM":
                tool, tokens = jstr(args[0]), args[1]
            else:
                tokens = args[0]
                tool = jstr(args[1]) if len(args) > 1 else self.tool_name()
            tokens = tokens.tokens if isinstance(tokens, Builder) else [jstr(t) for t in tokens]
            if name == "runCommandLine":
                tokens = inject_verbosity(tokens)
            self.record(tool, tokens)
            return None
        if name == "instanceMain":
            tokens = [jstr(t) for t in args[0]]
            self.record(tokens[0], tokens[1:])
            return None
        raise Unresolved(f"runner {name}")

    def record(self, tool, tokens, fails=False):
        tokens = [absolute(jstr(t)) for t in tokens]
        for k, token in enumerate(tokens[1:], 1):
            # The replay mounts the checkout read-only: what a test writes beside its input goes to
            # the output directory.
            if tokens[k - 1] == "--output-prefix" and token.startswith(f"{ROOT}/"):
                tokens[k] = f"{OUT}/{token.rsplit('/', 1)[1]}"
        self.run.invocations.append({
            "tool": tool, "args": tokens,
            "touch": list(self.run.touch), "mkdir": list(self.run.mkdir),
            **({"copy": [list(c) for c in self.run.copy]} if self.run.copy else {}),
            **({"expect": "failure"} if fails or self.run.throwing else {}),
        })

    def member(self, target, name, args, arg_nodes, env):
        if isinstance(target, Poison):
            raise Unresolved(target.reason)
        if isinstance(target, Obj):
            if name == "instanceMain":
                tokens = [jstr(a) for a in (args[0].tokens if isinstance(args[0], Builder) else args[0])]
                self.record(target.info.name, tokens)
                return None
            if not args and (target.info.name, name) in target.fields and name not in target.info.methods:
                return target.fields[(target.info.name, name)]
            return Interpreter(ObjRun(self.run, target.fields), target.info).dispatch(name, args)
        if isinstance(target, Builder):
            return builder_method(target, name, args)
        if isinstance(target, Spec):
            if name == "executeTest":
                tester = args[1] if len(args) > 1 else None
                interpreter = Interpreter(self.run, tester.info) if isinstance(tester, ClassRef) and tester.info else self
                outputs = [self.run.temp(f"walktest.tmp_param.{i}", gatk_extension(target.extension)) for i in range(target.outputs)]
                interpreter.record_spec(target, outputs, target.fails)
                return None
            if name == "setOutputFileExtension":
                target.extension = jstr(args[0])
                return None
            if name.startswith("set"):
                return None
            if name == "getArgs":
                return target.args
            raise Unresolved(f"IntegrationTestSpec.{name}")
        if isinstance(target, (Lambda, MethodRef, Composed)) and name in ("andThen", "compose"):
            first, second = (target, args[0]) if name == "andThen" else (args[0], target)
            return Composed([first, second])
        if isinstance(target, list) and name == "collect" and args and isinstance(args[0], Joining):
            return args[0].separator.join(jstr(v) for v in target)
        if isinstance(target, list) and name == "collect" and args and isinstance(args[0], Entry):
            return {self.run_lambda(args[0].key, [item]): self.run_lambda(args[0].value, [item]) for item in list(target)}
        if isinstance(target, list) and name == "reduce" and len(args) == 2:
            value = args[0]
            for item in list(target):
                value = self.run_lambda(args[1], [value, item])
            return value
        if isinstance(target, (Lambda, MethodRef)) and name in ("runCommandLine", "runCommandLineWithoutVerbosity"):
            # A `CommandLineProgramTester` lambda: its one method names the tool it runs.
            return self.runner(name, [args[0], jstr(self.run_lambda(target, []))])
        if isinstance(target, (Lambda, MethodRef, Composed)):
            return self.run_lambda(target, args)
        if isinstance(target, ClassRef):
            return self.static(target, name, args)
        if isinstance(target, EnumValue):
            if name in ("name", "toString"):
                return target.name
            if name == "equals":
                return target == args[0]
            raise Unresolved(f"enum method {name}")
        if isinstance(target, StringBuilder):
            if name == "append":
                target.text += jstr(args[0])
                return target
            if name == "insert":
                target.text = target.text[:int(args[0])] + jstr(args[1]) + target.text[int(args[0]):]
                return target
            if name == "setLength":
                target.text = target.text[:int(args[0])]
                return None
            return string_method(target.text, name, args)
        if isinstance(target, str) and name == "createNewFile":
            self.run.touch.append(target)
            return True
        if isinstance(target, str) and name == "delete" and target in self.run.touch:
            # `createTempFile(...).delete()`: a name for an output the tool must create itself.
            self.run.touch.remove(target)
            return True
        if isinstance(target, str) and name == "exists" and target in self.run.touch + self.run.mkdir:
            return True
        if isinstance(target, str):
            return string_method(target, name, args)
        if isinstance(target, list) and args and isinstance(args[0], (Lambda, MethodRef)) and name in (
                "map", "mapToInt", "mapToObj", "mapToLong", "mapToDouble", "filter", "flatMap", "anyMatch", "allMatch", "noneMatch"):
            results = [self.run_lambda(args[0], [item]) for item in list(target)]
            if name == "filter":
                return [item for item, keep in zip(target, results) if truthy(keep)]
            if name == "flatMap":
                return [v for part in results for v in part]
            if name.endswith("Match"):
                return {"anyMatch": any, "allMatch": all, "noneMatch": lambda r: not any(r)}[name](truthy(r) for r in results)
            return results
        if isinstance(target, list) and name == "forEach" and isinstance(args[0], (Lambda, MethodRef)):
            for item in list(target):
                self.run_lambda(args[0], [item])
            return None
        if isinstance(target, list):
            return list_method(target, name, args)
        if isinstance(target, Optional):
            if name in ("isPresent", "isEmpty"):
                return target.present == (name == "isPresent")
            if name in ("get", "orElseThrow"):
                if not target.present:
                    raise Thrown("NoSuchElementException")
                return target.value
            if name == "orElse":
                return target.value if target.present else args[0]
            if name == "ifPresent":
                return self.run_lambda(args[0], [target.value]) if target.present else None
            if name == "map":
                return Optional(self.run_lambda(args[0], [target.value]), True) if target.present else target
        if isinstance(target, LazyValue) and name == "get":
            if not target.done:
                target.value, target.done = self.run_lambda(target.supplier, []), True
            return target.value
        if isinstance(target, MapBuilder) and name in ("put", "build", "putAll"):
            if name != "build":
                target.update(args[0] if name == "putAll" else {args[0]: args[1]})
                return target
            return dict(target)
        if isinstance(target, dict) and name in ("replaceAll", "forEach") and isinstance(args[0], (Lambda, MethodRef)):
            for key, value in list(target.items()):
                result = self.run_lambda(args[0], [key, value])
                if name == "replaceAll":
                    target[key] = result
            return None
        if isinstance(target, dict):
            return map_method(target, name, args)
        if isinstance(target, Entry) and name in ("getKey", "getValue", "getLeft", "getRight", "getName"):
            return target.key if name in ("getKey", "getLeft", "getName") else target.value
        if isinstance(target, (int, float)) and name in ("toString", "intValue", "doubleValue", "longValue"):
            return jstr(target) if name == "toString" else target
        raise Unresolved(f"method {name} of a {type(target).__name__}")

    def record_spec(self, spec, outputs, fails=False):
        tokens = escape_expressions(jformat(spec.args, outputs))
        self.record(self.tool_name(), inject_verbosity(tokens), fails)

    def static(self, target, name, args):
        cls = target.name
        if cls == "String" and name == "format":
            return jformat(jstr(args[0]), args[1:])
        if cls == "String" and name == "join":
            items = args[1] if len(args) == 2 and isinstance(args[1], list) else args[1:]
            return jstr(args[0]).join(jstr(v) for v in items)
        if cls == "String" and name == "valueOf" or cls in ("Integer", "Long", "Double", "Boolean") and name == "toString":
            return jstr(args[0])
        if cls in ("Integer", "Long") and name in ("parseInt", "parseLong", "valueOf"):
            return int(jstr(args[0]))
        if cls == "Double" and name in ("parseDouble", "valueOf"):
            return float(jstr(args[0]))
        if (cls, name) in (("Arrays", "asList"), ("List", "of"), ("ImmutableSet", "of"), ("Stream", "concat"), ("Lists", "newArrayList"), ("Set", "of"),
                           ("Collections", "singletonList"), ("Collections", "singleton"), ("ImmutableList", "of"),
                           ("Stream", "of"), ("Sets", "newHashSet")):
            if name == "concat":
                return list(args[0]) + list(args[1])
            return list(args[0]) if len(args) == 1 and isinstance(args[0], list) and cls in ("Arrays", "Lists", "Stream") else list(args)
        if (cls, name) in (("Collections", "emptyList"), ("Collections", "emptySet")):
            return []
        if cls == "Collections" and name.startswith("unmodifiable"):
            return args[0]
        if (cls, name) in (("ImmutableMap", "of"), ("Map", "of"), ("Collections", "singletonMap")):
            return dict(zip(args[::2], args[1::2]))
        if (cls, name) in (("Collections", "emptyMap"), ("ImmutableMap", "of")):
            return {}
        if (cls, name) == ("ListUtils", "union"):
            return list(args[0]) + list(args[1])
        if (cls, name) == ("Arrays", "stream"):
            return list(args[0][slice(*map(int, args[1:]))]) if len(args) > 1 else list(args[0])
        if (cls, name) == ("IntStream", "range"):
            return list(range(int(args[0]), int(args[1])))
        if (cls, name) == ("IntStream", "rangeClosed"):
            return list(range(int(args[0]), int(args[1]) + 1))
        if (cls, name) in (("Paths", "get"), ("Path", "of"), ("IOUtils", "getPath")):
            path = normalized(jstr(args[0]))
            for part in args[1:]:
                path = join_path(path, part)
            return path
        if cls == "IOUtils" and name in ("createTempFile", "createTempPath"):
            return self.run.temp(args[0], gatk_extension(args[1]))
        if (cls, name) in (("Files", "createDirectories"), ("Files", "createDirectory")):
            self.run.mkdir.append(jstr(args[0]))
            return args[0]
        if (cls, name) in (("Files", "copy"), ("FileUtils", "copyFile"), ("FileUtils", "copyDirectory"), ("IOUtils", "copyFile")):
            # A test that copies an input beside its output before running the tool.
            source, target = (jstr(a) for a in args[:2])
            if not source.startswith((ROOT, "src/")) or not target.startswith(OUT):
                raise Unresolved(f"{cls}.{name} outside the checkout or the output directory")
            self.run.copy.append((RELATIVE_RESOURCE.sub(lambda m: f"{ROOT}/src/{m.group(1)}/resources/", source), target))
            return args[1]
        if (cls, name) in (("Pair", "of"), ("ImmutablePair", "of"), ("Tuple2", "apply")):
            return Entry(args[0], args[1])
        if (cls, name) == ("Collectors", "joining"):
            return Joining(jstr(args[0]) if args else "")
        if (cls, name) == ("Collectors", "toMap") and len(args) == 2:
            return Entry(*args)
        if cls == "Collectors" and not any(isinstance(arg, (Lambda, MethodRef, Composed)) for arg in args):
            return None  # `.collect(Collectors.toList())`: a stream here is already a list
        if cls == "Optional" and name in ("of", "ofNullable", "empty"):
            return Optional(args[0] if args else None, bool(args) and args[0] is not None)
        if (cls, name) == ("Main", "instanceMain"):
            tokens = [jstr(a) for a in (args[0].tokens if isinstance(args[0], Builder) else args[0])]
            self.record(tokens[0], tokens[1:])
            return None
        if (cls, name) == ("Function", "identity"):
            return Composed()
        if (cls, name) == ("Lists", "cartesianProduct"):
            import itertools
            return [list(row) for row in itertools.product(*(args[0] if len(args) == 1 else args))]
        if name == "getPackage" and target.info is not None:
            return Entry(target.info.package, None)
        if (cls, name) == ("ImmutableMap", "builder"):
            return MapBuilder()
        if cls in ("IOUtils", "Files") and name in ("createTempDir", "createTempDirectory"):
            return self.run.temp(args[0] if args else "tmp", "", directory=True)
        if cls == "File" and name in ("createTempFile",):
            return self.run.temp(args[0], args[1])
        if cls in ("ArrayUtils", "ObjectArrays") and name in ("addAll", "concat"):
            return [v for part in args if isinstance(part, list) for v in part]
        if name == "values" and target.info is not None and target.info.enum_constants:
            return [EnumValue(c) for c in target.info.enum_constants]
        if cls == "Assert" or name in ("assertThrows", "expectThrows"):
            for arg in args:
                if isinstance(arg, Lambda):
                    self.run.throwing += name in ("assertThrows", "expectThrows")
                    try:
                        self.run_lambda(arg)
                    finally:
                        self.run.throwing -= name in ("assertThrows", "expectThrows")
            return None
        if cls == "ArgumentsBuilder" and name == "create":
            return Builder()
        if cls == "System" and name == "getProperty":
            if jstr(args[0]) == "user.dir":
                return ROOT
            if len(args) > 1:
                return args[1]
            raise Unresolved(f"system property {jstr(args[0])}")
        if cls == "StringUtils" and name == "join":
            return jstr(args[1] if len(args) > 1 else " ").join(jstr(v) for v in args[0])
        if cls == "Utils" and name == "escapeExpressions":
            return escape_expressions(jstr(args[0]))
        if name == "getSimpleName":
            return cls
        if name == "getName" and target.info is not None:
            return f"{target.info.package}.{cls}"
        if cls in ("CommandLineProgramTest", "GATKBaseTest", "BaseTest") or (target.info and name in target.info.methods):
            native = self.native(name, args)
            if native is not NOT_NATIVE:
                return native
            if target.info is not None:
                for method in sorted(target.info.methods.get(name, []), key=lambda m: not fits(m, args)):
                    params = method.child_by_field_name("parameters")
                    if len([p for p in kids(params) if p.type == "formal_parameter"]) == len(args) and method not in self.run.stack:
                        return Interpreter(self.run, target.info).call(method, args, target.info)
        raise Unresolved(f"{cls}.{name}")


NOT_NATIVE = object()
COLLECTION_TYPE = re.compile(r"^(final\s+)?(java\.util\.)?(List|Collection|Set|Iterable|ArrayList)\b")


def fits(method, args):
    """Whether each argument is a list exactly where the overload takes a collection: the one
    thing an untyped evaluation can tell `f(File)` and `f(List<File>)` apart by."""
    params = [p for p in kids(method.child_by_field_name("parameters")) if p.type == "formal_parameter"]
    return all(bool(COLLECTION_TYPE.match(p.child_by_field_name("type").text.decode())) == isinstance(a, list)
               for p, a in zip(params, args))
# What evaluating a statement can raise short of a thrown exception: the statement is then poisoned,
# and the test unextracted only when the statement runs the tool.
EVALUATION_ERRORS = (Unresolved, ArithmeticError, LookupError, TypeError, ValueError, AttributeError)
FRAMEWORK = {"BaseTest", "GATKBaseTest", "CommandLineProgramTest", "CommandLineProgramTester"}
RUNNERS = {"runCommandLine", "runCommandLineWithoutVerbosity", "instanceMain", "runToolInNewJVM", "executeTest"}
LAZY = set()


def inject_verbosity(tokens):
    """`CommandLineProgramTester.injectDefaultVerbosity`."""
    if any(t.lower() in ("--verbosity", "-verbosity") for t in tokens):
        return tokens
    return tokens + ["--verbosity", "ERROR"]


def truthy(value):
    if isinstance(value, Poison):
        raise Unresolved(value.reason)
    if not isinstance(value, bool):
        raise Unresolved(f"condition on a {type(value).__name__}")
    return value


def walk(node):
    yield node
    for child in node.children:
        yield from walk(child)


def own(node):
    """A statement and what is in it, but for the bodies of its lambdas and classes."""
    yield node
    for child in node.children:
        if child.type not in ("lambda_expression", "class_body"):
            yield from own(child)


def called(node):
    """The names of the methods a piece of source calls."""
    return {call.child_by_field_name("name").text.decode() for call in walk(node) if call.type == "method_invocation"}


def builder_method(builder, name, args):
    flags = {"addInput": "input", "addOutput": "output", "addReference": "reference", "addVCF": "variant",
             "addInterval": "intervals", "addIntervals": "intervals", "addMask": "exclude-intervals"}
    if name in flags:
        return builder.add(flags[name], args[0])
    if name == "add":
        return builder.add(args[0], args[1])
    if name == "addRaw":
        return builder.raw(args[0])
    if name == "addFlag":
        return builder.raw("--" + jstr(args[0]))
    if name == "addBooleanArgument":
        return builder.add(args[0], args[1])
    if name == "addArgument":
        return builder.add(args[0], args[1])
    if name in ("getArgsList", "getArgsArray"):
        return list(builder.tokens)
    if name in ("getString", "toString"):
        return " ".join(builder.tokens)
    if name == "concat":
        builder.tokens += args[0].tokens
        return builder
    if name == "copy":
        return Builder(builder.tokens)
    raise Unresolved(f"ArgumentsBuilder.{name}")


def string_method(text, name, args):
    simple = {
        "toString": lambda: text, "trim": lambda: text.strip(), "getAbsolutePath": lambda: absolute(text),
        "getPath": lambda: text, "toPath": lambda: text, "toFile": lambda: text, "toAbsolutePath": lambda: absolute(text),
        "getCanonicalPath": lambda: absolute(text), "getAbsoluteFile": lambda: absolute(text),
        "getURIString": lambda: text, "getRawInputString": lambda: text, "toUri": lambda: absolute(text),
        "toURI": lambda: absolute(text), "getName": lambda: text.rstrip("/").rsplit("/", 1)[-1],
        "getFileName": lambda: text.rstrip("/").rsplit("/", 1)[-1], "isEmpty": lambda: text == "",
        "getParent": lambda: text.rstrip("/").rsplit("/", 1)[0], "getParentFile": lambda: text.rstrip("/").rsplit("/", 1)[0],
        "toLowerCase": lambda: text.lower(), "toUpperCase": lambda: text.upper(), "length": lambda: len(text),
        "intern": lambda: text, "delete": lambda: True, "deleteOnExit": lambda: None, "mkdirs": lambda: True,
        "mkdir": lambda: True, "normalize": lambda: normalized(text), "toRealPath": lambda: absolute(text),
    }
    if name in simple and not args:
        return simple[name]()
    if name == "exists" and not args:
        # Before the run only the checkout's files exist; the outputs a test made are touched.
        return text.startswith(ROOT) and (CHECKOUT / text.removeprefix(f"{ROOT}/")).exists()
    if name in ("resolve", "resolveSibling"):
        base = text if name == "resolve" else text.rstrip("/").rsplit("/", 1)[0]
        return join_path(base, args[0])
    if name == "concat":
        return text + jstr(args[0])
    if name == "replace":
        return text.replace(jstr(args[0]), jstr(args[1]))
    if name == "replaceAll":
        return re.sub(jstr(args[0]), jstr(args[1]).replace("$", "\\"), text)
    if name in ("equals", "contentEquals"):
        return text == (args[0] if isinstance(args[0], str) else None)
    if name == "equalsIgnoreCase":
        return isinstance(args[0], str) and text.lower() == args[0].lower()
    if name in ("startsWith", "endsWith", "contains"):
        return {"startsWith": text.startswith, "endsWith": text.endswith, "contains": text.__contains__}[name](jstr(args[0]))
    if name == "split":
        return [p for p in re.split(jstr(args[0]), text)]
    if name == "substring":
        return text[int(args[0]): int(args[1]) if len(args) > 1 else None]
    if name == "formatted":
        return jformat(text, args)
    raise Unresolved(f"String.{name}")


def map_method(items, name, args):
    """`Map`, whose iteration order here is the insertion order of a `LinkedHashMap`."""
    if name in ("put", "replace"):
        previous = items.get(args[0])
        if name == "put" or args[0] in items:
            items[args[0]] = args[1]
        return previous
    if name in ("get", "getOrDefault"):
        return items.get(args[0], args[1] if len(args) > 1 else None)
    if name == "containsKey":
        return args[0] in items
    if name == "keySet":
        return list(items)
    if name == "values":
        return list(items.values())
    if name == "entrySet":
        return [Entry(k, v) for k, v in items.items()]
    if name == "size":
        return len(items)
    if name == "isEmpty":
        return not items
    if name == "putAll":
        items.update(args[0])
        return None
    raise Unresolved(f"Map.{name}")


def list_method(items, name, args):
    if name in ("add", "addAll") and len(args) == 1:
        if name == "addAll":
            items.extend(args[0].tokens if isinstance(args[0], Builder) else args[0])
        else:
            items.append(args[0])
        return True
    if name == "add" and len(args) == 2:
        items.insert(int(args[0]), args[1])
        return None
    if name in ("toArray", "iterator", "stream", "toList", "collect", "clone", "asList", "boxed"):
        return list(items)
    if name == "size":
        return len(items)
    if name == "get":
        return items[int(args[0])]
    if name == "isEmpty":
        return not items
    if name == "contains":
        return any(jstr(v) == jstr(args[0]) for v in items)
    if name == "toString":
        return jstr(items)
    if name == "subList":
        return items[int(args[0]):int(args[1])]
    raise Unresolved(f"List.{name}")


# ---------------------------------------------------------------------------------------------
# Extraction.


def element_strings(node):
    if node is None:
        return []
    if node.type == "string_literal":
        return [java_string(node)]
    return [java_string(n) for n in walk(node) if n.type == "string_literal"]


def test_methods(sources, info):
    """(owner, method, @Test values) of every TestNG test the class runs, inherited ones included."""
    seen, found = set(), []
    class_test = None
    for owner in sources.chain(info):
        if class_test is None and "Test" in owner.annotations:
            class_test = owner.annotations["Test"]
        # TestNG looks for a class's own @Test on the class that declares the method and those above it.
        whole = any("Test" in c.annotations for c in sources.chain(owner))
        for name, methods in owner.methods.items():
            for method in methods:
                key = (name, len(kids(method.child_by_field_name("parameters"))))
                if key in seen:
                    continue
                seen.add(key)
                marks = annotations(method)
                if "Test" in marks:
                    found.append((owner, method, marks["Test"]))
                elif whole and has_modifier(method, "public") and not has_modifier(method, "static") \
                        and not any(m.startswith(("Before", "After", "DataProvider")) for m in marks) \
                        and method.child_by_field_name("type").type == "void_type":
                    found.append((owner, method, {}))
    return found, class_test or {}


def provider_rows(sources, info, test, values, interpreter):
    """The rows a `@DataProvider` returns, or [None] for a test that takes none."""
    if "dataProvider" not in values:
        return [None]
    provider = element_strings(values["dataProvider"])[0]
    owner_info = info
    if "dataProviderClass" in values:
        name = values["dataProviderClass"].text.decode().removesuffix(".class").split(".")[-1]
        owner_info = sources.classes.get(name)
        if owner_info is None:
            raise Unresolved(f"data provider class {name} is outside the sources")
    for owner in sources.chain(owner_info):
        for methods in owner.methods.values():
            for method in methods:
                marks = annotations(method)
                if "DataProvider" not in marks:
                    continue
                named = element_strings(marks["DataProvider"].get("name"))
                if (named[0] if named else method.child_by_field_name("name").text.decode()) == provider:
                    rows = Interpreter(interpreter.run, owner_info).call(method, [], owner)
                    if isinstance(rows, Poison):
                        raise Unresolved(rows.reason)
                    return [row if isinstance(row, list) else [row] for row in rows]
    raise Unresolved(f"data provider {provider} not found")


def setup_methods(sources, info):
    """`@BeforeClass`/`@BeforeMethod`/... methods, superclasses first."""
    found = []
    for owner in reversed(sources.chain(info)):
        for methods in owner.methods.values():
            for method in methods:
                if any(m in annotations(method) for m in ("BeforeClass", "BeforeMethod", "BeforeTest", "BeforeSuite")):
                    found.append((owner, method))
    return found


def extract_class(sources, info, relative):
    invocations, unextracted = [], []
    tests, class_test = test_methods(sources, info)
    for owner, method, values in tests:
        name = method.child_by_field_name("name").text.decode()
        base = f"{info.name}#{name}"
        if not info.name.endswith("IntegrationTest") and not called(method) & sources.runners(info):
            continue  # one of a unit test's class that runs no tool
        merged = {**class_test, **values}
        groups = set(element_strings(merged.get("groups")))
        leans_on = [f"{info.name}#{m}" for m in element_strings(merged.get("dependsOnMethods"))]
        enabled = merged.get("enabled")
        if enabled is not None and enabled.type != "true" and enabled.type != "false":
            # `enabled = SOME_CONSTANT`, a switch the class sets for itself.
            try:
                enabled = Interpreter(Run(base, sources), info).eval(enabled, {"scopes": []})
            except (Unresolved, Thrown, ArithmeticError, LookupError, TypeError, ValueError, AttributeError):
                pass
        if enabled is False or getattr(enabled, "type", None) == "false":
            unextracted.append({"id": base, "reason": "disabled (enabled = false)"})
            continue
        if groups & CLOUD_GROUPS:
            unextracted.append({"id": base, "reason": f"reads a bucket (groups {sorted(groups & CLOUD_GROUPS)})"})
            continue
        try:
            _, rows = prepared(sources, info, method, merged, base)
        except (Return, Thrown, Lost, *EVALUATION_ERRORS, RecursionError) as error:
            unextracted.append({"id": base, "reason": f"data provider: {error}"})
            continue
        for index, row in enumerate(rows):
            test_id = base if row is None else f"{base}[{index}]"
            lost = None
            try:
                # The set-up and the provider again, in the test's own run: the files they make and
                # the fields they set are the ones it reads.
                interpreter, rows = prepared(sources, info, method, merged, test_id)
                run = interpreter.run
                interpreter.call(method, rows[index] or [], owner)
            except Thrown:
                pass
            except (Lost, *EVALUATION_ERRORS, RecursionError) as error:
                lost = str(error) or type(error).__name__
            unreached = None if lost else run.unreached()
            if unreached is not None:
                lost = "not reached: " + " ".join(unreached.text.decode().split())[:120]
            if "expectedExceptions" in merged and run.invocations and not lost:
                # The annotation says the test throws, which is its last command's doing unless the
                # same tool refuses before it: Java then never reaches the rest of a loop.
                last = run.invocations[-1]
                for earlier in run.invocations[:-1]:
                    if earlier["tool"] == last["tool"]:
                        earlier.setdefault("expect", "either")
                last["expect"] = "failure"
            single = len(run.invocations) + bool(lost) == 1
            for k, invocation in enumerate(run.invocations):
                if leans_on:
                    invocation["after"] = leans_on
                invocations.append({"id": test_id if single else f"{test_id}.{k}", "source": relative, **invocation})
            if lost:
                unextracted.append({"id": test_id if single else f"{test_id}.{len(run.invocations)}", "reason": lost})
    return invocations, unextracted


def prepared(sources, info, method, values, test_id):
    """A run in which the class is set up and its provider asked, as TestNG does before each test."""
    interpreter = Interpreter(Run(test_id, sources), info)
    for owner, setup in setup_methods(sources, info):
        try:
            interpreter.call(setup, [], owner)
        except (Unresolved, Thrown):
            pass
    return interpreter, provider_rows(sources, info, method, values, interpreter)


def evaluator_check():
    """Nothing a test runs may go missing: what the evaluator cannot follow is unread, not cut."""
    assert RANDOM.sub("", "sample-131234567890123456789.tsv") == "sample-.tsv", "part of a long number is left to collide"
    kept = in_paths(lambda path: RANDOM.sub("1", path), f"1.0790144389894030E+00 {OUT}/a123456789012345.vcf")
    assert kept == f"1.0790144389894030E+00 {OUT}/a1.vcf", kept
    assert without_paths(kept) != without_paths(kept.replace("0790144389894030", "1")), "a cut decimal passes"
    with tempfile.TemporaryDirectory() as tmp:
        (Path(tmp) / "SortSamIntegrationTest.java").write_text("""
            class SortSamIntegrationTest extends CommandLineProgramTest {
                void run(List<String> in) {
                    ArgumentsBuilder a = new ArgumentsBuilder(); in.forEach(a::addInput); runCommandLine(a);
                }
                String early() { if (unknown()) { return "x"; } return "y"; }
                void late() { if (unknown()) { return; } throw new IllegalStateException(); }
                @Test void read() { run(Arrays.asList("a", "b")); }
                @Test void empty() { new ArrayList<String>().forEach(x -> runCommandLine(x)); }
                @Test void after() { late(); run(Arrays.asList("c")); }
                @Test void cut() { ArgumentsBuilder a = new ArgumentsBuilder(); unknown().forEach(a::addInput); runCommandLine(a); }
                @Test void either() { run(Arrays.asList(early())); }
                @Test void hidden() { unknown(x -> { runCommandLine(x); }); }
                void ratio(float of) { run(Arrays.asList("" + 7 / of)); }
                @Test void divided() { ratio(10); }
                @Test void skips() {
                    for (String s : Arrays.asList("a", "b", "c")) { if (s.equals("a")) { continue; } runCommandLine(Arrays.asList(s)); }
                }
                @Test(expectedExceptions = IllegalStateException.class) void throwing() { run(Arrays.asList("a")); run(Arrays.asList("b")); }
                @Test void ends() { throw new IllegalStateException(); run(Arrays.asList("d")); }
            }""")
        sources = Sources([tmp])
        read, unread = extract_class(sources, sources.classes["SortSamIntegrationTest"], "")
    inputs = {i["id"].split("#")[1]: [a for a in i["args"] if a in ("a", "b", "c", "0", "0.7")] for i in read}
    assert inputs == {"read": ["a", "b"], "after": ["c"], "divided": ["0.7"], "skips.0": ["b"], "skips.1": ["c"],
                      "throwing.0": ["a"], "throwing.1": ["b"]}, inputs
    assert [i.get("expect") for i in read if "throwing" in i["id"]] == ["either", "failure"], read
    assert [u["id"].split("#")[1] for u in unread] == ["cut", "either", "hidden", "ends"], unread


def extract(options):
    global CHECKOUT
    evaluator_check()
    gatk = CHECKOUT = Path(options.gatk).resolve()
    roots = [gatk / "src" / "main" / "java", gatk / "src" / "test" / "java", gatk / "src" / "testUtils" / "java"]
    sources = Sources([r for r in roots if r.is_dir()] + [Path(c) for c in options.constants])
    invocations, unextracted = [], []
    recorded = json.loads(RECORDED.read_text())["tests"] if RECORDED.is_file() else {}
    files, ported = sorted((gatk / "src" / "test" / "java").rglob("*Test.java")), ported_tools()
    for path in files:
        info = sources.classes.get(path.stem)
        if info is None or info.abstract or info.path != path:
            continue
        source = path.relative_to(gatk).as_posix()
        found, missed = extract_class(sources, info, source)
        if not path.stem.endswith("IntegrationTest"):
            # A unit test runs mostly walkers of its own.
            found = [i for i in found if i["tool"] in ported]
        here = {test: commands for test, commands in recorded.items() if test.startswith(f"{info.name}#")}
        methods = {test.split("[")[0] for test in here}
        invocations += [i for i in found if re.match(r"[^#]+#\w+", i["id"]).group() not in methods]
        unextracted += [m for m in missed if re.match(r"[^#]+#\w+", m["id"]).group() not in methods]
        for test, commands in here.items():
            for k, command in enumerate(commands):
                invocations.append({"id": test if len(commands) == 1 else f"{test}.{k}", "source": source, **command})
    made = {}
    for one in invocations:
        made.setdefault(test_of(one["id"]), set()).update(OUTPUT_PATH.findall(" ".join(one["args"])))
    for one in invocations:
        # What the test it depends on left in a directory the two share. TestNG's order alone is no reason.
        left = [p for p in OUTPUT_PATH.findall(" ".join(one["args"]))
                if any(p.startswith(f"{d}/") for test in one.get("after", []) for d in made.get(test, []))]
        if left:
            one["reads"] = left
            one["why"] = "it reads what the test it depends on (`after`) left in a directory the two share"
        else:
            one.pop("after", None)
        args = one["args"]
        if one["tool"] == "IndexFeatureFile" and args[0] == "-I" and args[1].startswith(f"{ROOT}/") and "-O" not in args:
            # The index goes beside the input, in a checkout the replay cannot write: this one reads a copy.
            beside = f"{OUT}/{posixpath.basename(args[1])}"
            one["args"], one["copy"] = ["-I", beside, *args[2:]], [*one.get("copy", []), [args[1], beside]]
        if "FULL_ALIGNMENT" in one["args"]:
            one["image"] = "gomp"
            one["why"] = "the program GATK runs here needs libgomp.so.1, which the oracle's image lacks"
        elif NEEDS_AVX & set(one["args"]):
            # Its logarithms are the C library's: the published image is the one whose numbers GATK's users get.
            one["image"] = "broad"
            one["why"] = "the library GATK loads here needs libgomp.so.1, which the oracle's image lacks"
        elif one["tool"] == "NVScoreVariants" and "expect" not in one:
            # Its port needs no python; its reference does, and its array is made to stop there.
            one["image"] = "broad"
            one["why"] = "the model runs in GATK's Python environment, which the oracle's image lacks"
    head = sha_of(gatk)
    payload = {
        "$comment": "Generated by tools/coverage/test_resources.py extract from the pinned GATK sources; do not edit.",
        "source": {"repository": "broadinstitute/gatk", "tag": options.tag, "sha": head, "classes": len(files)},
        "invocations": invocations,
        "unextracted": unextracted,
    }
    DATA.mkdir(exist_ok=True)
    INVOCATIONS.write_text(json.dumps(payload, indent=1) + "\n")
    tools = {i["tool"] for i in invocations}
    print(f"classes={len(files)} invocations={len(invocations)} tools={len(tools)} unextracted={len(unextracted)}")
    return 0


def in_paths(plain, text):
    """Only in a path: a long decimal of the data is no temporary name."""
    return re.sub(rf"{OUT}/[^\s,;:=]+", lambda m: plain(m.group()), absolute(text))


def without_paths(text):
    """The text with the numbers of temporary paths, and the checkout's place, taken out."""
    text = re.sub(rf"{OUT}/[^\s,;:=]+", lambda m: re.sub(r"\d+", "#", m.group()), text)
    return text.replace(f"{ROOT}/src/", "src/")


def recorded_commands(test, files, resources=None):
    """A recorded test's commands as invocations. What the test itself put at the paths they name is
    made, or copied from inputs/, before they run; what its earlier commands put there, `reads`,
    comes from running those. A file that is one of the checkout's, `resources`, is copied from there."""
    numbers, standing, commands = {}, {}, []

    def plain(text):
        return absolute(RANDOM.sub(lambda m: str(numbers.setdefault(m.group(), len(numbers) + 1)), text))

    def kept(digest, path):
        content = (files / digest).read_bytes()
        same = (resources or {}).get(sha := hashlib.sha1(content).hexdigest())
        if same:
            return [f"{ROOT}/{same}"]
        for packed in (resources or {}).values():
            # One the test inflated under its own name.
            if posixpath.basename(packed) == f"{posixpath.basename(path)}.gz" and hashlib.sha1(gzip.decompress((CHECKOUT / packed).read_bytes())).hexdigest() == sha:
                return [f"{ROOT}/{packed}", "gunzip"]
        if b"\0" not in content:
            recorded = content.decode("latin-1")
            text = in_paths(plain, recorded)
            if without_paths(text) != without_paths(recorded):
                sys.exit(f"{test['test']}: {digest} would be kept with more than its paths changed")
            content = text.encode("latin-1")
            # A map of outputs names files in a directory that the test made and no argument names.
            for folder in re.findall(rf"({OUT}/[^\s,;:=]+)/[^/\s,;:=]+", text):
                standing.setdefault(folder, "dir")
        name = hashlib.sha1(content).hexdigest()
        INPUTS.mkdir(exist_ok=True)
        (INPUTS / name).write_bytes(content)
        return [f"{INPUTS_MOUNT}/{name}"]

    for step in test["steps"]:
        args = [plain(a) for a in step["args"][1:]]  # first: numbered in the command's order, not the names'
        found = {plain(path): kind for path, kind in step["files"].items()}
        reads = [path for path, kind in found.items() if kind == "step"]
        for path, kind in list(found.items()):
            # A directory first seen with an earlier command's files in it is that command's too, and
            # so is an empty file among them.
            theirs = {"dir": path, "empty": posixpath.dirname(path)}.get(kind, OUT)
            if kind != "step" and path not in standing and (theirs == OUT or not any(r.startswith(f"{theirs}/") for r in reads)):
                standing[path] = kind if kind in ("dir", "empty") else kept(kind, path)
        copy = [[kind[0], path, *kind[1:]] for path, kind in standing.items() if kind not in ("dir", "empty")]
        commands.append({
            "tool": step["args"][0], "args": args,
            "touch": [path for path, kind in standing.items() if kind == "empty"],
            "mkdir": [path for path, kind in standing.items() if kind == "dir"],
            **({"copy": copy} if copy else {}),
            **({"reads": reads} if reads else {}),
            # A test that passes though its command threw expected it to.
            **({"expect": "failure"} if test["passed"] and "threw" in step else {}),
        })
    return commands


def record(options):
    """Keep what `Record.java` wrote down, with the random parts of temporary names numbered."""
    global CHECKOUT
    tests, resources, CHECKOUT = {}, {}, Path(options.gatk)
    tracked = subprocess.run(["git", "-C", options.gatk, "ls-files", "src/test/resources"], capture_output=True, text=True, check=True).stdout
    for path in sorted(tracked.splitlines(), reverse=True):  # of several alike, the first
        if (CHECKOUT / path).is_file() and (CHECKOUT / path).stat().st_size:
            resources[hashlib.sha1((CHECKOUT / path).read_bytes()).hexdigest()] = path
    for recording in map(Path, options.recordings):
        for line in (recording / "tests.jsonl").read_text().splitlines():
            test = json.loads(line)
            commands = recorded_commands(test, recording / "files", resources)
            if commands:
                tests[test["test"]] = commands
            if not test["passed"]:
                print(f"{test['test']} failed there, after {len(commands)} commands: {test.get('threw', '')[:200]}")
    RECORDED.write_text(json.dumps({
        "$comment": "Generated by tools/coverage/test_resources.py record; do not edit.", "tests": dict(sorted(tests.items())),
    }, indent=1) + "\n")
    used = {source.rsplit("/", 1)[1] for commands in tests.values() for c in commands for source, *_ in c.get("copy", [])
            if source.startswith(f"{INPUTS_MOUNT}/")}
    for stale in {f.name for f in INPUTS.glob("*")} - used:
        (INPUTS / stale).unlink()
    print(f"tests={len(tests)} commands={sum(map(len, tests.values()))} inputs={len(used)}")
    return 0


def sha_of(checkout):
    head = (checkout / ".git" / "HEAD").read_text().strip() if (checkout / ".git" / "HEAD").is_file() else ""
    if head.startswith("ref: "):
        ref = checkout / ".git" / head[5:]
        return ref.read_text().strip() if ref.is_file() else head
    return head


# ---------------------------------------------------------------------------------------------
# Replay.


def ported_tools():
    """The tools whose port lives here: the ones a gatk-rs conformance suite names."""
    manifest = json.loads(MANIFEST.read_text())
    return {tool for suite in manifest["suites"] for tool in suite.get("tools", [])}


def inapplicable(missed):
    """Why an unextracted test makes no invocation a port could be given, or None."""
    if missed["reason"].startswith(("disabled (", "reads a bucket (")):
        return missed["reason"]
    listed = json.loads(INAPPLICABLE.read_text())["tests"] if INAPPLICABLE.is_file() else {}
    return listed.get(missed["id"])


def exclusions():
    return json.loads(EXCLUSIONS.read_text()).get("invocations", {}) if EXCLUSIONS.is_file() else {}


def setup_command(invocation):
    """What the test does before its command. Failing, it leaves both sides nothing to read, and
    two refusals of a missing file are no match: 125 is what `run_array.container_ran` stops on."""
    # A file of arguments may name its files from the checkout, where the test runs.
    words = [f"ln -sfn {ROOT}/src /work/src"] + [f"mkdir -p {shlex.quote(d)}" for d in invocation["mkdir"]] + [f"touch {shlex.quote(f)}" for f in invocation["touch"]]
    how = {"untar": "tar xzf {} -C {}", "gunzip": "gzip -dc {} > {}"}
    words += [how.get("".join(step[2:]), "cp -r {} {}").format(*map(shlex.quote, step))
              for step in invocation.get("copy", [])]
    return f"({' && '.join(words)}) || exit 125; "


OUTPUT_PATH = re.compile(rf"{OUT}/[^\s,:;]+")


# The implementations a command names that load only where libgomp is: see `run_array.NAMED_IMAGES`.
NEEDS_AVX = {"AVX_LOGLESS_CACHING", "AVX_LOGLESS_CACHING_OMP", "AVX_ENABLED"}


def test_of(name):
    """The test an invocation is of: a test of several commands numbers them after a dot."""
    test, _, index = name.rpartition(".")
    return test if index.isdigit() and test else name


def earlier_steps(invocation, steps):
    """The earlier commands of the same test whose outputs this one reads, in order, and before
    them those of the tests it comes `after`.

    A test that runs several tools (Mutect2, then FilterMutectCalls, then Concordance) feeds each
    one the last one's output; replayed alone, a later step would read the empty file the
    extraction touched in its place.
    """
    test, _, index = invocation["id"].rpartition(".")
    before = [s for t in invocation.get("after", []) for s in steps.get(t, [])]
    if index.isdigit() and test:
        before += [s for s in steps.get(test, []) if int(s["id"].rpartition(".")[2]) < int(index)]
    reads = set(invocation.get("reads", []))
    needed, wanted = [], set(OUTPUT_PATH.findall(" ".join(invocation["args"]))) | reads
    for step in reversed(before):
        named = set(OUTPUT_PATH.findall(" ".join(step["args"])))
        # A recorded command says what it reads, which may lie under or beside a path an earlier one names.
        if wanted & named or any(p.startswith((f"{n}/", f"{n}.")) for p in reads for n in named):
            needed.insert(0, step)
            reads |= set(step.get("reads", []))
            wanted |= named | reads
    return needed


# The exit of a replay one of whose earlier steps failed, though the test expects it to work.
STEP_FAILED = 97


# On leaving the container, whatever way: the files that were there before this step, copied or
# written by an earlier one, and that it left as they were are taken out of its answer. `sha1sum -c`
# names each one unchanged `<path>: OK`; one that is gone is said, so that a deletion still differs.
LEFT_ALONE = ("find /work/out -type f ! -name __tiledb_workspace.tdb -exec sha1sum {} + > /work/tmp/earlier; "
              "trap 'cut -c43- /work/tmp/earlier | while read -r f; do [ -e \"$f\" ] || { mkdir -p \"${f%/*}\"; echo > \"$f.deleted\"; }; done; "
              "sha1sum -c /work/tmp/earlier 2>/dev/null | sed -n \"s/: OK$//p\" | tr \"\\n\" \"\\0\" | xargs -0 -r rm -f' EXIT; ")


def chained(steps, program, copied=False):
    """Run the earlier steps first, each side with its own program, quietly unless one fails.

    What a step wrote is compared where that step is itself replayed, and not again under each tool
    that comes after it: Concordance's answer is Concordance's files, not the dataset Mutect2 left
    beside them. A file a later step changes, on one side or on both, is that step's. The same goes for
    an input the test `copied` there.
    """
    if not steps and not copied:
        return ""
    ported, excluded = ported_tools(), exclusions()
    compared_there = all(s["tool"] in ported and s["id"] not in excluded for s in steps)
    return "".join(
        f"{program} {s['tool']} {' '.join(run_array.as_cli([], s['args']))} >/dev/null 2>/work/tmp/step"
        + ("; " if s.get("expect") == "failure" else f" || {{ cat /work/tmp/step >&2; exit {STEP_FAILED}; }}; ")
        for s in steps) + (LEFT_ALONE if compared_there else "")


# `Collections.shuffle(list)` draws from one generator the JVM makes without a seed. This agent gives
# that generator the port's seed before GATK starts; no class of GATK's changes.
SEEDED_SHUFFLE = """import java.util.*;
public class SeededShuffle {
    public static void premain(String args) throws Exception {
        var generator = Collections.class.getDeclaredField("r");
        generator.setAccessible(true);
        generator.set(null, new Random(47382911L));
    }
}
"""
WITH_SEEDED_SHUFFLE = (
    f"(mkdir -p /work/tmp/agent && cd /work/tmp/agent && printf %s {shlex.quote(SEEDED_SHUFFLE)} > SeededShuffle.java && "
    "javac SeededShuffle.java && echo 'Premain-Class: SeededShuffle' > manifest && "
    "jar cfm agent.jar manifest SeededShuffle.class) || exit 125; ")


def named_by_limits(key, invocation):
    """What the limits say under `key` of this test, each limit that names it."""
    return [limit[key] for limit in json.loads(LIMITS.read_text())["limits"]
            if invocation["id"] in limit.get(key, {}).get("tests", [])]


def held_still(invocation):
    """The shell that fixes, for GATK's side alone, what `limits.json` proves unstable in this test:
    a limit's `held_still` names its `tests` and the `java_options` or the `seeded_shuffle` that do it.

    Nothing of the answer is set aside: every byte GATK then writes is compared with the port's.
    """
    named = named_by_limits("held_still", invocation)
    if not named or not run_array.note("reference-held-still"):
        return ""
    options = [held["java_options"] for held in named if "java_options" in held]
    seeded = any(held.get("seeded_shuffle") for held in named)
    options += ["-javaagent:/work/tmp/agent/agent.jar"] * seeded
    return WITH_SEEDED_SHUFFLE * seeded + f"export JAVA_TOOL_OPTIONS={shlex.quote(' '.join(options))}; "


def named_by_limits(key, invocation):
    """What the limits say under `key` of this test, each limit that names it."""
    return [limit[key] for limit in json.loads(LIMITS.read_text())["limits"]
            if invocation["id"] in limit.get(key, {}).get("tests", [])]


def run_reference(invocation, workdir, steps):
    """What the test asks of GATK, run in its container: `run_array.run_oracle`'s answer."""
    oracle = f'java {run_array.JAVA_OPENS} -cp "$ORACLE_CP" org.broadinstitute.hellbender.Main'
    # Read by both sides, the port's after this one on the same thread.
    run_array.ROW.ulp = next((one["rule"] for one in named_by_limits("last_digits", invocation)), None)
    setup = setup_command(invocation) + held_still(invocation) + chained(earlier_steps(invocation, steps), oracle, "copy" in invocation)
    return run_array.run_oracle(invocation["tool"], [], workdir, invocation["args"], setup=setup, image=invocation.get("image"))


def printed_date():
    """How many characters the date of a `##GATKCommandLine` line takes now: `12:59:58 AM` is one
    longer than `1:00:02 AM`, and a Tribble index holds the offsets of what follows it."""
    now = datetime.datetime.now(datetime.timezone.utc)
    return len(f"{now:%B} {now.day}, {now.year} at {now.hour % 12 or 12}")


def replay(invocation, port, gatk, steps=None):
    """Both sides, once more if the clock's date changed length while they ran: that is decided
    before anything is compared, and the result says it."""
    result, lengths = replayed(invocation, port, gatk, steps)
    if len(lengths) > 1:
        result, _ = replayed(invocation, port, gatk, steps)
        result["replayed"] = "the date changed length during the first replay"
    return result


def replayed(invocation, port, gatk, steps):
    """What one replay gives, and each length `printed_date` had before, between and after its sides."""
    lengths, image = {printed_date()}, invocation.get("image")
    with tempfile.TemporaryDirectory(prefix="gatk-test-resources-", ignore_cleanup_errors=True) as tmp:
        workdir = Path(tmp)
        (workdir / "tmp").mkdir()
        run_array.ROW.fired = set()
        try:
            setup = setup_command(invocation)
            before = earlier_steps(invocation, steps or {})
            code, text, error = run_reference(invocation, workdir, steps or {})
            reference = run_array.outcome(code, text, error)
            lengths.add(printed_date())
            ours_program = run_array.port_program(port, invocation["tool"], image)
            port_code, port_text, port_error = run_array.run_port(port, invocation["tool"], [], workdir, invocation["args"],
                                                                  setup=setup + chained(before, ours_program, "copy" in invocation), image=image)
            lengths.add(printed_date())
            ours = run_array.outcome(port_code, port_text, port_error)
        finally:
            run_array.empty_output_in_container(workdir)
    result = {"id": invocation["id"], "tool": invocation["tool"], "reference_exit": code,
              "matched": ours == reference, "normalised": run_array.masks(),
              "reference": reference[:4000], "port": ours[:4000]}
    if ours != reference:
        result["first_difference"] = first_difference(reference, ours)
    return result, lengths


def verdict(result, invocation):
    """`matched`: both sides ran alike, or refused in the same words what the test expects refused.
    `refused`: the reference refuses what its own test expects an answer to, so the replay lacks
    something the test has and says nothing of the port, whatever the port did. Else `diverged`."""
    if result["reference_exit"] in (1, 2, 3, STEP_FAILED) and not invocation.get("expect"):
        return "refused"
    return "matched" if result["matched"] else "diverged"


def by_file(answer):
    """An answer's lines under the output file each belongs to."""
    files, name = {}, ""
    for line in answer.split("\n"):
        name = (re.match(r"([\w./$-]+\.\w+): ", line) or [None, name])[1]
        files.setdefault(name, []).append(line)
    return files


def first_difference(reference, port):
    """Where two answers part, since a head kept to 4000 characters may not reach it, and every
    file that differs: a draw no run repeats in the first must not hide another."""
    left, right = reference.split("\n"), port.split("\n")
    ours, theirs = by_file(port), by_file(reference)
    files = sorted(name for name in {**ours, **theirs} if ours.get(name) != theirs.get(name))
    for line, (a, b) in enumerate(zip(left, right)):
        if a != b:
            return {"files": files, "line": line, "reference": a[:1000], "port": b[:1000]}
    return {"line": min(len(left), len(right)), "reference": f"{len(left)} lines", "port": f"{len(right)} lines"}


def chosen(options):
    """The invocations this shard replays: a ported tool's, not excluded, every `count`-th."""
    data = json.loads(INVOCATIONS.read_text())
    ported, excluded = ported_tools(), exclusions()
    picked = [i for i in data["invocations"] if i["tool"] in ported and i["id"] not in excluded
              and (not options.tool or i["tool"] in options.tool)
              and (not getattr(options, "only", None) or i["id"] in Path(options.only).read_text().split())]
    index, count = (int(x) for x in options.shard.split("/"))
    return picked[index::count]


def steps_by_test():
    steps = {}
    for invocation in json.loads(INVOCATIONS.read_text())["invocations"]:
        steps.setdefault(test_of(invocation["id"]), []).append(invocation)
    return steps


def resources(invocations):
    """The checkout's files these replays read: the ones their arguments, what is copied or
    unpacked first, and the commands before them name."""
    steps, found = steps_by_test(), set()
    for invocation in invocations:
        for one in [invocation, *earlier_steps(invocation, steps)]:
            texts = list(one["args"])
            for source, *_ in one.get("copy", []):
                texts.append(source)
                if source.startswith(f"{INPUTS_MOUNT}/"):
                    texts.append((INPUTS / source.rsplit("/", 1)[1]).read_text("latin-1"))
            found |= {posixpath.normpath(path) for text in texts for path in RESOURCE.findall(text)}
    return sorted(found)


def stem(path):
    """What an index's or a dictionary's name shares with its file's."""
    directory, name = posixpath.split(path)
    return posixpath.join(directory, name.split(".")[0])


def not_fetched(checkout, paths):
    """The LFS pointers among these files, what lies under them and what stands beside them under
    their stem: a side given one refuses it, and the other refuses it alike."""
    found = set()
    for path in paths:
        here = checkout / path
        around = here.rglob("*") if here.is_dir() else [here, *checkout.glob(glob.escape(stem(path)) + ".*")]
        for file in around:
            if file.is_file():
                with file.open("rb") as content:
                    if content.read(len(POINTER)) == POINTER:
                        found.add(file.relative_to(checkout).as_posix())
    return sorted(found)


def run(options):
    run_array.FIXTURES_DIR = str(Path(options.gatk).resolve())
    run_array.MOUNTS = ["-v", f"{INPUTS}:{INPUTS_MOUNT}:ro"]
    picked = chosen(options)
    missing = not_fetched(Path(options.gatk).resolve(), resources(picked))
    if missing:
        raise SystemExit("not fetched, see `lfs-include`:\n  " + "\n  ".join(missing))
    # The R-plot tools' port runs in the image `run_array` builds for them, as their arrays do.
    if any(run_array.past_the_interpreter(i["tool"]) == "Rscript" for i in picked):
        run_array.build_port_with_r()
    if any(i.get("image") == "gomp" for i in picked):
        run_array.build_image(run_array.NAMED_IMAGES["gomp"], "oracle-gomp")
    steps = steps_by_test()

    def one(invocation):
        try:
            return replay(invocation, options.port, options.gatk, steps)
        except SystemExit as failure:
            return failure

    results = []
    with concurrent.futures.ThreadPoolExecutor(options.jobs) as pool:
        for result, invocation in zip(pool.map(one, picked), picked):
            # Left out of the measurement, which `check` then finds short, but not at the others' cost.
            if isinstance(result, SystemExit):
                print(f"{invocation['id']}: NOT REPLAYED, {result}", flush=True)
                continue
            said = verdict(result, invocation)
            told = {"matched": "match", "diverged": "DIFFERS", "refused": "REFERENCE REFUSES"}[said]
            again = f", replayed once more: {result['replayed']}" if "replayed" in result else ""
            print(f"{result['id']}: {told} (reference exit {result['reference_exit']}{again})", flush=True)
            if said != "matched":
                why = result["first_difference"] if said == "diverged" else result["reference"]
                print(f"  {json.dumps(why)[:1500]}", flush=True)
            results.append(result)
    Path(options.out).write_text(json.dumps({"shard": options.shard, "results": results}, indent=1) + "\n")
    print(tally(fold(results)))
    return 0 if len(results) == len(picked) else 1


def tally(measured):
    """The measurement in one line, each kind of replay by itself."""
    tools = measured["tools"].values()
    matched, refusals = (sum(t[key] for t in tools) for key in ("matched", "refusals"))
    return (f"replayed={sum(t['replayed'] for t in tools)} matched={matched} (both ran {matched - refusals}, both refused "
            f"as the test expects {refusals}) diverged={sum(len(t['diverged']) for t in tools)} "
            f"reference refuses what its test does not={sum(len(t['refused']) for t in tools)}")


def tool_of_class(data, ported):
    """Each test class's tool: the one its invocations name, else the ported tool it is named for.

    A class none of whose tests could be read still counts against its tool; one that names no
    ported tool (a framework test over a test-only walker) is listed as unattributed.
    """
    by_class = {}
    for invocation in data["invocations"]:
        if invocation["tool"] in ported:
            by_class.setdefault(invocation["id"].split("#")[0], invocation["tool"])
    for missed in data["unextracted"]:
        name = missed["id"].split("#")[0]
        stem = re.sub("(Integration|Unit)?Test$", "", name)
        if name not in by_class and stem in ported:
            by_class[name] = stem
    return by_class


def fold(results):
    """The measurement `measured.json` holds: per tool, what was extracted, replayed and matched,
    and under `normalised` how many of the compared rows each mask of `run_array` went over."""
    data = json.loads(INVOCATIONS.read_text())
    ported, excluded = ported_tools(), exclusions()
    by_class = tool_of_class(data, ported)
    tools, unattributed = {}, []

    def entry(tool):
        return tools.setdefault(tool, {"extracted": 0, "replayed": 0, "matched": 0, "refusals": 0, "excluded": 0,
                                       "unextracted": 0, "inapplicable": 0, "diverged": [], "refused": [], "normalised": {}})

    for invocation in data["invocations"]:
        if invocation["tool"] in ported:
            entry(invocation["tool"])["extracted"] += 1
            entry(invocation["tool"])["excluded"] += invocation["id"] in excluded
    for missed in data["unextracted"]:
        tool = by_class.get(missed["id"].split("#")[0])
        if tool:
            entry(tool)["inapplicable" if inapplicable(missed) else "unextracted"] += 1
        else:
            unattributed.append(missed["id"])
    by_id = {i["id"]: i for i in data["invocations"]}
    for result in results:
        found = entry(result["tool"])
        found["replayed"] += 1
        said = verdict(result, by_id.get(result["id"], {}))
        if said != "refused":
            run_array.count_masks(found, result)
        if said == "matched":
            found["matched"] += 1
            found["refusals"] += result["reference_exit"] != 0
        else:
            found[said].append(result["id"])
    for found in tools.values():
        found["diverged"].sort()
        found["refused"].sort()
    return {"source": data["source"], "tools": dict(sorted(tools.items())), "unattributed": sorted(unattributed)}


def merge(options):
    """Fold the shards' results into `measured.json`, the file VALIDATION.md reads."""
    results = [r for path in options.shards for r in json.loads(Path(path).read_text())["results"]]
    measured = fold(results)
    # Other sections (Picard's tests, `picard_tests.py`) are another extraction's: keep them.
    previous = json.loads(MEASURED.read_text()) if MEASURED.is_file() else {}
    MEASURED.write_text(json.dumps({**previous, **measured}, indent=1) + "\n")
    print(f"tools={len(measured['tools'])} {tally(measured)}")
    return 0


def compare(options):
    """Hold a CI replay to the committed measurement, as compare_measured.py holds an array's.

    A tool that matches fewer invocations, or diverges on one the committed file has it match,
    fails with where the outputs part; one that matches more passes and asks for a re-freeze.
    """
    committed = json.loads(Path(options.committed).read_text()).get("tools", {})
    candidate = json.loads(Path(options.candidate).read_text()).get("tools", {})
    parts = {r["id"]: r.get("first_difference") for path in options.shards
             for r in json.loads(Path(path).read_text())["results"]}
    failures, gains = [], []
    for tool in sorted(set(committed) | set(candidate)):
        old, new = committed.get(tool, {}), candidate.get(tool, {})
        # One the reference refused before said nothing of the port: diverging now, it is found, not lost.
        lost = sorted(set(new.get("diverged", [])) - set(old.get("diverged", [])) - set(old.get("refused", [])))
        if new.get("matched", 0) < old.get("matched", 0) or lost:
            failures.append(f"{tool}: matched {old.get('matched', 0)} -> {new.get('matched', 0)}")
            failures += [f"  {i}: {json.dumps(parts.get(i))[:300]}" for i in lost]
        elif new != old:
            gains.append(f"{tool}: {json.dumps(old)} -> {json.dumps(new)}")
    for line in gains:
        print(f"re-freeze measured.json: {line}")
    for line in failures:
        print(line)
    return 1 if failures else 0


def check(options):
    """Without the oracle: the committed measurement is the extraction's, every replayable
    invocation was replayed, and every exclusion names an invocation that exists."""
    committed = json.loads(MEASURED.read_text())
    invocations = json.loads(INVOCATIONS.read_text())["invocations"]
    ids = {i["id"] for i in invocations}
    problems = [f"exclusions.json: {i} is not an invocation of gatk.json" for i in exclusions() if i not in ids]
    problems += [f"limits.json: {limit['id']} names {i} under {key}, which is not an invocation of gatk.json"
                 for limit in json.loads(LIMITS.read_text())["limits"] for key in ("held_still", "last_digits")
                 for i in limit.get(key, {}).get("tests", []) if i not in ids]
    problems += [f"{i['id']}: no image named {i['image']}" for i in invocations if "image" in i and i["image"] not in run_array.NAMED_IMAGES]
    problems += [f"{i['id']}: no `why` for its image or for the test it follows" for i in invocations if ("image" in i or "after" in i) and not i.get("why")]
    missed = {m["id"] for m in json.loads(INVOCATIONS.read_text())["unextracted"]}
    listed = json.loads(INAPPLICABLE.read_text())["tests"] if INAPPLICABLE.is_file() else {}
    problems += [f"inapplicable.json: {i} is not an unextracted test of gatk.json" for i in listed if i not in missed]
    # The static counts a re-fold with the committed results would give.
    replayed = [{"id": i, "tool": tool, "matched": False, "reference_exit": 0}
                for tool, v in committed["tools"].items() for i in v["diverged"] + v.get("refused", [])]
    expected = fold(replayed)
    if any("refused" not in v for v in committed["tools"].values()):
        problems.append("measured.json counts a replay both sides refused as a match: the test-resources job has to measure it again")
    if committed.get("source") != expected["source"]:
        problems.append("measured.json was measured on another extraction than gatk.json")
    if committed.get("unattributed") != expected["unattributed"]:
        problems.append("measured.json's unattributed tests are not the extraction's")
    for tool in sorted(set(committed["tools"]) | set(expected["tools"])):
        old, new = committed["tools"].get(tool), expected["tools"].get(tool)
        if old is None or new is None:
            problems.append(f"{tool}: in {'gatk.json' if old is None else 'measured.json'} only")
            continue
        for key in ("extracted", "excluded", "unextracted", "inapplicable"):
            if old[key] != new[key]:
                problems.append(f"{tool}: {key} {old[key]} committed, {new[key]} from the sources")
        if old["replayed"] + old["excluded"] != old["extracted"]:
            problems.append(f"{tool}: {old['replayed']} replayed + {old['excluded']} excluded != {old['extracted']} extracted")
        refused = len(old.get("refused", []))
        if old["matched"] + len(old["diverged"]) + refused != old["replayed"]:
            problems.append(f"{tool}: {old['matched']} matched + {len(old['diverged'])} diverged + {refused} refused "
                            f"!= {old['replayed']} replayed")
    for line in problems:
        print(line)
    print(f"{len(committed['tools'])} tools, {len(problems)} problems")
    return 1 if problems else 0


def lfs_include(options):
    """The LFS files the replayed invocations read, with the files beside them that share a stem
    (an index, a dictionary), as one `git lfs pull --include` list."""
    patterns = set()
    for path in resources(chosen(options)):
        if "/resources/large/" in path:
            patterns.update({path, f"{path}/**", f"{path}.*", f"{stem(path)}.*"})
    print(",".join(sorted(patterns)))
    return 0


def clock_check():
    """A second replay is the clock's to decide, whether or not the sides agreed in the first."""
    genuine, ran = replayed, []
    try:
        for lengths, times in (({30}, 1), ({30, 31}, 2)):
            for matched in (True, False):
                ran.clear()
                globals()["replayed"] = lambda *_: (ran.append(1), ({"matched": matched}, lengths))[1]
                assert ("replayed" in replay({}, None, None)) == (times == 2) and len(ran) == times
    finally:
        globals()["replayed"] = genuine


def self_check():
    assert jdouble(0.5) == "0.5" and jdouble(1e-5) == "1.0E-5" and jdouble(3.0) == "3.0" and jdouble(1.5e7) == "1.5E7"
    assert jformat("-O %s -x %d%% %03d%3d", ["/a", 3, 7, 7]) == "-O /a -x 3% 007  7"
    assert escape_expressions("-a 1 -select 'QD > 2.0' -b") == ["-a", "1", "-select", "QD > 2.0", "-b"]
    assert first_difference("d.txt: 1\nb\ne.vcf: 2\nx\nf.txt: 3", "d.txt: 1\nc\ne.vcf: 2\ny\nf.txt: 3") == \
        {"files": ["d.txt", "e.vcf"], "line": 1, "reference": "b", "port": "c"}
    assert inject_verbosity(["-I", "x"]) == ["-I", "x", "--verbosity", "ERROR"]
    assert join_path("/a/b/", "c/") == "/a/b/c" and normalized("x//y/") == "x/y"
    assert Builder().add("O", "%s").tokens == ["--O", "%s"]
    assert gatk_extension("fasta") == ".fasta" and gatk_extension(".vcf") == ".vcf"
    data = {"invocations": [{"id": "AIntegrationTest#t", "tool": "A"}],
            "unextracted": [{"id": "AIntegrationTest#u"}, {"id": "BIntegrationTest#v"}, {"id": "WalkerIntegrationTest#w"}]}
    assert tool_of_class(data, {"A", "B"}) == {"AIntegrationTest": "A", "BIntegrationTest": "B"}
    chain = [{"id": "T#t.0", "args": ["-O", f"{OUT}/a.vcf"]}, {"id": "T#t.1", "args": ["-O", f"{OUT}/x.vcf"]},
             {"id": "T#t.2", "args": ["-V", f"{OUT}/a.vcf", "-O", f"{OUT}/b.vcf"]}]
    assert earlier_steps({"id": "T#t.3", "args": ["-V", f"{OUT}/b.vcf"]}, {"T#t": chain}) == [chain[0], chain[2]]
    assert earlier_steps({"id": "T#t[1]", "args": []}, {"T#t": chain}) == []
    # A test that depends on another reads what that one left.
    left = {"id": "T#u", "args": [f"{OUT}/d/model", f"{OUT}/d"], "after": ["T#s"], "reads": [f"{OUT}/d/model"]}
    assert earlier_steps(left, {"T#s": [{"id": "T#s", "args": [f"{OUT}/d"]}]}) == [{"id": "T#s", "args": [f"{OUT}/d"]}]
    # A recorded command reads what lies beside a path an earlier one names.
    assert earlier_steps({"id": "T#t.2", "args": [], "reads": [f"{OUT}/x.vcf.stats"]}, {"T#t": chain}) == [chain[1]]
    split = [{"id": "T#t.0", "args": ["-O", f"{OUT}/parts"]},
             {"id": "T#t.1", "args": ["-L", f"{OUT}/parts/0.list", "-O", f"{OUT}/0.tsv"], "reads": [f"{OUT}/parts/0.list"]}]
    assert earlier_steps({"id": "T#t.2", "args": [], "reads": [f"{OUT}/0.tsv"]}, {"T#t": split}) == split
    clock_check()
    assert chained([], "gatk") == "" and chained([], "gatk", copied=True) == LEFT_ALONE
    assert chained([{"tool": "A", "args": []}], "gatk").startswith("gatk A  >/dev/null 2>/work/tmp/step || {")
    assert setup_command({"mkdir": ["/d"], "touch": []}) == \
        "(ln -sfn /work/fixtures/src /work/src && mkdir -p /d) || exit 125; "
    assert setup_command({"mkdir": [], "touch": [], "copy": [["a", "b"], ["c", "d", "gunzip"]]}).endswith(" && cp -r a b && gzip -dc c > d) || exit 125; ")
    ran, refused = {"reference_exit": 0, "matched": True}, {"reference_exit": 2, "matched": True}
    assert [verdict(*r) for r in ((ran, {}), (refused, {"expect": "either"}), (refused, {}), ({**ran, "matched": False}, {}))] \
        == ["matched", "matched", "refused", "diverged"]
    # Two rows, of which the first alone needs a mask to match, as its shard and its tool then say.
    rows = []
    for ours, theirs in (("# Started on: 1\nx", "# Started on: 2\nx"), ("x", "x")):
        run_array.ROW.fired = set()
        same = run_array.without_start_time(ours) == run_array.without_start_time(theirs)
        rows.append({"id": f"T#t.{len(rows)}", "tool": "A", "reference_exit": 0, "matched": same, "normalised": run_array.masks()})
    del run_array.ROW.fired
    counted = fold(rows)["tools"]["A"]
    assert [r["normalised"] for r in rows] == [["start-time"], []] and counted["matched"] == 2 and counted["normalised"] == {"start-time": 1}
    assert stem("a.b/c.vcf.gz") == "a.b/c"
    with tempfile.TemporaryDirectory() as tmp:
        (Path(tmp) / "x.vcf.idx").write_bytes(POINTER + b"v1")
        assert not_fetched(Path(tmp), ["x.vcf"]) == ["x.vcf.idx"] and not_fetched(Path(tmp), ["y.vcf"]) == []
    name = f"{OUT}/a123456789012345.vcf"
    first, second = recorded_commands({"passed": True, "steps": [
        {"args": ["A", "-O", name], "files": {name: "empty"}},
        {"args": ["B", "-I", name, "src/test/resources/b"], "files": {name: "step", f"{OUT}/w": "dir"}, "threw": "no"},
    ]}, None)
    assert first == {"tool": "A", "args": ["-O", f"{OUT}/a1.vcf"], "touch": [f"{OUT}/a1.vcf"], "mkdir": []}
    assert second == {"tool": "B", "args": ["-I", f"{OUT}/a1.vcf", f"{ROOT}/src/test/resources/b"], "touch": [f"{OUT}/a1.vcf"],
                      "mkdir": [f"{OUT}/w"], "reads": [f"{OUT}/a1.vcf"], "expect": "failure"}
    # A method argument rendered as the list it is, `[a, b]`, was never one of the test's own.
    listed = [i["id"] for i in json.loads(INVOCATIONS.read_text())["invocations"] if any(str(a).startswith("[/") for a in i["args"])]
    assert not listed, listed


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    zero = commands.add_parser("record")
    zero.add_argument("--gatk", required=True, help="the pinned GATK checkout, whose own files are named and not kept")
    zero.add_argument("recordings", nargs="+", help="directories record.sh wrote")
    one = commands.add_parser("extract")
    one.add_argument("--gatk", required=True, help="the pinned GATK checkout")
    one.add_argument("--constants", action="append", default=[],
                     help="another source tree to read constants from (htsjdk's src/main/java)")
    one.add_argument("--tag", default="4.7.0.0", help="the release the checkout is at, which CI clones")
    two = commands.add_parser("run")
    two.add_argument("--gatk", required=True)
    two.add_argument("--port", required=True)
    two.add_argument("--shard", default="0/1")
    two.add_argument("--jobs", type=int, default=2)
    two.add_argument("--tool", action="append")
    two.add_argument("--only", help="a file of invocation ids, one per line: replay these alone")
    two.add_argument("--out", default="test-resources-shard.json")
    three = commands.add_parser("merge")
    three.add_argument("shards", nargs="+")
    compared = commands.add_parser("compare")
    compared.add_argument("committed")
    compared.add_argument("candidate")
    compared.add_argument("shards", nargs="*")
    commands.add_parser("check")
    four = commands.add_parser("lfs-include")
    four.add_argument("--shard", default="0/1")
    four.add_argument("--tool", action="append")
    four.add_argument("--only", help="a file of invocation ids, one per line: these alone")
    options = parser.parse_args(argv)
    self_check()
    return {"record": record, "extract": extract, "run": run, "merge": merge, "compare": compare, "check": check,
            "lfs-include": lfs_include}[options.command](options)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
