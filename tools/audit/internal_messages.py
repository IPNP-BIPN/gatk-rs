#!/usr/bin/env python3
"""Keep a Rust value's `Debug` text out of what a user reads.

A refusal says what GATK says: its class, its message, its exit code. `format!("{error:?}")` says
`Thrown { class: .., message: .. }` instead, which is nobody's text. Each such place is recorded in
`internal_messages.json` by file and function, with how many it holds and why it may stay: what it
prints is never shown, or GATK's own text has that form, or no input reaches it. A function that
gains one fails, and so does a recorded one that is gone, so the count only goes down.

`panic!`, `assert!` and their kin are not messages of a run and are not counted, nor is a test.

Usage:
    internal_messages.py              check the tree (exit 1 on any difference)
    internal_messages.py --list       every place, with its line and its recorded reason
    internal_messages.py --record     rewrite the counts, keeping the reasons; a new place gets an
                                      empty one, which the check refuses until it is written
    internal_messages.py --self-test  plant each kind of place in a scratch tree and check it is seen
"""

from __future__ import annotations

import collections
import json
import pathlib
import re
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[2]
RECORD = pathlib.Path(__file__).resolve().parent / "internal_messages.json"

# A string literal that holds `{:?}`, `{name:?}` or `{name:#?}`.
STRING = re.compile(r'"(?:[^"\\]|\\.)*"', re.S)
DEBUG = re.compile(r"(?<!\{)\{[A-Za-z_0-9.]*:#?\?\}")
MACRO = re.compile(r"([a-z_]+)!\s*[(\[{]")
NOT_A_MESSAGE = {
    "panic", "assert", "assert_eq", "assert_ne", "unreachable", "todo", "unimplemented",
    "debug_assert", "debug_assert_eq", "debug_assert_ne",
}
FUNCTION = re.compile(r"\bfn (\w+)")
TESTS = re.compile(r"^#\[cfg\(test\)\]\s*\n(?:#\[[^\n]*\]\s*\n)*mod ", re.M)


def places(root: pathlib.Path):
    """(file, function, line) of every place."""
    for path in sorted(root.glob("crates/*/src/**/*.rs")):
        text = path.read_text()
        tests = TESTS.search(text)
        text = text[: tests.start()] if tests else text
        # Comments hold quotes that open nothing; blanked, the offsets stay.
        text = re.sub(r"(?m)^[ \t]*//.*$", lambda m: " " * len(m.group()), text)
        for literal in STRING.finditer(text):
            if not DEBUG.search(literal.group()):
                continue
            before = text[max(0, literal.start() - 400) : literal.start()]
            macros = MACRO.findall(before)
            if macros and macros[-1] in NOT_A_MESSAGE:
                continue
            functions = FUNCTION.findall(text, 0, literal.start())
            line = text.count("\n", 0, literal.start()) + 1
            yield str(path.relative_to(root)), functions[-1] if functions else "", line


def differences(root: pathlib.Path, record: dict) -> list[str]:
    counts = collections.Counter((file, function) for file, function, _ in places(root))
    held = {
        (file, function): entry
        for file, functions in record.items()
        for function, entry in functions.items()
    }
    found = []
    for (file, function), count in sorted(counts.items()):
        entry = held.pop((file, function), None)
        where = f"{file}, fn {function}"
        if entry is None:
            found.append(f"{where}: {count} Debug text(s) in a message, none recorded")
        elif count != entry["count"]:
            found.append(f"{where}: {count} Debug text(s) in a message, {entry['count']} recorded")
        elif not entry["why"].strip():
            found.append(f"{where}: recorded without a reason")
    found += [f"{file}, fn {function}: recorded, and gone" for file, function in sorted(held)]
    return found


def recorded(root: pathlib.Path, record: dict) -> dict:
    counts = collections.Counter((file, function) for file, function, _ in places(root))
    fresh: dict = {}
    for (file, function), count in sorted(counts.items()):
        why = record.get(file, {}).get(function, {}).get("why", "")
        fresh.setdefault(file, {})[function] = {"count": count, "why": why}
    return fresh


def self_test() -> None:
    planted = {
        'format!("{error:?}")': 1,
        'format!("could not read: {error:#?}")': 1,
        'format!("{:?}", error)': 1,
        'format!(\n        "{e:?}"\n    )': 1,
        'panic!("{error:?}")': 0,
        'assert_eq!(a, b, "{error:?}")': 0,
        '// format!("{error:?}")\n    String::new()': 0,
        'format!("{{:?}}")': 0,
        'format!("{error}")': 0,
    }
    for body, expected in planted.items():
        with tempfile.TemporaryDirectory() as scratch:
            root = pathlib.Path(scratch)
            source = root / "crates/one/src/lib.rs"
            source.parent.mkdir(parents=True)
            source.write_text(
                f"fn first() {{}}\n\n// one\nfn second() {{ let _ =\n    {body}\n}}\n"
                '#[cfg(test)]\nmod tests {\n    fn t() { format!("{e:?}"); }\n}\n'
            )
            seen = list(places(root))
            assert len(seen) == expected, (body, seen)
            # A blank line and a comment above, which leave the line as it is.
            assert all(line >= 5 for _, _, line in seen), (body, seen)
            assert all(function == "second" for _, function, _ in seen), (body, seen)
            assert len(differences(root, {})) == expected, body
            record = recorded(root, {})
            assert len(differences(root, record)) == expected, "an empty reason passes"
            for functions in record.values():
                for entry in functions.values():
                    entry["why"] = "planted"
            assert not differences(root, record), body
            gone = {"crates/one/src/lib.rs": {"first": {"count": 1, "why": "gone"}}}
            assert any("gone" in line for line in differences(root, gone)), body
    print(f"self-test: {len(planted)} kinds of place, each seen or passed over as it should")


def main() -> int:
    if "--self-test" in sys.argv:
        self_test()
        return 0
    record = json.loads(RECORD.read_text()) if RECORD.exists() else {}
    if "--record" in sys.argv:
        fresh = recorded(ROOT, record)
        RECORD.write_text(json.dumps(fresh, indent=1, sort_keys=True) + "\n")
    elif "--list" in sys.argv:
        for file, function, line in places(ROOT):
            why = record.get(file, {}).get(function, {}).get("why", "")
            print(f"{file}:{line}\t{function}\t{why}")
        return 0
    else:
        found = differences(ROOT, record)
        for line in found:
            print(line)
        if found:
            print("A message is GATK's words: see tools/audit/internal_messages.py")
            return 1
    print(f"{sum(1 for _ in places(ROOT))} Debug texts in messages, each recorded with its reason")
    return 0


if __name__ == "__main__":
    sys.exit(main())
