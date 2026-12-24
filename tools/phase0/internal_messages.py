"""Phase 0 of B3: each place that turns a Rust value's Debug text into a message, by what wraps it.

internal_messages.py [-v]. Read from the source, nothing is run: it says how a text would be presented,
not whether an input reaches it. A lead for B3's own script, not that script.
"""
import collections, pathlib, re, sys

SITE = re.compile(r'format!\(\s*"\{[a-z_]*:\?\}"')
KINDS = [
    ("as GATK's USER ERROR", re.compile(r"Thrown::user\(")),
    ("PORT_FAILURE", re.compile(r"PORT_FAILURE")),
    ("PORT_LIMITATION", re.compile(r"PORT_LIMITATION|Stop::Limitation")),
    ("another class, named here", re.compile(r"Thrown::non_user\(")),
    ("a closure of the function", re.compile(r"map_err\(\|\w+\| (?:Err\()?(?:calling|illegal|refused|internal|failed|thrown|stop)\(")),
    ("an error enum's text", re.compile(r"[A-Z]\w+::[A-Z]\w+\(\s*format!")),
    ("a match arm", re.compile(r"=>\s*format!")),
    ("a bare string", re.compile(r"map_err\(\|\w+\| format!")),
]
rows = []
for path in sorted(pathlib.Path("crates").glob("*/src/**/*.rs")):
    text = path.read_text()
    tests = re.search(r"^#\[cfg\(test\)\]\s*\nmod ", text, re.M)
    for m in SITE.finditer(text):
        line = text.count("\n", 0, m.start()) + 1
        head = text.rfind("\n", 0, text.rfind("\n", 0, text.rfind("\n", 0, m.start())))
        here = text[text.rfind("\n", 0, m.start()) + 1:m.end()]
        near = text[head + 1:m.end()]
        if tests and m.start() > tests.start():
            kind = "in a test module"
        else:
            kind = next((k for k, r in KINDS if r.search(here)), None) or next((k for k, r in KINDS if r.search(near)), "other")
        rows.append((kind, f"{path}:{line}", here.strip()))
for kind, n in collections.Counter(k for k, _, _ in rows).most_common():
    files = collections.Counter(w.split("/")[-1].split(":")[0] for k, w, _ in rows if k == kind)
    print(f"{n:4} {kind}: " + ", ".join(f"{f} {c}" for f, c in files.most_common(5)))
print(f"{len(rows):4} in all")
if "-v" in sys.argv:
    for row in sorted(rows):
        print("\t".join(row))
