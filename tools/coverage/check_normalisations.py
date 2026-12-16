#!/usr/bin/env python3
"""Self-check: the covering array's rewrites are exactly the ones `run_array.NORMALISATIONS` declares.

Every `note("...")` in run_array.py names a declared rule, every declared rule is noted somewhere,
an undeclared one is refused, and a few rules fire on the inputs they exist for and stay silent
on the ones they do not.

    python3 tools/coverage/check_normalisations.py
"""

import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_array  # noqa: E402

source = (HERE / "run_array.py").read_text()
noted = set(re.findall(r'note\("([a-z0-9-]+)"\)', source)) | set(re.findall(r'\("(error-[a-z-]+)", ', source))
declared = set(run_array.NORMALISATIONS)
assert noted == declared, f"noted but undeclared: {noted - declared}; declared but never noted: {declared - noted}"
assert all(kind in ("decode", "mask") for kind, _ in run_array.NORMALISATIONS.values())

try:
    run_array.note("not-a-rule")
    raise AssertionError("an undeclared rule was accepted")
except KeyError:
    pass


def fired(call):
    run_array.FIRED.clear()
    result = call()
    return result, set(run_array.FIRED)


text, rules = fired(lambda: run_array.without_start_time("# Started on: Mon Dec 07 10:00:00 UTC 2026\nx\n"))
assert rules == {"start-time"} and "<start time>" in text, (text, rules)
_, rules = fired(lambda: run_array.without_start_time("no clock here\n"))
assert rules == set(), rules
line, rules = fired(lambda: run_array.first_error("12:34:56.789 A USER ERROR has occurred: bad"))
assert rules == {"error-log-time"} and line == "A USER ERROR has occurred: bad", (line, rules)
_, rules = fired(lambda: run_array.identity_hashes_masked("x.dot", "a_id_123_seq (45)"))
assert rules == {"identity-hashes"}, rules
_, rules = fired(lambda: run_array.identity_hashes_masked("out.vcf", "a_id_123_seq (45)"))
assert rules == set(), rules

# A `.md5` beside a BGZF output is judged by whether it digests that side's own file (0055).
import hashlib, tempfile  # noqa: E402
with tempfile.TemporaryDirectory() as tmp:
    eof = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
    (Path(tmp) / "x.vcf.gz").write_bytes(eof)
    md5 = Path(tmp) / "x.vcf.gz.md5"
    right = hashlib.md5(eof).hexdigest().encode()
    assert run_array.bgzf_content(md5, right) == "MD5 of the compressed file beside it"
    assert run_array.bgzf_content(md5, b"0" * 32) is None
    assert run_array.bgzf_content(Path(tmp) / "y.vcf.md5", right) is None
    # An index whose file is not an output is its inflated bytes.
    assert run_array.bgzf_content(Path(tmp) / "in.tbi", eof).startswith("INDEX CONTENT")
print(f"{len(declared)} normalisations declared, all noted, none undeclared")
