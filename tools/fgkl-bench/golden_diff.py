#!/usr/bin/env python3
"""THROWAWAY: turn the SOFT-FAIL blocks of soften.py's runs into a list of differing lines.

    golden_diff.py LOG...   (one log per test binary and kernel)
"""
import re, sys, json, difflib

def unrust(s):
    s = s.strip()
    if s.startswith('"') and s.endswith('"'):
        s = re.sub(r"\\u\{([0-9a-fA-F]+)\}", lambda m: "\\u%04x" % int(m.group(1), 16), s)
        s = s.replace("\\'", "'")
        try:
            return json.loads(s)
        except Exception:
            return s
    return s

for log in sys.argv[1:]:
    text = open(log, errors="replace").read()
    blocks = re.findall(r"SOFT-FAIL\t(\S+)\t(.*?)\n<<<LEFT\n(.*?)\n<<<RIGHT\n(.*?)\n<<<END", text, re.S)
    print(f"## {log}: {len(blocks)} mismatching assertions")
    for where, msg, left, right in blocks:
        l, r = unrust(left), unrust(right)
        print(f"### {where} {msg}")
        if isinstance(l, str) and isinstance(r, str) and "\n" in l + r:
            for d in difflib.unified_diff(r.split("\n"), l.split("\n"), "right", "left", n=0, lineterm=""):
                if not d.startswith(("---", "+++")):
                    print(d)
        else:
            print(f"- right {right[:2000]}\n+ left  {left[:2000]}")
    panics = re.findall(r"thread '([^']*)' panicked at ([^\n]*)\n([^\n]*)", text)
    for name, at, what in panics:
        print(f"PANIC {name} at {at}: {what[:300]}")
    m = re.search(r"test result: (.*)", text)
    print("result:", m.group(1) if m else "none")
