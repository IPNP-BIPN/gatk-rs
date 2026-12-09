#!/usr/bin/env python3
"""Compares two Cromwell runs' outputs by decompressed content.

The lines that record a command line are the only ones masked (`@PG ... CL:` in a BAM or interval list
header and `##GATKCommandLine` in a VCF), as the conformance suites mask them: they name the tool's own
version and invocation, not the data. Every other byte, decompressed, must be equal.

    compare.py PORT_OUTPUTS.json ORACLE_OUTPUTS.json
"""
import gzip
import json
import re
import sys


def content(path):
    with open(path, "rb") as handle:
        data = handle.read()
    if data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    if data[:4] == b"BAM\x01":
        text_len = int.from_bytes(data[4:8], "little")
        header = data[8 : 8 + text_len].decode()
        header = "\n".join(line for line in header.split("\n") if not line.startswith("@PG"))
        return header.encode() + data[8 + text_len :]
    lines = data.split(b"\n")
    masked = (b"##GATKCommandLine", b"@PG")
    return b"\n".join(line for line in lines if not line.startswith(masked))


def main():
    port, oracle = (json.load(open(path))["outputs"] for path in sys.argv[1:3])
    failed = 0
    for key in sorted(oracle):
        same = content(port[key]) == content(oracle[key])
        size = len(content(oracle[key]))
        print(f"{'same' if same else 'DIFFERENT'}  {key}  ({size} bytes decompressed)")
        failed += not same
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
