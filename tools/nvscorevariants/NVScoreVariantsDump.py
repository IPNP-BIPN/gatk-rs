#!/usr/bin/env python3
"""The reference's NVScoreVariants over the fixture, as text, inside `broadinstitute/gatk:4.7.0.0`.

For each VCF of `make_fixture.py` and each model: the exit code of the process, what the tool
returned, the score file and the output VCF, or that there is none. Each line says what it belongs
to, so `tools/conformance/compare.py` can tell a score from a header. The errors go to stderr, for
whoever is reading the log: their wording is Python's and no part of the comparison.

    NVScoreVariantsDump.py [fixture directory]

With no directory the fixture is made in a temporary one. `crates/gatk-tools/tests/
nv_score_variants_output.rs` writes the same text for the port, and reads the cases from here.
"""

import gzip
import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))

CASES = [
    "variants",
    "symbolic",
    "empty",
    "gatk_header",
    "breakend",
    "end_tag",
    "undefined_info",
    "undefined_filter",
    "undefined_contig",
    "undefined_format",
    "not_a_number",
    "window_too_long",
    "past_the_end",
    "short_samples",
    "float_annotation_tuple",
    "multiple_values",
    "types",
    "gt_letters",
    "gt_half",
    "gt_empty",
    "gt_dropped",
    "too_few_samples",
    "too_many_samples",
    "scored_integer",
    "scored_string",
    "scored_float",
    "blank_line",
    "blank_end",
    "odd_lines",
    "taken_place",
    "taken_contig",
    "widths",
]

#: What one form is enough for: a sample column that ends the run, or should.
COLUMNS = [
    "int_letters", "float_letters", "gt_tail", "gt_large", "no_format", "format_alone", "dot_format_short",
    "empty_sample", "dot_format_alone", "no_columns", "no_names",
    "open_list", "no_version", "lower_version", "blank_first", "text_first", "hash_first", "blank_header", "same_names",
    "empty_name", "tab_last",
]

#: Of the input and the output, by the end of their names, and the cases to run where the fixture has
#: the input.
FORMS = {
    ("vcf", "vcf.gz"): ["variants", "empty", "undefined_info"],
    ("vcf.gz", "vcf"): ["variants"],
    ("vcf", "bcf"): CASES,
    ("bcf", "vcf"): CASES,
    ("bcf", "bcf"): CASES,
}
#: The BCFs that are of one kind alone.
KINDS = [
    "plain", "older", "cut", "cut_length", "no_header", "plain_empty", "gzipped", "no_samples", "bad_contig",
    "other_first", "hash_line", "bad_first", "alt_first", "no_line",
]


def lines_of(path):
    """Return the lines of the file at `path` without newlines, or None when it is absent."""
    if not os.path.exists(path):
        return None
    with open(path) as text:
        return text.read().split("\n")[:-1]


def binary_lines(path):
    """Return a compressed output as text: a VCF's lines, or a BCF's header and each record in hex."""
    if not os.path.exists(path):
        return None
    with gzip.open(path) as compressed:
        data = compressed.read()
    if not data.startswith(b"BCF"):
        return data.decode().split("\n")[:-1]
    at = 9 + int.from_bytes(data[5:9], "little")
    lines = [data[:9].hex()] + data[9:at].decode().replace("\0", "<nul>").split("\n")
    while at < len(data):
        end = at + 8 + sum(int.from_bytes(data[at + n : at + n + 4], "little") for n in (0, 4))
        lines.append(data[at:end].hex())
        at = end
    return lines


def show(kind, name, tag, lines):
    """Print each of `lines` labelled with the case, the model and `kind`, or one `absent` line."""
    if lines is None:
        print(f"{name}\t{tag}\t{kind}\tabsent")
        return
    for line in lines:
        print(f"{name}\t{tag}\t{kind}\t{line}")


def run(fixture, work, name, read_tensor, forms=("vcf", "vcf")):
    """Run the reference NVScoreVariants on one fixture VCF with one model and print the result.

    `read_tensor` picks the 2D model, which also reads `reads.bam`; otherwise the 1D reference
    model runs. Prints the exit code, the value after "Tool returned:", the score file and the
    output VCF, and copies the error lines of the tool's stderr to stderr.
    """
    tag = "2d" if read_tensor else "1d"
    if forms != ("vcf", "vcf"):
        tag += " " + " ".join(forms)
    output = f"{work}/{name}.{tag.replace(' ', '.')}.{forms[1]}"
    scores = f"{output}.tmp"
    command = [
        "gatk", "NVScoreVariants",
        "-V", f"{fixture}/{name}.{forms[0]}",
        "-R", f"{fixture}/reference.fasta",
        "-O", output,
        "--tmp-file", scores,
    ]
    if read_tensor:
        command += ["--tensor-type", "read_tensor", "-I", f"{fixture}/reads.bam"]
    done = subprocess.run(command, capture_output=True, text=True, timeout=1800)
    returned = re.search(r"Tool returned:\s*\n(\S+)", done.stdout + done.stderr)
    print(f"{name}\t{tag}\texit\t{done.returncode}")
    print(f"{name}\t{tag}\treturned\t{returned.group(1) if returned else '-'}")
    show("scores", name, tag, lines_of(scores))
    show("vcf", name, tag, (lines_of if forms[1] == "vcf" else binary_lines)(output))
    sys.stdout.flush()
    for line in done.stderr.splitlines():
        if re.search(r"Error|\[E::|Exception", line):
            print(f"{name} {tag}: {line}", file=sys.stderr)


def main():
    """Run every case with both models, on the given fixture or one made in a temporary one."""
    with tempfile.TemporaryDirectory() as work:
        fixture = sys.argv[1] if len(sys.argv) > 1 else f"{work}/fixture"
        if len(sys.argv) <= 1:
            subprocess.run([sys.executable, f"{HERE}/make_fixture.py", fixture], check=True)
        for name in CASES:
            run(fixture, work, name, False)
            run(fixture, work, name, True)
            for forms, cases in FORMS.items():
                if name in cases and os.path.exists(f"{fixture}/{name}.{forms[0]}"):
                    run(fixture, work, name, False, forms)
        for name in COLUMNS:
            run(fixture, work, name, False)
        run(fixture, work, "variants", True, ("bcf", "bcf"))
        for name in ["gzipped", "named_by_tbi", "named_by_csi", "named_by_none"]:
            run(fixture, work, name, False, ("vcf.gz", "vcf"))
        for name in KINDS:
            run(fixture, work, name, False, ("bcf", "bcf"))
            run(fixture, work, name, False, ("bcf", "vcf"))


if __name__ == "__main__":
    main()
