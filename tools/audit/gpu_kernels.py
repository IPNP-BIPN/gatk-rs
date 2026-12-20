#!/usr/bin/env python3
"""Hold every device kernel to the eligibility rule of Milestone GPU (docs/gpu/eligibility.md).

A kernel is a second implementation of a path that is already byte-identical, so it may only do
what cannot change a byte across devices. Per kernel, `gpu_kernels.json` records its class and
the test that holds it to the CPU path; this script refuses:

* a `.metal` or `.ptx` source, or a kernel in one, that the record does not declare, and a
  declared one that no longer exists;
* in a kernel of class `integer`: any floating-point type (`float`, `half`, `double`, `bfloat`
  and their vectors) in Metal, any floating-point instruction or register (`.f16`, `.f32`, `.f64`,
  `.bf16`) in PTX, because a device's float unit is not the host's;
* in any Metal kernel: fused or fast-math operations (`fma`, `mad`, `fast::`, `precise::`),
  SIMD-group and threadgroup reductions and atomics, whose order is the scheduler's, SIMD-group
  matrices (the tensor-core path) and reduced-precision types (`half`, `bfloat`), and the device
  library's transcendentals (`exp`, `log`, `pow`, `sqrt`, ...), unless the record lists the
  construct for that file with a reason;
* in any PTX: `fma`, approximate and flush-to-zero instructions, atomics, shared memory and warp
  operations, and calls into the vendor's libdevice (`__nv_*`);
* host code that compiles a Metal source without turning fast math off, or turning it on;
* a PTX whose record names no build script, or whose build script does not turn contraction,
  flush-to-zero and the fast square root and division off (PTX is compiled ahead of time, so the
  options live in the build and not in the host);
* a record naming a CPU-equality test that does not exist.

Class `float-pinned` admits floating point only under the rule's conditions and must say how it
meets them; `quarantined` kernels never ship and are reported as bio-identical. Neither exists yet.

Usage:
    gpu_kernels.py              check the tree (exit 1 on any violation)
    gpu_kernels.py --self-test  plant each violation in a scratch tree and check it is caught
"""

from __future__ import annotations

import argparse
import json
import pathlib
import re
import shutil
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[2]
RECORD = "tools/audit/gpu_kernels.json"
CLASSES = {"integer", "float-pinned", "quarantined"}

# Per kernel language: what a floating-point type or instruction looks like, what is refused
# whatever the class, and how a kernel is declared.
FLOAT_TYPE = {
    ".metal": re.compile(r"\b(float|half|double|bfloat)\d*(x\d+)?\b"),
    ".ptx": re.compile(r"\.(b?f16|f32|f64)(x2)?\b"),
}
FORBIDDEN = {
    ".metal": {
        r"\bfma\s*\(|\bmad\s*\(": "a fused multiply-add rounds once where the CPU path rounds twice",
        r"\b(fast|precise)::": "a math namespace other than the default picks its own precision",
        r"\bsimd_(sum|product|prefix\w*|min|max|and|or|xor|shuffle\w*|broadcast\w*|ballot)\b":
            "a SIMD-group operation depends on the execution width",
        r"\bquad_\w+\b": "a quad-group operation depends on the execution width",
        r"\bsimdgroup_\w+\b": "a SIMD-group matrix is the tensor-core path, whose order and precision are the device's",
        r"\b(half|bfloat)\d*(x\d+)?\b": "a reduced-precision type substitutes for the CPU path's",
        r"\b(exp|exp2|exp10|log|log2|log10|pow|powr|sqrt|rsqrt|cbrt|sin|cos|tan|asin|acos|atan|atan2"
        r"|sinh|cosh|tanh|asinh|acosh|atanh|sincos|fmod|remainder|erf|erfc|lgamma|tgamma)\s*\(":
            "a vendor transcendental is not the one jmath reproduces; compute it in software or on the host",
        r"\batomic\w*\b": "an atomic's order is the scheduler's",
        r"\bthreadgroup\b": "threadgroup memory shares state across threads",
    },
    ".ptx": {
        # Integer `mad.lo` is index arithmetic and exact; only the floating `fma` rounds.
        r"\bfma\.\w+": "a fused multiply-add rounds once where the CPU path rounds twice",
        r"\.approx\b|\.ftz\b": "an approximate or flush-to-zero instruction is not IEEE 754's",
        r"\b(atom|shfl|redux|vote)\.\w+|\.shared\b":
            "atomics, shared memory and warp operations depend on the scheduler or the execution width",
        r"\b__nv_\w+": "a libdevice function is the vendor's, not the one jmath reproduces",
    },
}
KERNEL = {
    ".metal": re.compile(r"\bkernel\s+void\s+(\w+)"),
    ".ptx": re.compile(r"\.entry\s+(\w+)"),
}
INCLUDE = re.compile(r'include_str!\s*\(\s*"([^"]+\.metal)"\s*\)')
# What a host must say to compile Metal without fast math, and what a PTX's build script must.
METAL_NO_FAST_MATH = "set_fast_math_enabled(false)"
PTX_BUILD_OPTIONS = ["fma_contraction", "ftz", "fast_sqrt", "fast_div"]


def strip_comments(text: str) -> str:
    """Return the source with `/* */` comments turned to a space and `//` comments removed."""
    text = re.sub(r"/\*.*?\*/", " ", text, flags=re.S)
    return re.sub(r"//[^\n]*", "", text)


def check(root: pathlib.Path) -> list[str]:
    """Every violation of the rule in the tree at `root`, as `path[:line]: reason` strings.

    Covers the kernel sources against the record, the forbidden constructs, floating point in an
    integer kernel, and the host code that compiles a kernel source.
    """
    errors = []
    record_path = root / RECORD
    record = json.loads(record_path.read_text()) if record_path.exists() else {"sources": {}}
    sources = record["sources"]
    found = {p.relative_to(root).as_posix() for suffix in KERNEL
             for p in (root / "crates").rglob("*" + suffix) if "target" not in p.parts}
    for path in sorted(found - set(sources)):
        errors.append(f"{path}: a kernel source {RECORD} does not declare")
    for path in sorted(set(sources) - found):
        errors.append(f"{path}: declared in {RECORD} and not in the tree")
    for path in sorted(found & set(sources)):
        entry = sources[path]
        language = pathlib.Path(path).suffix
        code = strip_comments((root / path).read_text())
        declared = entry.get("kernels", {})
        present = set(KERNEL[language].findall(code))
        for name in sorted(present - set(declared)):
            errors.append(f"{path}: kernel `{name}` is not declared")
        for name in sorted(set(declared) - present):
            errors.append(f"{path}: kernel `{name}` is declared and not defined")
        classes = set()
        for name, kernel in declared.items():
            if kernel.get("class") not in CLASSES:
                errors.append(f"{path}: kernel `{name}` has no class among {sorted(CLASSES)}")
            classes.add(kernel.get("class"))
            test = kernel.get("test", "")
            if not test or not (root / test).exists():
                errors.append(f"{path}: kernel `{name}` names no existing CPU-equality test")
        allowed = entry.get("allowed", {})
        for pattern, reason in FORBIDDEN[language].items():
            for match in re.finditer(pattern, code):
                if match.group(0).rstrip(" (") not in allowed:
                    line = code[: match.start()].count("\n") + 1
                    errors.append(f"{path}:{line}: `{match.group(0).strip()}`: {reason}")
        if classes <= {"integer"}:
            for match in FLOAT_TYPE[language].finditer(code):
                line = code[: match.start()].count("\n") + 1
                errors.append(f"{path}:{line}: `{match.group(0)}` in an integer kernel: a "
                              "device's float unit is not the host's")
        if language == ".ptx":
            # Compiled ahead of time: the options that could change a bit are the build's.
            build = entry.get("built_by", "")
            if not build or not (root / build).exists():
                errors.append(f"{path}: names no existing build script (`built_by`)")
                continue
            text = strip_comments((root / build).read_text())
            for option in PTX_BUILD_OPTIONS:
                if f".{option}(false)" not in text:
                    errors.append(f"{build}: builds a kernel without `.{option}(false)`")
                if re.search(rf"\.{option}\s*\(\s*true", text):
                    errors.append(f"{build}: turns `{option}` on")
    # The host side: whatever compiles a Metal source must turn fast math off, and never on.
    for rust in (root / "crates").rglob("*.rs"):
        if "target" in rust.parts:
            continue
        text = rust.read_text()
        if not INCLUDE.search(text):
            continue
        relative = rust.relative_to(root).as_posix()
        if METAL_NO_FAST_MATH not in text:
            errors.append(f"{relative}: compiles a kernel without `{METAL_NO_FAST_MATH}`")
        if re.search(r"set_fast_math_enabled\s*\(\s*true", text):
            errors.append(f"{relative}: turns fast math on")
    return errors


def self_test() -> int:
    """Plant each violation in a scratch copy of the tree and check each is caught.

    Also checks the clean tree passes. Returns 1 when any check failed, else 0.
    """
    failures = []
    if check(ROOT):
        failures.append("the clean tree is not clean")
    sources = json.loads((ROOT / RECORD).read_text())["sources"]
    metal = next(p for p in sources if p.endswith(".metal"))
    ptx = next(p for p in sources if p.endswith(".ptx"))
    build = sources[ptx]["built_by"]
    host = "crates/gatk-engine/src/gpu/metal.rs"
    plants = [
        (metal, "kernel void stray(device uint *o) { o[0] = 1; }\n"),
        (metal, "static float f(float a) { return a; }\n"),
        (metal, "static ulong f(ulong a) { return fma(a, a, a); }\n"),
        (metal, "static uint f(uint a) { return fast::max(a, a); }\n"),
        (metal, "static uint f(uint a) { return simd_sum(a); }\n"),
        (metal, "static void f(device atomic_uint *a) { }\n"),
        (metal, "static void f() { simdgroup_float8x8 m; }\n"),
        (metal, "static ulong f(ulong a) { return exp(a); }\n"),
        (host, "fn f(o: &CompileOptions) { o.set_fast_math_enabled(true); }\n"),
        (ptx, ".visible .entry stray(\n)\n{\n\tret;\n}\n"),
        (ptx, "\tadd.f64 \t%fd1, %fd2, %fd3;\n"),
        (ptx, "\tfma.rn.f32 \t%f1, %f2, %f3, %f4;\n"),
        (ptx, "\tatom.global.add.u32 \t%r1, [%rd1], %r2;\n"),
        (ptx, "\tcall.uni (retval0), __nv_exp, (param0);\n"),
        (build, "fn f(b: CudaBuilder) -> CudaBuilder { b.fma_contraction(true) }\n"),
        ("crates/planted/src/k.metal", "kernel void k(device uint *o) { o[0] = 1; }\n"),
        ("crates/planted/src/k.ptx", ".visible .entry k(\n)\n{\n\tret;\n}\n"),
    ]
    for relative, text in plants:
        with tempfile.TemporaryDirectory(prefix="gpu-kernels-self-test-") as tmp:
            scratch = pathlib.Path(tmp) / "tree"
            shutil.copytree(ROOT / "crates", scratch / "crates",
                            ignore=shutil.ignore_patterns("target", "data"))
            # The record and the build script it names: without them every plant would be
            # "caught" by their absence instead of by its own violation.
            for kept in (RECORD, build):
                (scratch / kept).parent.mkdir(parents=True, exist_ok=True)
                shutil.copy(ROOT / kept, scratch / kept)
            if check(scratch):
                failures.append(f"the scratch copy is not clean before planting in {relative}")
            target = scratch / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            with target.open("a") as f:
                f.write(text)
            if not check(scratch):
                failures.append(f"not caught: {text.strip()} in {relative}")
    # The option check must also fire when an option is simply missing.
    with tempfile.TemporaryDirectory(prefix="gpu-kernels-self-test-") as tmp:
        scratch = pathlib.Path(tmp) / "tree"
        shutil.copytree(ROOT / "crates", scratch / "crates",
                        ignore=shutil.ignore_patterns("target", "data"))
        for kept in (RECORD, build):
            (scratch / kept).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(ROOT / kept, scratch / kept)
        script = scratch / build
        script.write_text(script.read_text().replace(".fma_contraction(false)", ""))
        if not check(scratch):
            failures.append(f"not caught: {build} without .fma_contraction(false)")
    for failure in failures:
        print(failure)
    print("self-test:",
          "FAILED" if failures else f"all {len(plants) + 1} plants caught, clean tree clean")
    return 1 if failures else 0


def main() -> int:
    """Check the tree, or run the `--self-test`; return 1 on any violation, else 0."""
    parser = argparse.ArgumentParser()
    parser.add_argument("--self-test", action="store_true")
    if parser.parse_args().self_test:
        return self_test()
    errors = check(ROOT)
    for error in errors:
        print(error)
    record = json.loads((ROOT / RECORD).read_text())
    kernels = sum(len(e["kernels"]) for e in record["sources"].values())
    print(f"{len(errors)} violations in {len(record['sources'])} sources, {kernels} kernels"
          if errors else f"{kernels} kernels in {len(record['sources'])} sources meet the rule")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
