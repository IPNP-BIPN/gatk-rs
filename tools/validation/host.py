#!/usr/bin/env python3
"""Write host.json for one validation job: CPU class and flags, glibc, Java, GKL's PairHMM line.

    host.py OUT_DIR PORT_COMMIT

The class decides which column a job lands in: GKL 0.9.1's AVX-512 and AVX2 PairHMM kernels give
different bits (the AVX-512 one is contracted to FMA), so x86 GATK's output depends on the CPU.
"""
import json, os, platform, re, subprocess, sys
from pathlib import Path

out, commit = Path(sys.argv[1]), sys.argv[2]
flags, cpu = set(), platform.processor() or platform.machine()
if Path("/proc/cpuinfo").exists():
    text = Path("/proc/cpuinfo").read_text()
    m = re.search(r"^flags\s*:\s*(.*)$", text, re.M) or re.search(r"^Features\s*:\s*(.*)$", text, re.M)
    flags = set(m.group(1).split()) if m else set()
    m = re.search(r"^model name\s*:\s*(.*)$", text, re.M)
    cpu = m.group(1).strip() if m else cpu
arch = platform.machine()
if arch in ("aarch64", "arm64"):
    klass = "arm64"
elif "avx512f" in flags:
    klass = "x86-avx512"
elif "avx2" in flags:
    klass = "x86-avx2"
else:
    klass = "x86-no-avx2"
def first(cmd):
    try:
        r = subprocess.run(cmd, capture_output=True, text=True)
        return (r.stdout + r.stderr).strip().splitlines()[0]
    except (OSError, IndexError):
        return "unknown"
hc_log = out / "gatk-fastest" / "HaplotypeCaller.log"
pairhmm = []
if hc_log.exists():
    pairhmm = [l.split(" - ", 1)[-1].strip() for l in hc_log.read_text().splitlines()
               if re.search(r"PairHMM|IntelPairHmm|AVX-512|FTZ", l)
               and not re.search(r"SmithWaterman|compute time", l)][:6]
host = {
    "class": klass, "arch": arch, "cpu": cpu,
    "flags": sorted(f for f in flags if re.match(r"(avx|fma|sse4|f16c|bmi|asimd|sve)", f)),
    "glibc": first(["getconf", "GNU_LIBC_VERSION"]),
    "java": first(["java", "-version"]),
    "pairhmm": "; ".join(pairhmm),
    "port_commit": commit,
    "runner": os.environ.get("RUNNER_NAME", ""),
    "image": os.environ.get("ImageOS", "") + " " + os.environ.get("ImageVersion", ""),
}
(out / "host.json").write_text(json.dumps(host, indent=1) + "\n")
print(json.dumps(host, indent=1))
