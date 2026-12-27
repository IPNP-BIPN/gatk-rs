#!/usr/bin/env python3
"""The prover of the limits says `not proven` of a witness that shows nothing. No GATK here: its two runs are made up.

    python3 tools/reports/check_prove_limits.py
"""

import contextlib
import io
import json
import subprocess
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / "tools" / "reports"), str(REPO / "tools" / "coverage")]
import prove_limits  # noqa: E402
import run_array  # noqa: E402

REFUSED = "12:00:0{}.000 ERROR Executor - Exception in task 0.0 in stage 0.0 (TID 0)"
REAL_RUN = subprocess.run
prove_limits.time = SimpleNamespace(sleep=lambda _: None)  # made-up runs need no second between them


def proven(witness, rule, code, stderr="", files=None, cpu=""):
    """Whether `rule` ends proven by a witness whose runs write `files` and `stderr`, `{}` being the run's number."""
    count = [0]

    def run(command, **options):
        out = next((a.rsplit(":", 1)[0] for a in command if str(a).endswith(":/work/out")), None)
        if out is None:
            return REAL_RUN(command, **options)
        count[0] += 1
        for name, text in (files or {}).items():
            (Path(out) / name).write_text(text.format(count[0]))
        return SimpleNamespace(returncode=code, stdout="", stderr=stderr.format(count[0]))

    with tempfile.TemporaryDirectory() as tmp:
        prove_limits.LIMITS = Path(tmp) / "limits.json"
        prove_limits.LIMITS.write_text(json.dumps({"limits": [
            {"id": "x", "tools": [], "rules": [f"run_array:{rule}"], "witness": [witness]}]}))
        run_array.build_fixtures = lambda workdir: workdir.mkdir(parents=True, exist_ok=True) or workdir
        prove_limits.host = lambda: {"cpu": cpu}
        subprocess.run = run
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                return prove_limits.main([]) == 0
        finally:
            subprocess.run = REAL_RUN


refusal, output = {"tool": "PileupSpark", "row": 2, "exit": 3}, {"tool": "ReferenceBlockConcordance", "row": 0}
started = {"x.txt": "# Started on: {}\n"}
by_cpu, one = {**output, "by_cpu": {"Intel": "on: 1\n", "AMD": "on: 2\n"}}, {"x.txt": "# Started on: 1\n"}
cases = [
    ("a refusal whose clock moves", True, proven(refusal, "error-log-time", 3, REFUSED)),
    ("an output whose date moves", True, proven(output, "start-time", 0, files=started)),
    ("a rule that fires and changes nothing", False, proven(refusal, "error-spark-task", 3, REFUSED)),
    ("a run that did not end as expected", False, proven({**refusal, "exit": 0}, "error-log-time", 3, REFUSED)),
    ("two equal refusals", False, proven(output, "start-time", 1, "Exception: Cannot read a.bam")),
    ("a date that does not move", False, proven(output, "start-time", 0, files={"x.txt": "# Started on: 1\n"})),
    ("an answer that moves past the rule", False, proven(output, "start-time", 0, files={**started, "y.txt": "{}"})),
    ("what this vendor's CPUs print", True, proven(by_cpu, "start-time", 0, files=one, cpu="INTEL(R) XEON(R)")),
    ("what another vendor's print", False, proven(by_cpu, "start-time", 0, files=one, cpu="AMD EPYC 7763")),
    ("a CPU of neither vendor", False, proven(by_cpu, "start-time", 0, files=one, cpu="arm")),
]
wrong = [f"{what}: said {'proven' if said else 'not proven'}" for what, expected, said in cases if said != expected]
print("\n".join(wrong) or f"{len(cases)} made-up witnesses judged as they should be")
sys.exit(bool(wrong))
