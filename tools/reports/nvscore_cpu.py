import re, subprocess, sys
from pathlib import Path
sys.path.insert(0, "tools/coverage")
import run_array, test_resources
gatk = Path(sys.argv[1]).resolve()
run_array.OFF = "nvscore-boundary"
steps = test_resources.steps_by_test()
one = next(i for tests in steps.values() for i in tests if i["id"] == "NVScoreVariantsIntegrationTest#test2DModel")
run_array.FIXTURES_DIR = str(gatk)
run_array.MOUNTS = ["-v", f"{test_resources.INPUTS}:{test_resources.INPUTS_MOUNT}:ro"]
real, work = subprocess.run, Path("/tmp/nvw"); work.mkdir(exist_ok=True)
for env in ("", "MKL_CBWR=COMPATIBLE", "MKL_CBWR=AVX2", "MKL_CBWR=AUTO", "MKL_CBWR=AVX2,STRICT", "MKL_DEBUG_CPU_TYPE=5", "MKL_ENABLE_INSTRUCTIONS=SSE4_2",
            "MKL_ENABLE_INSTRUCTIONS=AVX2", "MKL_NUM_THREADS=1", "MKL_NUM_THREADS=2", "MKL_NUM_THREADS=3", "OMP_NUM_THREADS=1", "MKL_VERBOSE=1"):
    def spy(command, **kwargs):
        if env and command[:2] == ["docker", "run"]:
            command = command[:2] + ["-e", env] + command[2:]
        return real(command, **kwargs)
    run_array.subprocess.run = spy
    code, text, _ = test_resources.run_reference(one, work, steps)
    run_array.subprocess.run = real
    print(env or "default", code, re.findall(r"20\t(?:110980|287637)\t.*?CNN_2D=([\d.]+)", text), re.findall(r"MKL_VERBOSE.*(?:Intel|oneMKL).*", text)[:1], flush=True)
