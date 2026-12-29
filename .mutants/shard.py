"""shard.py K: the K-th line of shards.json, run in place. Memory is held to 12 GB."""
import json, os, subprocess, sys
one = json.load(open(".mutants/shards.json"))[int(sys.argv[1])]
every = [l.rstrip("\n") for l in open(".mutants/all.txt")]; picked = set(one["mutants"])
os.makedirs("out/mutants.out"); open("out/mutants.out/caught.txt", "w").writelines(n + "\n" for n in every if n not in picked)
subprocess.run(["rustc", "--version"], check=True)  # installs what rust-toolchain.toml asks for, once
real = subprocess.run(["rustup", "which", "cargo"], capture_output=True, text=True, check=True).stdout.strip()
tests = lambda names: " ".join("--test " + n for n in names)
own = dict(PATH=os.path.dirname(real) + ":" + os.environ["PATH"], HOME=os.environ["HOME"], REAL_CARGO=real, CARGO=os.path.abspath(".mutants/cargo-tests"), OUT=os.path.abspath("out"),
           MUT_NEAR="--lib " + tests(one["near"]), MUT_REST=tests(one["rest"]), RUST_TEST_THREADS="4",
           **{f"CARGO_PROFILE_{p}_{k}": v for p in ("DEV", "TEST") for k, v in (("OVERFLOW_CHECKS", "false"), ("OPT_LEVEL", "1"), ("DEBUG", "0"))})
# sudo drops some of the environment, so each variable is given again below it.
code = subprocess.run(["sudo", "-E", "systemd-run", "--scope", "-q", "-p", "MemoryMax=12G", "-p", "MemorySwapMax=0", f"--uid={os.getuid()}",
    "env", *(f"{k}={v}" for k, v in own.items()), "cargo-mutants", "mutants", "--in-place", "--iterate", "--in-diff", ".mutants/prB.diff",
    "--timeout", "9000", "--build-timeout", "1800", "--colors", "never", "-o", "out"]).returncode
print("cargo-mutants ended with", code); subprocess.run(["df", "-h", "."])
sys.exit(0 if code in (0, 2, 3) and os.path.exists("out/runs.log") else 1)
