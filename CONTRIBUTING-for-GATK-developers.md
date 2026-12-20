# Contributing, for GATK developers

You know the Java. This page explains how to find the Rust code that ports a Java class, change
it, and prove that the result is still the same as GATK's. You can read every step without
knowing Rust. [docs/COMMENTING.md](docs/COMMENTING.md) explains the few Rust idioms the code
relies on.

**What counts as proof.** The goldens come from GATK 4.7.0.0, run in a pinned `linux/amd64`
container on real x86-64 CI runners. A local run on another machine is only a smoke test. The
proof is CI on your pull request.

You need: Rust (the version is in `rust-toolchain.toml`), Python 3, and Docker. Docker is only
needed for the last step.

## 1. Find the Rust for a class

Open [docs/traceability.md](docs/traceability.md), or search
[docs/traceability.json](docs/traceability.json) for the fully qualified name:

```sh
python3 -c "import json; print(json.dumps(json.load(open('docs/traceability.json'))['classes']\
['org.broadinstitute.hellbender.utils.recalibration.BaseRecalibrationEngine'], indent=1))"
```

`modules` lists the Rust files that cite the class, strongest citation first. `header` means the
file says in its first lines that it ports this class. `suites` lists the conformance suites that
exercise the class. When a class is listed as unmapped, nothing ports it yet.

Every Rust file starts by naming the Java class and version it ports. Every function names the
Java method it ports. Search for the method name in the file:

```sh
grep -n "calculateIsSNPOrIndel" crates/gatk-engine/src/base_recalibration_engine.rs
```

## 2. Find the tests that hold it

A suite has three parts:

- a Java dump, which runs GATK and prints its answers;
- a golden, the dump's committed output;
- a Rust test, which reads the golden and checks the port against it.

`tools/conformance/manifest.json` names the first two. A search finds the third:

```sh
python3 tools/conformance/run_suite.py --list | grep recal
grep -rl --include='*.rs' base_recalibration_engine.txt crates
```

## 3. Change it, and run the Rust tests

Write the test first. If GATK already has an answer for the case, add a row to the Java dump, so
the golden carries GATK's own answer. If the case cannot be put in a golden, add a Rust unit test
whose expected value you got by running GATK. Then change the code and run the crate's tests:

```sh
cargo test -p gatk-engine --test base_recalibration_engine
```

## 4. Prove parity against GATK

This step regenerates the golden from GATK inside the pinned container and compares it with the
committed one, the same way CI does:

```sh
docker build --platform linux/amd64 -t gatk-rs-oracle:4.7.0.0 tools/oracle   # once, ~5 min
python3 tools/conformance/run_suite.py --suites base-recalibration-engine
```

If you changed the dump, the new golden must come from CI, not from your machine. Open the pull
request: the oracle job uploads a `candidate-goldens-<suites>` artefact, and that file is the
one you commit.

## 5. Check that the tests can tell

A test that passes whatever the code does proves nothing.
[cargo-mutants](docs/mutants.md) plants one bug at a time and reports each bug that no test
catches:

```sh
cargo mutants -p gatk-engine -f crates/gatk-engine/src/base_recalibration_engine.rs \
  -- --lib --test base_recalibration_engine
```

## 6. Open the pull request

- Say which Java class and method you ported or changed, and at which GATK version.
- If you changed a golden, link the CI run that produced it.
- If what you found is a bug in GATK too, fix it in GATK first, with a Java test, and link that
  pull request.
- `python3 tools/traceability/generate.py` refreshes the map when you add or move a module.

GATK itself keeps moving. A nightly job replays every suite against GATK's default branch and
opens an `upstream-drift` issue for each upstream commit that changes an answer
([tools/drift/README.md](tools/drift/README.md)).
