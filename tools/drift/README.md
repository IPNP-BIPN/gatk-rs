# Upstream drift

Every golden in this repository was produced by GATK 4.7.0.0, with the Picard 3.5.0 and htsjdk
5.0.0 it bundles. GATK keeps moving after that, so the port would drift away from GATK if nobody
checked again. This tool does the check every night and reports what has moved, so nobody has to
look by hand.

`.github/workflows/upstream-drift.yml` runs it at 03:17 UTC:

1. **head**: builds GATK from `broadinstitute/gatk`'s default branch, lays htsjdk's and Picard's
   default branches over its `htsjdk/` and `picard/` classes, and wraps the jar in the pinned
   oracle image (`Dockerfile` here, `FROM gatk-rs-oracle:4.7.0.0`). The jar is built with
   `-DversionOverride=4.7.0.0`. Without it every golden would differ on the version string in its
   `@PG` or `##GATKCommandLine` line.
2. **replay**: runs every suite of `tools/conformance/manifest.json` against that image, using
   `run_suite.py --oracle-image`, in 8 shards. It also runs the critical-path covering arrays
   against both oracles with `run_array.py` (`GATK_RS_ORACLE_IMAGE`) and compares the two
   corpora row by row. Suites pinned to another image (the Broad's, for R) are left out: they
   cannot follow upstream.
3. **report**: for each divergence that no open issue holds yet, bisects over one sequence of
   commits: GATK's commits since 4.7.0.0, then htsjdk's since 5.0.0 with GATK at its head, then
   Picard's since 3.5.0. It checks first that the divergence is not there at the pins. Each
   culprit commit gets one issue labelled `upstream-drift`, listing every suite and array it
   moves. When a later culprit-free run replays all of an issue's checks and finds none of them
   diverging, the issue is closed.

An issue names an upstream commit as a SHA and a subject in a code span. It never uses a link or
a `#number`, so a nightly job never posts cross-references on another project's pull requests.

A divergence measures upstream: it is not a failure of the port. When one appears, decide whether
the port should follow, then record the decision in the issue.

## Locally

```sh
export JAVA_HOME=/path/to/jdk17          # GATK, htsjdk and Picard build with 17
python3 tools/drift/drift.py commits     # what has landed since the pins
python3 tools/drift/drift.py jar --state head --out /tmp/head.jar
python3 tools/drift/drift.py image --jar /tmp/head.jar --tag gatk-rs-drift:head
python3 tools/drift/drift.py replay --image gatk-rs-drift:head --suites "pair-hmm apply-bqsr" --out /tmp/r.json
python3 tools/drift/drift.py report --results /tmp/r.json --dry-run
python3 tools/drift/test_drift.py        # the search, the overlay and the report, without Docker
```

`--state` also takes `pins` or `gatk=<sha>,htsjdk=<sha>,picard=<sha>`, which is the line an issue
quotes to reproduce its culprit. On Apple silicon the image runs under emulation. That run is a
smoke test: the measurement is the x86 run in CI (docs/x86-validation.md).

## Measured

See the pull request that added this tool for the first local run, and the workflow's job summary
for every run after it.
