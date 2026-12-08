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

The first run was local, on 2026-12-08, on Apple silicon under emulation, so it is a smoke test.
It used the upstream heads gatk `99963319154d`, htsjdk `c406c4705cfe` and picard `40c3e2b56197`.
Since the pins, GATK has 13 commits, htsjdk 161 and Picard 3.

- **GATK master with htsjdk and Picard at their pins**: 71 suites replayed (the ones the 13 GATK
  commits touch: pileups, the locus iterator, read orientation, HaplotypeCaller, Mutect2), 60
  reproduce 4.7.0.0. Ten diverge. An eleventh, `hc-pdhmm`, failed once and passed on two retries,
  which is why a divergence is now confirmed before it is bisected.
- **All three heads**: of the first 54 suites replayed, 35 fail. Every suite that opens a
  reference FASTA stops on `NoSuchFieldError: REFERENCE_FASTA`: GATK's classes, compiled against
  htsjdk 5.0.0, do not run on htsjdk master. The run was stopped there, because it costs about
  three hours under emulation.
- **4.7.0.0 rebuilt from source** with `-DversionOverride=4.7.0.0` reproduces all 8 suites
  bisected below, so the source build stands in for the release zip.

The 8 suites bisected, each to a single commit (`candidates: 1`):

| upstream commit | suites it moves |
|---|---|
| gatk `6274dc38` Gentle refactoring of ActivityProfile code and new somatic ActivityProfile for Mutect2 | `hc-alleles`, `hc-debug-outputs`, `mutect2-end-to-end` |
| gatk `aa9a8076` LearnReadOrientationModel loads tables for one ref context at a time | `collect-f1r2-counts`, `learn-read-orientation-model` |
| gatk `8caefa10` Mutect2 WDL runs ModelSegments | `pileup-summary` (the dump no longer compiles: a `List<File>` became `List<Path>`) |
| htsjdk `6a3fcd30` Migrate from java.io.File to java.nio.file.Path (6.0.0) | `referencecontext`, `hc-pdhmm` |

The bisection built 16 states (10 GATK builds, 7 htsjdk builds; states are shared between suites)
in about two hours, on a machine shared with other jobs. A new culprit costs one night's report job
about that much.
The dry-run report for these results would open the four issues above, plus one for the 38
divergences this run did not bisect. The nightly job bisects all of them.
