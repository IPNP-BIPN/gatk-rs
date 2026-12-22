# Upstream drift

Every golden in this repository was produced by GATK 4.7.0.0, with the Picard 3.5.0 and htsjdk
5.0.0 it bundles. GATK keeps moving after that, so the port would drift away from GATK if nobody
checked again. This tool does the check every night and reports what has moved, so nobody has to
look by hand.

`.github/workflows/upstream-drift.yml` runs it at 03:17 UTC:

1. **head**: builds two oracles. `gatk-head` is GATK from `broadinstitute/gatk`'s default branch
   with the htsjdk and Picard it pins, which is what GATK ships. `head` also lays htsjdk's and
   Picard's default branches over its `htsjdk/` and `picard/` classes. Each jar goes in the pinned
   oracle image (`Dockerfile` here, `FROM gatk-rs-oracle:4.7.0.0`). The jar is built with
   `-DversionOverride=4.7.0.0`. Without it every golden would differ on the version string in its
   `@PG` or `##GATKCommandLine` line. Its entries are put in the released jar's order: Barclay finds
   the read filters in a jar's own order and declares and prints them in it, so a jar rebuilt from the
   very same source gave other declarations and another usage text (gatk-rs issue 1808).
2. **replay**: runs every suite of `tools/conformance/manifest.json` against both oracles, using
   `run_suite.py --oracle-image`, in 8 shards each. A divergence of `head` counts only where
   `gatk-head` still agrees with 4.7.0.0: a dependency head that breaks GATK (it happens, see
   below) then cannot hide GATK's own changes. It also runs the critical-path covering arrays
   against 4.7.0.0 and `gatk-head` with `run_array.py` (`GATK_RS_ORACLE_IMAGE`), both over one set
   of inputs made by 4.7.0.0, and compares the two corpora row by row. Suites pinned to another image (the Broad's, for R) are left out: they
   cannot follow upstream.
3. **report**: for each divergence that no open issue holds yet, bisects over one sequence of
   commits: GATK's commits since 4.7.0.0, then htsjdk's since 5.0.0 with GATK at its head, then
   Picard's since 3.5.0. A `gatk-head` divergence is searched among the GATK commits, a `head`
   one among the others. Each is first replayed again at its head, so a flake is not bisected, and
   at its good end, so an old failure is not blamed on a commit. Suites that fail on the same
   exception line are searched once, through the first of them. The search has a budget of 260
   minutes; what it leaves gets no issue and is searched the next night. Each culprit commit gets
   one issue labelled `upstream-drift`, listing every suite and array it moves. When a later culprit-free run replays all of an issue's checks and finds none of them
   diverging, the issue is closed.

An issue names an upstream commit as a SHA and a subject in a code span. It never uses a link or
a `#number`, so a nightly job never posts cross-references on another project's pull requests.

A divergence measures upstream: it is not a failure of the port. When one appears, decide whether
the port should follow, write the decision in the issue and close it with the label
`drift-decided`. The checks it lists are then left alone until the pins move: the decision was
taken at those pins, which the issue's body names.

A download the network refuses is not a commit that does not build: the search stops there and
goes on the next night. The clones are full ones for the same reason. With blobs fetched on demand,
GitHub answered 403 in the middle of a night and 219 checks were reported as an "unbuildable
range" (gatk-rs issue 1807).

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

The cache then held 16 state jars, built from 10 GATK and 7 htsjdk builds; that count includes
the head and replay legs, not only the bisection. The wall clock is not a usable figure: the
machine was shared, and Docker was restarted in the middle.

That run had one oracle and one search per suite. Two things in the design above come from it:
the `gatk-head` oracle, because the htsjdk break masked every reference suite, and the one search
per shared exception line, because those 35 suites would have cost 35 searches for one commit.
The first nightly run on x86 is the measurement of the real cost.
