# The port against x86-64 GATK

The port takes `Math.log`, `exp`, `pow`, `log10`, `log1p` and `expm1` from FDLIBM on every target.
Its output therefore equals GATK on arm64, where HotSpot's `Math` is `StrictMath`. It can differ
from GATK on x86-64, where HotSpot uses its own intrinsics. There are two more differences on
x86-64:

- GATK's default `--pair-hmm-implementation FASTEST_AVAILABLE` loads Intel GKL's AVX PairHMM. The
  port runs the Java LOGLESS_CACHING kernel.
- GKL 0.9.1's AVX-512 and AVX2 kernels give different bits, because the AVX-512 kernel is compiled
  with FMA contraction. GKL's `initNative` also sets FTZ in MXCSR on the calling thread, and leaves
  it set for GATK's Java code on that thread.

So x86 GATK's own output depends on the CPU it runs on.

`.github/workflows/x86-validation.yml` measures how far apart the two are, on real runners. A push
to any `validation/**` branch starts it.

## What runs

- **Input.** NA12878 from 1000 Genomes high coverage (ERR3239334, GRCh38), chr20:10,000,001-14,000,000:
  961,119 reads, with the Broad's GRCh38 VQSR resources cut to the same region.
  `tools/validation/fetch-data.sh` takes these files from the draft release `validation-data-v1`
  and checks them against `tools/validation/data.sha256`.
- **Pipeline** (`tools/validation/pipeline.sh`):
  1. HaplotypeCaller `-ERC GVCF`
  2. GenotypeGVCFs with dbSNP
  3. VariantRecalibrator INDEL (4 Gaussians) and SNP (6), with the annotations, tranches and
     priors of the Broad's JointGenotyping WDL
  4. ApplyVQSR INDEL at 99.0, then SNP at 99.7
- **Sides, per runner.**
  - **GATK 4.7.0.0.** On x86-64 it runs in `broadinstitute/gatk:4.7.0.0`, pinned by digest (glibc
    2.35, Java 17), at FASTEST_AVAILABLE and at LOGLESS_CACHING. On arm64 it runs from the release
    zip on Temurin 17.
  - **The port, chained:** each step reads the port's own output of the step before.
  - **The port, step-level:** each step after HaplotypeCaller reads GATK's output of the step
    before. This separates a difference made by a step from a difference it inherited.
  - **The port with GKL's kernels emulated** (`port-avx2`, `port-avx512`), when the tree carries
    `tools/gkl-pairhmm`: HaplotypeCaller with `--pair-hmm-implementation AVX_LOGLESS_CACHING` and
    `GATK_RS_GKL_PAIRHMM=avx2|avx512`, compared with GATK at FASTEST_AVAILABLE.
- **GKL's kernels, pair by pair.** On the same trees, each x86-64 job runs GKL's own AVX2 and, on
  an AVX-512 host, AVX-512 kernels through their JNI entry points (`tools/gkl-pairhmm/oracle.sh`),
  single and double precision, and checks the port's emulation against them.
- **GKL's PDHMM, call by call.** Where the tree carries `tools/gkl-pdhmm`, each x86-64 job runs
  GKL's PDHMM kernels (scalar, AVX2 and, on an AVX-512 host, AVX-512), with and without MXCSR.FTZ,
  through their JNI entry points inside the Broad image (`tools/gkl-pdhmm/oracle.sh`), and checks
  `crates/gatk-engine/tests/gkl_pdhmm.rs` against them. An AVX-512 host writes GKL's own avx512
  digests (`out/<job>/gkl/pdhmm/avx512*.digests`), which replace the port-blessed ones.
- **glibc's log10.** Each job hashes glibc's `log10f` over every positive normal float and `log10`
  over 2^26 sampled doubles, on the runner and inside the Broad image, and compares the hashes
  with the port's libm (`tools/gkl-pairhmm/logchk.c`). glibc 2.41 and later ship a correctly
  rounded `log10f`, so the result is recorded per host (the hosts table's "glibc log10" column),
  not gated.
- **Memory.** Every port step runs under `tools/validation/rss_guard.py` (12 GiB, `MEM_LIMIT_GIB`),
  which kills the process tree and fails the step; GATK runs in a container with `--memory 12g`.
- **Hosts.** Four x86-64 jobs and one arm64 job. Each job records its CPU model and flags, glibc,
  Java and GKL's own log lines in `host.json`, and is classed as `x86-avx512`, `x86-avx2` or
  `arm64`. GitHub's x86 fleet mixes AMD EPYC 7763 (no AVX-512) with Intel Xeon (AVX-512), and no
  switch makes GKL choose its AVX2 kernel on an AVX-512 host, so the report has a column for each
  class the run happened to get. A FASTEST_AVAILABLE run on an AVX2 host that did not load GKL's
  AVX kernel fails the job: it would not have measured what it claims to.
- **Comparison.** `tools/validation/vcfdiff.py` matches records on CHROM, POS, REF and ALT, then
  reports:
  - sites present on one side only;
  - genotypes (GT) that differ;
  - for every field (QUAL, each INFO key, each FORMAT key, element by element for PL and AD), the
    number of records where the field differs and the largest absolute difference;
  - for tranches files, a cell-by-cell comparison.

  `tools/validation/matrix.py` writes the whole matrix. It covers the port against each GATK side
  on the same host, chained and step-level, plus three controls:
  - GATK FASTEST_AVAILABLE against GATK LOGLESS_CACHING;
  - x86 GATK against arm64 GATK;
  - the port on every host against the port on every other host, which must be zero.

## Results

No run on real x86-64 runners has completed yet. This section takes the numbers from the
workflow's `validation-report` artefact once the runs are in: `validation/x86-run-1` (the port at
main, without GKL emulation) and `validation/x86-run-2` (with `perf/gkl-pairhmm` merged).

The pipeline itself was checked locally, natively on Apple silicon: GATK 4.7.0.0 on Java 17 and the
port at `def4ccf6` (main at `dfed1779`), built with Rust 1.98.0. The stages produced:

| stage | records | records that differ |
|---|---:|---:|
| GVCF | 636,374 | 0 |
| GenotypeGVCFs | 6,474 | 0 |
| INDEL recal | 1,258 | 0 |
| SNP recal | 5,216 | 0 |
| final | 6,474 | 0 |

The tranches files were identical too, and the step-level run gave the same result. This is the
arm64 column only.

The port measured here takes `log10` from FDLIBM but still calls the host libm for some `exp`,
`ln` and `pow` sites. Every report names the port commit it measured, so it can be re-run on the
fdlibm-everywhere change once that lands.
