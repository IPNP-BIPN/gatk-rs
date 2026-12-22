# gatk-native: the Rust kernels inside Java GATK

`crates/gatk-native` is a JNI library, `libgatk_native`. It lets Java GATK, Spark included, run five of
the gatk-rs kernels without changing anything else:

| kernel | Java seam | how GATK selects it |
|---|---|---|
| PairHMM | `PairHMMNativeBinding` (gatk-native-bindings) | `--pair-hmm-implementation RUST` |
| Smith-Waterman | `SWAlignerNativeBinding` | `--smith-waterman RUST` |
| BGZF deflate / inflate | htsjdk `DeflaterFactory` / `InflaterFactory` | `--use-rust-deflater`, `--use-rust-inflater` |
| BWA-MEM | `BwaMemIndex`'s JNI symbols, loaded from `LIBBWA_PATH` | `--use-rust-bwa` |
| fermi-lite | `FermiLiteAssembler`'s JNI symbols, loaded from `LIBFML_PATH` | `--use-rust-fermi-lite` |

The `java/` directory builds the `io.github.ipnp-bipn:gatk-rs-native` jar. It holds the small Java classes
for the first three rows, plus the library for linux-x86_64, linux-aarch64 and macos-aarch64.
`.github/workflows/gatk-native.yml` builds and tests each platform and assembles the jar. The Linux
libraries are built on glibc 2.31.

## What is identical to what

Identical means the same bytes once decompressed.

- **Deflate.** `deflate_gkl` writes IntelDeflater's bytes at every level on any CPU.
- **Inflate.** Decompressed output is the same as the JDK's.
- **Smith-Waterman.** It passes the whole Java `SmithWatermanAlignerAbstractUnitTest` suite.
- **PairHMM.**
  - It gives the same bits as Java `LOGLESS_CACHING`, which works in double precision.
  - It does not give the bits of GKL's AVX kernel, which works in single precision first. #1662 ports that kernel.
  - Until then, the GATK integration tests whose expected output came from AVX need GKL.
- **BWA-MEM and fermi-lite.** GATK's BwaSpark and FindBreakpointEvidenceSpark tests reproduce their expected output with the Rust kernels.

## Known limits

- **BWA-MEM index.** `bwa-mem4` loads its index from files, so the library writes the image's FM-index out as those files, once per JVM and image, in a temporary directory: about 1.6 bytes a base of both strands.
- **BWA-MEM options.** `mem_opt_t` fields that `bwa mem` cannot express are refused with an exception, not ignored: `XA_drop_ratio`, `mask_level_redun` and `max_ins`.
- **fermi-lite options.** Only the defaults and the "clean" flag are supported.
- **Deflater on a Spark cluster.** GATK sets the deflater only on the driver. This is true of GKL as well: on a cluster, executors use the JDK deflater.

## Java PR

- **Branch.** `rust-native-kernels`, in the `gatk/` clone's worktree `gatk-rust-native`, based on upstream `master`. It has not been opened or pushed. Opening it is Benjamin's call.
- **CI.** The companion branch `rust-native-kernels-ci` maps every `FASTEST_AVAILABLE` kernel to `RUST`. It runs GATK's own test partitions and a standalone Spark cluster job. It is CI only and not part of the PR.
- **Upstream contribution.** The kernels themselves are not proposed to GKL. They are Rust, and the gain comes from carrying the gatk-rs ports into Java GATK. The Java change is the opt-in seam.
