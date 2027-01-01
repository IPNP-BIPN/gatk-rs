# gatk-rs

A reimplementation in Rust of the Broad Institute's [GATK](https://github.com/broadinstitute/gatk).
The reference it is checked against is **GATK 4.7.0.0**, with Picard 3.5.0, htsjdk 5.0.0 and Intel
GKL 0.9.1 underneath. The `gatk-rs` binary takes GATK's tool names and arguments, and its outputs are
meant to have the same content as GATK's: the same records, headers and metrics once decompressed.
Compressed BGZF and BAM bytes may differ.

> **This is not the official GATK.** It is an independent reimplementation, not affiliated
> with or endorsed by the Broad Institute.
>
> **Experimental.** Not for production or clinical use: for that, use the official
> [GATK](https://github.com/broadinstitute/gatk). Matching GATK's output on this project's
> conformance suites is not validation on real data. Please report problems with this port here, not
> to the GATK maintainers, who did not write it and cannot support it.

## State

- **Tools.** The reference's inventory has 312 documented tools.
  - `gatk-rs` runs 208 of them itself: the 191 GATK tools and 17 of the Picard tools GATK bundles.
  - The other 104 bundled Picard tools run through [picard-rs](https://github.com/IPNP-BIPN/picard-rs)'s
    binaries, which `gatk-rs` finds beside itself or on `PATH`.
  - GATK's 20 `Example*` tools are not ported.
- **Evidence.** All 312 tools are oracle-backed ([docs/STATUS.md](docs/STATUS.md)). The tools
  `gatk-rs` runs itself are covered by this repository's 366 conformance suites (371 cases); the
  Picard tools by picard-rs's suites.
  - On every CI run, each suite's golden is regenerated in a pinned GATK 4.7.0.0 container on
    x86-64 and compared with the committed one, and the port's output is compared with the golden.
  - [docs/VALIDATION.md](docs/VALIDATION.md) has the counts per tool.
  - [docs/reference-version.md](docs/reference-version.md) gives the version each piece of
    evidence is checked against, and what still has to be regenerated.
- **What a suite does not reach.** Some argument combinations are refused with
  `gatk_rs::PortLimitation` (exit status 3) and are not answered differently. Some outputs of the
  reference are not stable from run to run. Both lists are in [docs/known-limits.md](docs/known-limits.md).
- **Floating point.** The port takes `Math.log10` from FDLIBM on every platform, which is what
  HotSpot's `Math` gives on arm64. Its output therefore matches arm64 GATK. It can differ from
  x86-64 GATK in last digits:
  - x86-64 HotSpot uses its own `Math` intrinsics;
  - GATK's default PairHMM there is Intel GKL's AVX kernel, while the port carries only the Java
    LOGLESS_CACHING kernel.

  Some `exp`, `ln` and `pow` call sites still use the platform's libm.
  [docs/x86-validation.md](docs/x86-validation.md) measures the difference on a real input. On
  NA12878 chr20:10-14 Mb, run natively on arm64 through HaplotypeCaller, GenotypeGVCFs and VQSR,
  the port's output equals GATK 4.7.0.0's at every step. The x86-64 numbers come from that
  workflow's runs.
- **No releases yet.** The release workflow and its checklist are in [docs/release.md](docs/release.md).

## Install

**From a release** (once one is published): download one archive per platform, for Linux x86-64,
Linux arm64 or macOS arm64, each with its `.sha256`. The release notes give the commands.
- The Linux binaries need glibc 2.17 or later.
- Any x86-64 CPU works: the binary is built without `target-cpu=native` and tested on QEMU's
  baseline `qemu64`.

**From source**, with Rust **1.98.0** exactly. `rust-toolchain.toml` pins it; rustc 1.99 and 1.100
miscompile a release build.

```bash
cargo build --profile dist -p gatk-cli     # target/dist/gatk-rs
```

**Docker:** `docker build -f packaging/Dockerfile -t gatk-rs .` builds an image with `gatk-rs` and
picard-rs's Picard tools on `PATH`; `--build-arg GATK_ALIAS=1` adds `gatk` as a symlink to it.

**R, optional, for the plots:** PlotDenoisedCopyRatios, PlotModeledSegments, AlleleFrequencyQC,
`--chart`, `--produce-plot` and AnalyzeCovariates `--plots-report-file` draw with `Rscript` and two
packages, ggplot2 and cowplot. When one is missing, the first plot installs it into your R library
(`R_LIBS_USER`) from a dated Posit Package Manager snapshot, so every machine gets the same
versions; set `GATK_RS_NO_R_INSTALL=1` to turn that off (offline or locked-down hosts). If R is
absent or the install fails, a tool whose output is a plot refuses with what to install, and any
other tool writes everything else and skips its plot with a warning (`docs/plots.md`). The Docker
image has both packages, so it never installs.

```bash
Rscript -e 'install.packages(c("ggplot2", "cowplot"))'
```

**MUMmer 4, optional:** CompareReferences `--base-comparison FULL_ALIGNMENT` runs its `nucmer`,
`delta-filter` and `show-snps` from the `PATH`, and refuses with what to install without them
(`conda install -c bioconda mummer4`, or `brew install mummer`). The Docker image does not have them.

**Bioconda:** a draft recipe is in `packaging/bioconda/`. It has not been submitted.

The crates are not on crates.io: htsjdk-rs, bwa-mem4 and fgkl are git dependencies pinned by
revision.

## Usage

```bash
gatk-rs HaplotypeCaller -R ref.fasta -I sample.bam -O sample.g.vcf.gz -ERC GVCF
gatk-rs --java-options "-Xmx4g" GenotypeGVCFs -R ref.fasta -V sample.g.vcf.gz -O sample.vcf.gz
```

The binary is deliberately not called `gatk`. Running it under that name, for a pipeline that calls
`gatk`, is an explicit opt-in: a symlink (`ln -s gatk-rs gatk`), the Docker build argument above, or
the `gatk-rs-as-gatk` Bioconda package.

The launcher's own options, such as `--java-options` and `--spark-runner`, are accepted and
ignored, with a note on stderr. There is no JVM, and no memory cap.

[docs/drop-in.md](docs/drop-in.md) covers replacing `gatk` in a WDL or Cromwell/Terra pipeline:
what is the same, what is refused, and inputs on `gs://`. That last one is not read; Cromwell
localizes inputs to local files before a task runs.

## How a result is checked

- **Goldens.** They come from the reference itself: GATK 4.7.0.0's release zip in a
  digest-pinned `linux/amd64` container on JDK 17, run only on real x86-64 CI runners. The
  container asserts during its build which native libraries load.
- **Covering arrays.** Over each tool's arguments, t-wise covering arrays (t=2, and t=3 on the
  critical path) are run against the reference and the port. A coverage-guided differential
  fuzzer adds cases the arrays miss.
- **What may differ.** A field that may legitimately differ, such as a command line, a date or an
  identity hash, is masked by a rule the suite declares. Whatever is masked is listed per suite in
  [docs/VALIDATION.md](docs/VALIDATION.md).

## The three repositories

| Repo | Ports | Depends on |
|---|---|---|
| [htsjdk-rs](https://github.com/IPNP-BIPN/htsjdk-rs) | htsjdk 5.0.0 | (none) |
| [picard-rs](https://github.com/IPNP-BIPN/picard-rs) | Picard 3.5.0 | `htsjdk-rs` |
| `gatk-rs` | GATK 4.7.0.0 | `htsjdk-rs`; picard-rs's binaries at run time |

This started from [broadinstitute/gatk#9384](https://github.com/broadinstitute/gatk/pull/9384)
(native Apple silicon support for GATK). That work found that GATK's callers give results that
are the same biologically but not bit for bit across CPU architectures: Java's
`Math.log/exp/pow` differ by about 1 ULP between them, and only `StrictMath` is portable.

[riker](https://github.com/fulcrumgenomics/riker) is an independent Rust reimplementation of
Picard's QC tools aiming at functional equivalence. This programme aims at the same outputs as the
existing tools, bugs included. It is checked against Picard itself and never ports from riker.

## Citing

The methods are GATK's, so cite GATK, not this repository. In your methods, say that you ran
gatk-rs and which GATK version it reproduces (4.7.0.0), so readers can tell the two apart.

- McKenna A, et al. The Genome Analysis Toolkit: a MapReduce framework for analyzing
  next-generation DNA sequencing data. *Genome Research* 20:1297-1303 (2010).
  [doi:10.1101/gr.107524.110](https://doi.org/10.1101/gr.107524.110)
- DePristo MA, et al. A framework for variation discovery and genotyping using next-generation DNA
  sequencing data. *Nature Genetics* 43:491-498 (2011).
  [doi:10.1038/ng.806](https://doi.org/10.1038/ng.806)
- Van der Auwera GA, et al. From FastQ data to high-confidence variant calls: the Genome Analysis
  Toolkit best practices pipeline. *Current Protocols in Bioinformatics* 43 (2013).
  [doi:10.1002/0471250953.bi1110s43](https://doi.org/10.1002/0471250953.bi1110s43)
- For HaplotypeCaller and joint genotyping, also: Poplin R, et al. Scaling accurate genetic variant
  discovery to tens of thousands of samples. *bioRxiv* (2017).
  [doi:10.1101/201178](https://doi.org/10.1101/201178)

For the Picard tools, cite Picard as its maintainers ask: "Picard Toolkit." 2019. Broad Institute,
GitHub Repository. https://broadinstitute.github.io/picard/. The GATK team's own guidance is in
the [GATK FAQ](https://gatk.broadinstitute.org/hc/en-us/sections/360007226611-FAQ).

## License

Apache License 2.0, matching GATK (GATK is Apache 2.0, not BSD-3-Clause, whatever some third-party
descriptions say). See `LICENSE` and `NOTICE`. Code ported from other projects, among them ISA-L,
zlib, FDLIBM, Commons Math, LAPACK and numpy, is credited in `THIRD-PARTY-NOTICES`. htsjdk-rs and
picard-rs are MIT, matching their references.
