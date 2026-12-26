# Replacing gatk and picard in a WDL, Cromwell or Terra pipeline

The port takes GATK's tool names and arguments, so most WDL tasks need only a different image. This
page covers what is the same, what differs, and what is refused. Each refusal names itself; none
gives different output instead.

The behaviour described here is that of main once IPNP-BIPN/gatk-rs#1650 and #1651 and
IPNP-BIPN/picard-rs#544 are merged. Each section says which one it depends on.

## The image

`packaging/Dockerfile` builds an image with `gatk-rs` and picard-rs's 121 Picard tools on `PATH`, on
`debian:bookworm-slim`, with bash and R (ggplot2, cowplot) for the plots. It has no JVM or Python.

The binary is not called `gatk`, so that it never stands in for GATK by accident. A pipeline whose
tasks call `gatk` by name opts in when it builds the image, which adds `gatk` as a symlink to
`gatk-rs`; the tables below say `gatk` for that case:

```sh
docker build -f packaging/Dockerfile --build-arg GATK_ALIAS=1 -t gatk-rs-as-gatk .
```

Outside Docker the opt-in is the same symlink (`ln -s gatk-rs gatk`), or the `gatk-rs-as-gatk`
Bioconda package, which conflicts with `gatk4` so the two are never installed together.

Point a task's `runtime { docker: ... }` at it; in the Broad's WARP pipelines that is the
`gatk_docker` input. No image has been pushed to a registry yet, so for Terra you have to push it to
a registry your workspace can pull from.

## The command line

| what a task does | in gatk-rs |
|---|---|
| `gatk Tool --arg value ...` | the same tool names and arguments, parsed as GATK's Barclay parser parses them; an unknown argument is refused as GATK refuses it |
| `gatk --java-options "-Xmx6g ..." Tool ...` | accepted. `--java-options`, `--debug-port`, `--debug-suspend`, `--spark-runner`, `--spark-submit-command` and the `--` split are taken out as GATK's `gatk` script takes them out, with one note each on stderr. `--dry-run` prints the command and runs nothing (#1650) |
| `gatk MarkDuplicates ...`, or any of the 121 Picard tools GATK bundles | the same. 17 run inside `gatk`; the other 104 run picard-rs's binary of that name, found beside `gatk` or on `PATH` (#1651) |
| Picard arguments in GATK's style, `--INPUT x` / `-I x` | read, alongside `INPUT=x` (picard-rs#544) |
| `java -jar picard.jar Tool ...` | not this command. picard-rs's image and release carry a `picard` script: `picard Tool ...` drops `-X`/`-D` options with a note and runs the tool. A task that calls `java -jar` needs that one line changed |
| `--tmp-dir`, `--verbosity`, `--create-output-variant-index`, `--read-index` | accepted, as GATK's |

## What differs at run time

- **Memory.** There is no JVM heap and no `-Xmx`. The `memory` runtime attribute caps the
  container. A task that goes over it is killed by the backend's OOM killer, with no
  `OutOfMemoryError` in the log.
- **Threads.** Most tools have no thread argument in GATK and none in the port.
  - `gatk` runs its parallel work on one Rayon pool, which Rayon sizes itself.
  - To match a task's `cpu` attribute exactly, set `RAYON_NUM_THREADS` in its command.
  - `--native-pair-hmm-threads` is accepted.
  - picard-rs tools use half the cores.
- **Logs.** `gatk` writes its log lines when the tool exits, not as it runs. A task killed
  part-way, by preemption or the OOM killer, leaves an empty stderr.
- **Exit status.**

  | status | GATK's meaning | the port |
  |---|---|---|
  | 0 | success | the same |
  | 1 | command-line error (an unknown or missing argument) | the same |
  | 2 | `UserException` (a bad input, a missing file, an unknown tool) | the same |
  | 3 | any other exception | the same; also every `gatk_rs::PortLimitation` refusal, and the launcher's own errors, as GATK's `GATKLaunchException` |
  | 4 | a Picard tool's non-zero status | the same |

  A refusal's message ends "This message is the port's own and not GATK's."
- **Output.** The records, headers and metrics are the same. Compressed BGZF and BAM bytes may
  differ, and so may the lines that record a command line (`##GATKCommandLine`, `@PG CL:`): the
  conformance suites mask them. A picard-rs tool writes its own command line in `NAME=value`
  form. An empty INFO list element that GATK writes (`AS_MQ=57.52,`) is written `.`
  (`AS_MQ=57.52,.`), as the VCF specification requires: see
  [known-limits.md](known-limits.md) §5.
- **x86-64 last digits.** The port's output matches arm64 GATK. On x86-64, GATK's own output
  depends on the CPU's PairHMM kernel. [x86-validation.md](x86-validation.md) measures the
  difference.

## gs:// and other remote paths

`gs://`, `s3://` and `http(s)://` paths are read and written, through htsjdk-rs's `htsjdk-nio`
(`object_store`), as GATK reads and writes them through NIO:

- **Credentials.** Application Default Credentials, in Google's order: `GOOGLE_APPLICATION_CREDENTIALS`,
  gcloud's ADC file, then the VM's metadata server (what a Terra or Cromwell PAPI VM has). With none
  of them, requests go unsigned, which reaches public buckets such as
  `gs://gcp-public-data--broad-references`. S3 takes the usual `AWS_*` variables, or none for a
  public bucket. `STORAGE_EMULATOR_HOST` points `gs://` at an emulator, as it does for GATK.
- **GATK's arguments.** `--gcs-project-for-requester-pays` (sent once a bucket answers that it is
  requester-pays), `--gcs-max-retries` (default 20) and `--cloud-prefetch-buffer` (default 40 MB)
  act as in GATK, with GATK's own retry back-off and timeouts.
- **Range reads.** A read walker's `--input` BAM is read through its `.bai`: `-L` fetches the index
  and the blocks it covers, not the file. The tools that do this are listed in
  `crates/gatk-cli/src/remote.rs` (`RANGE_READ_TOOLS`), among them PrintReads, CountReads,
  BaseRecalibrator, CollectReadCounts and GetPileupSummaries.
- **Other inputs** (VCFs, references, interval lists, CRAMs, any tool's inputs not in that list)
  are copied into `--tmp-dir` with their index and dictionary files before the tool starts, as
  Cromwell localizes a `File`. The variant walkers read a whole VCF even when it is local, so
  this costs them only the copy. A reference FASTA is copied whole, where GATK would read it by
  ranges.
- **Outputs.** A remote `-O` (or any argument named `*output*`) is written in `--tmp-dir` and
  uploaded, with the index or checksum the tool wrote beside it, once the tool succeeds. A tool
  that fails leaves nothing in the bucket.
- picard-rs's tools do the same for `INPUT=`/`OUTPUT=`, `--INPUT`/`--OUTPUT` and their kin
  (`TMP_DIR` is the staging directory).

Not carried: `hdfs://`, and a GenomicsDB workspace on a bucket (`gendb.gs://`). GenomicsDBImport
and GenotypeGVCFs read and write local workspaces only, so keep the workspace on the task's local
disk, as the JointGenotyping WDL already does.

`tools/cromwell-smoke/` runs a WDL whose tasks read `gs://` inputs given as `String`s under
Cromwell's local backend, with the port's image and with GATK 4.7.0.0's, and compares the outputs.

## What is refused, by tool

Each line is a `gatk_rs::PortLimitation`, exit status 3. [known-limits.md](known-limits.md) has
the full list with counts.

**Found by running WARP's arguments.** These were found on NA12878 chr20 slices, and they reach
the Broad's own WDLs:

| tool | what fails | in which WDL |
|---|---|---|
| any tool, `-L file.vcf.gz` | a bgzipped VCF given as an interval file is reported missing (`IntervalFileMissing`, exit 2). A plain `.vcf` works | Mutect2 (`GetPileupSummaries -L variants_for_contamination`) |
| BaseRecalibrator, `--known-sites x.vcf.gz` | a compressed known-sites file is reported as `Cannot read non-existent file` (exit 2). A plain `.vcf` works | BQSR (Mills is `.vcf.gz`) |
| HaplotypeCaller, `--read-filter OverclippedReadFilter` | some read filters are not carried | exomes and some WGS variants |
| GatherVcfsCloud, `--gather-type BLOCK` | block gathering, which copies the inputs' compressed blocks | JointGenotyping |

The first two are bugs, reported for fixing; they are listed here until they are fixed.

**Read and variant callers (HaplotypeCaller, HaplotypeCallerSpark, RampedHaplotypeCaller, Mutect2).**
- An argument outside the set the port carries is refused by name ("`--x` is a HaplotypeCaller
  argument this port does not carry yet").
- `--pair-hmm-implementation FASTEST_AVAILABLE`, the default, gives the calls of the Java
  `LOGLESS_CACHING` kernel (docs/fgkl-and-lorikeet.md); GATK takes GKL's when the CPU has AVX and the
  library loads. Named outright, all of them are carried.
- `--dragen-pd-pair-hmm-implementation` is the same for `--use-pdhmm`: `FASTEST_AVAILABLE` gives the
  Java kernel's calls, and `AVX_LOGLESS_CACHING` GKL's bits at every `--native-dragen-pd-pair-avx-level`.
- More than one `-I` is refused where the files have no common order (see the read walkers below).
- Mutect2: `--genotype-germline-sites-fraction` below 1 with a normal sample, which draws from an unseeded generator.

**Read walkers (PrintReads, ApplyBQSR, and others that share their start-up).** Several `--input` are
merged as GATK merges them, whether or not their dictionaries are the same. Where they are not all
coordinate or all queryname sorted, GATK reads them in an order the Java machine draws. A tool that
looks at each read by itself then reads one file after the other, and a tool that piles reads up
refuses them.

**Joint calling.**
- GenomicsDBImport refuses inputs and workspaces on a remote file system, a GT that crashes GATK's
  native reader, and a sample column for which GATK leaves the record out without a word
  (docs/known-limits.md). `--genomicsdb-update-workspace-path` adds samples to a workspace this port
  or GATK wrote, with or without `--consolidate`.

**Annotation and evaluation.**
- VariantAnnotator refuses more than one `--input` in no common order.
- An expression (`--filter-expression`, `--select`, `--read-filter-expression`) is refused by name
  where it holds a map, `if`, `for`, `while`, `new`, or a literal only a BigInteger or a BigDecimal
  holds (`1h`, `1.5b`), or calls a method of `vc`, `g` or an allele that the port lacks.

**Formats.**
- BCF in VcfFormatConverter, FilterVcf and SplitVcfs.
- CRAM in Picard-origin and Spark tools.
- HDF5 read counts and panels of normals.

**Plots, scripts and Python.**
- `--chart`, `--produce-plot` and AnalyzeCovariates `--plots-report-file` draw with R, ggplot2 and
  cowplot, which the image has. Without them the metrics are written and the chart is skipped with
  a warning (docs/plots.md).
- CompareReferences `--base-comparison FULL_ALIGNMENT` runs MUMmer 4 from the `PATH`, which the image
  does not have, where GATK unpacks its own.
- FilterVcf's JavaScript needs Nashorn.
- The Python-backed tools (the gCNV tools, CNNScoreVariants and others) need their Python
  environment, which the image does not carry.

**Other.**
- DepthOfCoverage: the TABLE format, `--partition-type` beyond sample, gene coverage, and
  `--include-deletions`.
- `-L unmapped`.
- A Spark cluster master.
