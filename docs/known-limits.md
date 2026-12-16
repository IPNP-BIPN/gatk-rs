# Known limits

What a release of gatk-rs does **not** claim, in one place. Everything else that
[VALIDATION.md](VALIDATION.md) lists as oracle-backed is compared in content against GATK
4.7.0.0 in CI: the same records, headers and metrics, and the same VCF text once decompressed.
Compressed BGZF and BAM bytes may differ. A limit is one of five kinds:

1. **A port limitation**: the port refuses, by name, something it has not ported. It never answers
   with different bytes instead.
2. **An exclusion of the reference's own tests**: an invocation of GATK's `src/test/resources`
   suite that the harness cannot compare, and why.
3. **An instability of the reference**: GATK itself gives different bytes from run to run or from
   host to host, so there is no single byte to match.
4. **A deliberate divergence**: where GATK 4.7.0.0's htsjdk 5.0.0 loses or corrupts data and a
   later htsjdk release fixes it, htsjdk-rs takes the fix and differs from the reference on purpose.
   gatk-rs does not carry these yet (section 4).
5. **A record the SAM specification forbids**: GATK writes it, and gatk-rs stops, naming the read
   and the rule (section 5).

Counts are as of 2026-11-24 (`origin/main` `43faae30`). One of the sources below, PR #1478, is
not merged yet; its list may still move. PR #1477 has merged since.

## 1. Port limitations

A refusal is the exception `gatk_rs::PortLimitation`
([main_entry.rs](../crates/gatk-tools/src/main_entry.rs), `PORT_LIMITATION`): the `::` makes it
impossible to mistake for a Java class, and its message ends "This message is the port's own and
not GATK's." The status is non-zero, so a pipeline stops rather than continuing on a guess.

There are 107 construction sites over 20 files, and about 45 more reasons reach it through helpers
(`crates/gatk-cli/src/runners.rs` alone holds 65). By kind:

| kind | what is refused |
|---|---|
| formats | CRAM in and out of Picard-origin and Spark tools (being closed: see the release checklist); BCF in VcfFormatConverter; HDF5 counts and panels of normals; block-compressed and `.bci` SV evidence; Funcotator `vcf`/`simpleXSV` data sources; an indexless `--features-file` |
| engine features | some GATK read filters; `-L unmapped`; more than one `--input` where GATK merges them; block gathering in GatherVcfs; a Spark cluster master; Spark sort sampling over several partitions; PrintFileDiagnostics analyzers |
| second algorithms | `--pedigree` family priors (CalculateGenotypePosteriors, VariantEval, VariantAnnotator); GC-bias correction in DenoiseReadCounts; the SOMATIC splitter in LeftAlignAndTrimVariants; FlowBasedHMM and FlowFeatureMapper's GVCF writer; CpxVariantInterpreter; SVCluster `DEFRAGMENT_CNV`; FilterAlignmentArtifacts realignment; the PathSeq Bloom filter |
| PairHMM | only `LOGLESS_CACHING` (the pure-Java order); every other `-pairHMM` value is refused |
| DepthOfCoverage | the TABLE format, `--partition-type` beyond sample, gene coverage, `--include-deletions`, partitioned quantiles |
| JavaScript | Nashorn JavaScript in FilterVcf (R is optional and draws every plot: docs/plots.md) |
| unseeded randomness | Mutect2 `--genotype-germline-sites-fraction` below 1; GroundTruthReadsBuilder `--subsampling-ratio` (an unseeded `java.util.Random` has no byte to match) |
| unmeasured hash order | HashMap order in PathSeqBuildReferenceTaxonomy; HashSet layout in ModelSegments |
| JVM error text | IOException, native-loader and Spark task-failure messages are not reproduced |
| remote storage | `gs://`, HDFS, remote GenomicsDB workspaces |
| GenomicsDBImport | 21 options, among them `--bypass-feature-reader`, `--consolidate`, `--genomicsdb-update-workspace-path`, `--merge-contigs-into-num-partitions` |
| Python-backed tools | a missing Python package, `--python-script`, gcnvkernel's host-compiled C |

`grep -rn PORT_LIMITATION crates/` lists every site with its message.

picard-rs and htsjdk-rs have no such type: they refuse through `Failure::Escaped` ("not ported"),
about 52 sites in picard-rs and 9 in htsjdk-rs.

## 2. Exclusions of the reference's own tests

PR #1478 replays GATK 4.7.0.0's integration tests (`src/test/resources`) on both sides: 1,655
invocations extracted over 168 tools, 1,613 of them for ported tools, and 297 tests not extracted,
each with its reason. **189 invocations are excluded**, listed with their reason in
`tools/coverage/test_resources/exclusions.json`:

- **42 AVX runs.** The test asks for `-pairHMM AVX_LOGLESS_CACHING`, which the reference itself
  refuses on the CI runner ("Machine does not support AVX PairHMM"): HaplotypeCaller 37,
  HaplotypeCallerSpark 2, DirichletAlleleDepthAndFraction 2, Mutect2 1.
- **147 port limitations** (section 1), by reason: CRAM input to Spark tools 36; CalibrateDragstrModel
  parallel collection 12; `--chart` 12; `-L unmapped` 12; non-plain PrintSVEvidence 8; GenotypeGVCFs
  deprecated RAW_MQ 7; DepthOfCoverage 6; GenotypeGVCFs `--input-is-somatic` 5; VariantEval
  `--pedigree` 5; Funcotator data sources 5; ReadNameReadFilter 4; AnnotateIntervals tracks 4;
  CollectSVEvidence `.gz` 4; CalculateGenotypePosteriors `--pedigree` 3; Pileup `--metadata` 3;
  GenomicsDBImport 3; and 18 more of one or two each.

## 3. Instabilities of the reference

Where GATK has no single answer, the port matches the one the oracle gives on real x86-64 and
says so; nothing here is a port bug. LocalAssembler is the one exception: there the port keeps an
order of its own instead of the oracle's.

| what | why the reference is unstable | what the port claims | source |
|---|---|---|---|
| `Double.toString` / `DecimalFormat` above 2^53 | Java 17's pre-Schubfach converter is not shortest there (JDK-4511638) | 68 values differ, all above 2^53; 0 of 903,121 below it | #115 |
| gCNV (DetermineGermlineContigPloidy, GermlineCNVCaller, PostprocessGermlineCNVCalls) | MKL, `-march` native and ifunc libm: as shipped there is no single output to match | identical in content against a frozen environment with reference BLAS (`gcnv_frozen_env.sh`) | #545, #547, #549, #1505, [gcnv-reproducible-oracle.md](gcnv-reproducible-oracle.md) |
| `Math.exp` (FilterMutectCalls, ActivityProfile) | HotSpot's intrinsic differs by host; aarch64 Java has no exp stub and runs fdlibm | `java_math_exp`: 0 of 2,000,000 differ against arm64 `Math.exp` (glibc: 192,457); aarch64 Java itself differs from the x86-64 goldens on 3 ActivityProfile lines and 1 Mutect line | #1475, #1499, [numeric-functions-a-ported-call-site-reaches.md](numeric-functions-a-ported-call-site-reaches.md) |
| NVScoreVariants after the dense layers | MKL SGEMM sums in an order set by thread count and batch size (4 threads vs 1: 2,047 of 2,840 values, up to 5 ulp) | the VCF text and its `%.3f` scores are identical; intermediate floats are not claimed | [nvscorevariants.md](nvscorevariants.md), #1510 |
| CreateReadCountPanelOfNormals rank | the eigensample count is decided on rounding noise in Spark fold order (8, 6 and 7 on one fixture) | the rank is not claimed; see the doc | [a-rank-is-not-a-byte.md](a-rank-is-not-a-byte.md), #1270 |
| HaplotypeCaller, RampedHaplotypeCaller, Mutect2 debug outputs | print `System.identityHashCode` | compared with those masked | #1477 |
| TrainVariantAnnotationsModel, ScoreVariantAnnotations HDF5 | Java HDF5 stamps the clock (12 bytes) | compared with the stamp masked | #1477 |
| AnalyzeSaturationMutagenesis `--write-rejected-reads` | races the async BAM writer (4 of 18 reference runs differ) | held at `false` | #1477 |
| BwaMemIndexImageCreator | writes heap pointers under ASLR (9 bytes) | compared with them masked | #1477, [pointers-that-reach-the-output.md](pointers-that-reach-the-output.md) |
| GenomicsDBImport | names fragments by UUID, thread and clock; writes a `Date` and an absolute path | 133 of 134 files identical | #1477 |
| LocalAssembler traversals | the traversal set is hashed on its contigs' identity hashes and the transit map is keyed by identity, so the order of the GFA's `O` lines, the order of the FASTA's records under `--no-scaffolding` and the orientation kept for a traversal found from both ends are the JVM's | not the oracle's order: the port walks both in insertion order, which is GATK's with a `LinkedHashMap`. A divergence from stock GATK, accepted by the maintainer on 2026-11-30. The default FASTA is unaffected: its scaffolds are sorted by contig id | [local_assembler_engine.rs](../crates/gatk-tools/src/local_assembler_engine.rs) |

## 4. Deliberate divergences from htsjdk 5.0.0

htsjdk-rs takes these from htsjdk 5.0.1, 5.0.2 and 6.0.0 because 5.0.0 loses data. Each one
differs from GATK 4.7.0.0 and Picard 3.5.0 only on inputs where the reference's output is wrong.
The full table, with upstream issues, is htsjdk-rs `docs/htsjdk-upstream.md` (htsjdk-rs #293).

**gatk-rs does not carry them yet.** Its htsjdk-rs pin (`ba13fcc`) predates every PR in the table,
so on these inputs gatk-rs gives htsjdk 5.0.0's output, as GATK 4.7.0.0 does. The PR that would
have moved the pin (gatk-rs #1527) was closed. Moving it is an open decision, listed in
[reference-version.md](reference-version.md).

| where | 5.0.0 | the port | source |
|---|---|---|---|
| CRAM, mapped read with SEQ `*` | writes CIGAR `0M`, drops NM/MD | keeps CIGAR, NM and MD | htsjdk-rs #298; htsjdk #1837, #1843 |
| CRAM tags and names | loses unsigned `B` arrays and bytes 0x80–0xFF | keeps them | htsjdk-rs #298; htsjdk #1840, #1887 |
| CRAM, unpaired read | drops mate flags and PNEXT; drops an RG naming no `@RG` | keeps them | htsjdk-rs #298; htsjdk #1891 |
| CRAM with a mid-file EOF container (samtools cat < 1.13) | stops there | reads to the end | htsjdk-rs #298; htsjdk #1876 |
| BCF 2.1, interior missing value | shifts later values, cuts AD/PL | keeps it in place (a trailing `.` is still padding) | htsjdk-rs #295; htsjdk #1827, #1828 |
| BCF 2.1, Integer INFO list with a null | NullPointerException | writes it | htsjdk-rs #295; htsjdk #1889 |
| Indexed BAM/CRAM, multi-interval query, references out of `@SQ` order | drops records | returns every record | htsjdk-rs #294; htsjdk #1877; gatk-rs #1527 |
| Merged VCF headers, inputs' dictionaries differ | drops contigs | keeps every contig | htsjdk-rs #296; htsjdk #1878; gatk-rs #1527 |

Already htsjdk 6.0.0's behaviour rather than 5.0.0's in htsjdk-rs main (not checked against
gatk-rs's pin): an interior empty BGZF block does not end the file; ReferenceSource is keyed by contig name; `@RG DT` is copied as written. An empty interior SAM
field is refused at every validation stringency (5.0.0 goes by stringency).

## 5. Records the SAM specification forbids, which GATK writes

BAM is written by noodles-bam (IPNP-BIPN/gatk-rs#1727). It refuses two kinds of record that
htsjdk 5.0.0 writes, and gatk-rs refuses them too, before writing, with the read named
(Benjamin's decision of 2026-12-16 under htsjdk-rs decision 0056). Where GATK finishes and writes
a file, the port stops with a non-zero status and leaves no output.

| rule broken | SAMv1 | the port's message |
|---|---|---|
| the CIGAR's M/I/S/=/X lengths do not sum to SEQ's length | 1.4, CIGAR | `Read <name>: its CIGAR consumes N read bases and its SEQ holds M; ...` |
| a refID or next refID outside `-1 <= refID < n_ref` | 4.2, refID | `Read <name>: its reference index N names no @SQ line of the header's K; ...` |

A record read with such a CIGAR is still read, filtered and processed as GATK does; only writing
it stops. `WellformedReadFilter`, a GATK default, drops it first, so a run with the default filters
never meets the refusal.

The goldens carry 21 BAMs noodles will not write. Nine are a tool's output, and those runs are
refusals in the port's tests (`gatk_corpus::assert_refused_by_the_spec`); twelve are inputs or
fixtures, read as before.

| golden | row | rule | in the port |
|---|---|---|---|
| print_reads | output `nofilter` (read r006) | 1.4 CIGAR | refused |
| apply_bqsr | output `filters-disabled` (read malformed) | 1.4 CIGAR | refused |
| split_n_cigar_reads | outputs `splits` (one-n), `qualities` and `qualities-skip-mq` (mq-255), `pairs` and `pairs-secondary` (pair), `ndn-refactored` (ndn) | 1.4 CIGAR | refused |
| convert_headerless_shard | output `badheader` (refID 0, empty header) | 4.2 refID | refused |
| split_n_cigar_reads | fixtures `splits`, `qualities`, `pairs`, `ndn` | 1.4 CIGAR | read |
| apply_bqsr | fixture `filtered` | 1.4 CIGAR | read |
| counting_walkers | fixture `malformed` | 1.4 CIGAR | read |
| read_anonymizer | fixture `input` | 1.4 CIGAR | read |
| spark_walkers | input `reads.bam` | 1.4 CIGAR | read |
| reads_query, interval_walker, print_reads, read_walker | `bam` | 1.4 CIGAR | read |

`crates/gatk-corpus/tests/noodles_writer.rs` rewrites every golden BAM with both writers and
fails on any refusal not of these two kinds.

## Compressed size of block-compressed VCFs

VCFs written through `gatk_engine::bgzf` (noodles-bgzf, deflate by zlib-rs) are text-identical
to GATK's, at GATK's own level (`samjdk.compression_level`, 2), but the deflate stream is
zlib-rs's, not GKL's. Measured on chr20 (2026-12-10). GKL bytes are from the reference image on
linux/amd64. The JDK row is GATK run natively on arm64, where GKL has no build and htsjdk falls
back to the JDK deflater. The port writes the same bytes on both architectures; the nightly scale
run has the same sha256 on both.

| Output | Port | GATK, GKL (x86-64) | GATK, JDK deflater (arm64) |
|---|---:|---:|---:|
| CombineGVCFs `.g.vcf.gz` | 147,277,359 B | 145,057,565 B (port +1.53 %) | 151,179,098 B (port −2.58 %) |
| VariantFiltration `.vcf.gz` | 6,162,673 B | 6,158,403 B (port +0.07 %) | 6,470,442 B (port −4.76 %) |

Deflate is about 2.3 s of CombineGVCFs' 40 s CPU on that gVCF (6.6 % of profile samples, macOS
arm64). Both tools' total CPU is below GATK's: VariantFiltration in the nightly x86-64 run takes
3.7 s against 11.8 s. Benjamin accepted this gap on 2026-12-10: up to about 1.5 % larger than GKL,
with no write-time regression. `VariantStreamWriter` (htsjdk_bgzf with the GKL deflater, used by
SelectVariants) writes GKL's bytes until the noodles migration moves it. Goldens and the scale
run compare decompressed content, not compressed bytes.

## Platforms

- Goldens come only from real x86-64. The port runs, and CI tests it, on x86-64 and arm64; a
  difference between the two is a failure, except where the reference itself differs by
  architecture (the `Math.exp` row above).
- The release binaries are built without `target-cpu=native` and are run on QEMU's baseline
  `qemu64` CPU before they are packaged. Linux binaries are linked against glibc 2.17
  (`cargo zigbuild`), and the release workflow checks that with `objdump` and runs them in a
  CentOS 7 container. They are not static musl builds, because some call sites still use the
  platform's libm and musl's differs from glibc's.
- The GPU path (Metal, `--features gatk-engine/gpu`) is not in the release binaries.
