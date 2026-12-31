# Known limits

What a release of gatk-rs does **not** claim, in one place. Everything else that
[VALIDATION.md](VALIDATION.md) lists as oracle-backed is compared in content against GATK
4.7.0.0 in CI: the same records, headers and metrics, and the same VCF text once decompressed.
Compressed BGZF and BAM bytes may differ. A limit is one of four kinds:

1. **A port limitation**: the port refuses, by name, something it has not ported. It never answers
   with different bytes instead.
2. **A divergence on the reference's own tests**: an invocation of GATK's integration tests that
   the harness cannot compare, or that differs, and why.
3. **An instability of the reference**: GATK itself gives different bytes from run to run or from
   host to host, so there is no single byte to match.
4. **A deliberate divergence**: where GATK 4.7.0.0's htsjdk 5.0.0 loses or corrupts data and a
   later htsjdk release fixes it, htsjdk-rs takes the fix and differs from the reference on purpose.
   gatk-rs does not carry these yet (section 4).

Section 1 is as of 2026-12-25, section 2's counts as of 2026-12-22.

## 1. Port limitations

A refusal is the exception `gatk_rs::PortLimitation`
([main_entry.rs](../crates/gatk-tools/src/main_entry.rs), `PORT_LIMITATION`): the `::` makes it
impossible to mistake for a Java class, and its message ends "This message is the port's own and
not GATK's." The status is non-zero, so a pipeline stops rather than continuing on a guess.

The sites that stay, each with its reason, are the `sites` of
[limits.json](../tools/reports/limits.json). By kind:

| kind | what is refused |
|---|---|
| another machine | a Spark master other than `local`; HDFS, remote GenomicsDB workspaces (`gendb.gs://`) and Funcotator's remote data sources (its bundle's gnomAD, which is a `gs://` name in a config). `gs://`, `s3://` and `http(s)://` are read and written ([drop-in.md](drop-in.md)); a read walker's BAM is read by ranges, every other remote input is copied in whole first |
| no stable answer in GATK | Mutect2 `--genotype-germline-sites-fraction` below 1 with a normal sample; GroundTruthReadsBuilder `--subsampling-ratio`: two runs of GATK differ (174 and 162 records, 11,682 and 11,702 lines). An object's address printed where a value is expected: a tag that is an array, a BED feature in Pileup `--metadata`. Several inputs whose headers are not all coordinate sorted. The debug files of the Spark callers over several partitions |
| data GATK loses without a message | a BAM or a block compressed VCF with an end-of-file block in its middle; a `.vcf.gz` without an index damaged at a block's start; a `.tbi` or `.crai` that is cut or altered; a VCF edited after it was indexed (section 5) |
| hash order past what was measured | a bucket of eight entries or more in a Java `HashMap` whose order decides the answer |
| JEXL | a map or a block literal (`size({"a":1})`), an array's text, a method the port has not measured |
| GenomicsDBImport | an input or a workspace on a remote file system; a GT that is empty, starts with its phase (`\|0/1`) or holds letters (GATK 4.7.0.0 ends with SIGSEGV, status 134); a sample column htslib cannot parse, which is letters in a number, more values than FORMAT has keys, or a FORMAT key the header does not declare (GATK 4.7.0.0 leaves the record out of the workspace, says nothing and exits 0); the update of a workspace whose arrays are not laid out as its `vidmap.json` says, or whose `callset.json` does not number its rows from 0 on |
| GenomicsDB workspaces | a `gendb://` workspace given to CombineGVCFs, ReblockGVCF, VariantEval, VariantRecalibrator or another tool of several variant inputs: GATK reads it. SelectVariants writes its records to a VCF, which these tools read |
| flow reads | the `kr`/`ti` layouts, a `tp` that is no byte array, a `t0` that is no string |
| Spark over several partitions | ReadsPipelineSpark `-ERC GVCF` or `--shuffle`; a SAM or CRAM read in several partitions, where they show in the output |
| optional programs | R draws every plot (docs/plots.md); MUMmer 4 aligns for CompareReferences `--base-comparison FULL_ALIGNMENT` (section 2). Without them the run says what to install |
| Python-backed tools | a missing Python package, `--python-script`, gcnvkernel's host-compiled C |

`grep -rn PORT_LIMITATION crates/` lists every site with its message.

**A message is GATK's or names the port.** `tools/audit/internal_messages.py` lists the places that
put a Rust value's Debug text in a message, and CI fails when a function gains one. 337 places had one
when the count began (2026-12-23); 17 are left, each with the reason it cannot be read as GATK's, in
`tools/audit/internal_messages.json`.

picard-rs and htsjdk-rs have no such type: they refuse through `Failure::Escaped` ("not ported"),
about 52 sites in picard-rs and 9 in htsjdk-rs.

**Feature inputs.** What GATK takes as "any file with features" (`FeatureInput<Feature>`) is read
through its codecs' rules, with these gaps, none of them silent:

- `VariantFiltration --mask`, BaseRecalibrator `--known-sites` and VariantEval `--strat-intervals` and
  `--known-cnvs` read VCF, BCF, BED, interval_list, table, GFF3, pileup, counts and SV evidence
  as text, through the index as GATK does. The other codecs' files (RefSeq, SEG, MAF, GTF, `.config`,
  binary evidence) with their index are a `PortLimitation`: `VariantFiltration --mask g.seg` and
  `--mask g.refseq` are exit 0 in GATK 4.7.0.0 and exit 3 in the port. Pileup `--metadata` reads the same and prints a VCF's records: a feature of another format over a locus is
  a `PortLimitation`, since GATK prints it as `htsjdk.tribble.bed.FullBEDFeature@6b14e7fb`, a number
  that changes from run to run.
- A BCF given to VariantEval's `--eval` or `--comparison` counts for nothing: the report is all zeros and
  exit 0. That is GATK's answer, whose BCF records do not say which file they are from; the port gives
  the same report and warns on standard error. Give the file as a VCF.
- A line its codec refuses ends the run wherever it is in GroundTruthScorer's `--features-file`, which
  is read whole. GATK reads it by the index, so by its source it would not meet a line its queries
  stay short of; no run of GATK was made on such a file.
- A genotype that does not parse (`0/7` with one alternate, at c1:1008) is refused by CombineGVCFs and
  VariantEval in GATK's class and exit code, but GATK's "Exception thrown at" names the record after
  it (c1:1221), at which these walkers handle the ones before. In a VariantEval `--comp` or `--dbsnp`
  the same genotype is exit 0 in GATK, which never decodes it, and exit 3 in the port.

**A `.bci` output of ConvertCountsToDepthFile** is exit 3 with a `java.lang.ClassCastException` in
the port because it is in GATK 4.7.0.0: the tool casts the writer of that format to the one of the
text formats. Upstream `master` still does on 2026-12-23. The `.rd.txt` and `.rd.txt.gz` outputs are
written, and PrintSVEvidence with `--sequence-dictionary` turns either into a `.rd.bci`.

**Spark tools.** What they answer otherwise than GATK is at the end of
[spark-parallel.md](spark-parallel.md).

**A value htsjdk 5.0.0 drops when it writes a VCF.** An INFO key the header declares `Number=0` is
written without its value, and a FORMAT `DP` or `GQ` of `-1` as missing. `SelectVariants` of a record
with `DB=3` writes `DB` in GATK 4.7.0.0 and `DB=3` in the port, as every tool that writes a VCF does.
The encoder is htsjdk-rs's, at the revision pinned in `Cargo.toml`. Its index takes a `POS` of `-1`,
where GATK's `IndexFeatureFile` and the Picard tools are exit 3 ("Start must be greater than 0!").

**`IndexFeatureFile` indexes VCF, BCF, BED, GTF, pileup, `.counts.tsv` and SV evidence.** GATK
4.7.0.0 also indexes an interval_list, a `.table`, a GFF3, a RefSeq table and a `.seg` (exit 0 on
each); the port refuses them by name, exit 3, a `PortLimitation`.

**Odd values and malformed files that end otherwise.** Measured on GATK 4.7.0.0, with the exit codes
of GATK and of the port:

| input | GATK | port |
|---|---|---|
| a FORMAT number with a Java suffix or in hexadecimal: `GQ` `5f` or `0x1p3` (`SelectVariants -sn`, `VariantAnnotator`, `CombineGVCFs`, …) | 0 | 3, `NumberFormatException` |
| a block-compressed VCF named `.vcf` (`CountVariants`, `SelectVariants`, `MakeSitesOnlyVcf`) | 3 | 0, it is read |
| a `VariantFiltration --mask` named `mid#.bed`: GATK reads the index's path as a URI | 3, "URI has a fragment component" | 0, it is read |
| a record past the end of its contig, c1:39999 of 30000 (`VariantEval`) | 3 | 0 |
| a genotype-select over a `DP` of `abc` (`SelectVariants -select-genotype`) | 2 | 3 |
| a genotype allele of `-1` where the samples are not in alphabetical order (`IndexFeatureFile`) | 3 | 2 |
| `GenotypeGVCFs -L c1:1-1150` with `--include-non-variant-sites` or `--force-output-intervals`, and a malformed line at c1:3307: GATK reads ahead of the interval | 3, `Error parsing` | 0, the sites of the interval |
| FilterMutectCalls `--stats` whose `callable` is `NaN` | 3, "logValues must be non-infinite and non-NAN" | 0 |
| `SelectVariants -select 'vc.isSNP()'` over a record whose FORMAT holds GT but not first, whose genotypes the expression does not need | 0 | 3, "Saw GT field at position 2" |
| the same over it with `vc.getGenotype("s1").isHet()` | 2, "Invalid JEXL expression detected for select-0" | 3, "Saw GT field at position 2" |
| an input named by a URI with a host, `-V file://localhost/v.vcf` | 3, "URI has an authority component" | 2, "Couldn't read file" |

**The same refusal, told otherwise.** The exit code and what is wrong are GATK's; a detail of the text
is not:

- The line number of a malformed record in a file asked for region by region counts the lines as the
  queries read them again. `FastaAlternateReferenceMaker` on a record at c1:12558 that lacks a
  genotype says "line number 312" in GATK 4.7.0.0 and 61 in the port; `ASEReadCounter` and
  `HaplotypeCaller --alleles` differ in the same way. The message is right about the record in both.
- A file with two defects may be refused for the other one, by the tools that decode their records in
  pieces: a piece is read whole before its first record is looked at. In 340 such files the exit code
  is GATK's in all and the defect named in 247. `VariantFiltration` on a record with an undeclared
  `FILTER`, followed by a line that does not parse, names the `FILTER` in GATK and the line in the
  port. `FilterMutectCalls` on a VCF without
  `TLOD` and with a malformed line is a `NullPointerException` in GATK, which comes to the first record
  before it reads the bad line, and the malformed line in the port. `SelectVariants -L … -sn a` on a
  record whose `END` no longer fits, followed by one with a genotype `0/7`, names the genotype in GATK
  and the `END` in the port.
- `CombineGVCFs` and `VariantEval` name, after "Exception thrown at", another record of the group.

**Bytes beside a VCF.** `--create-output-variant-md5` with a `.vcf.gz` output gives the digest of the
compressed bytes, which are another library's than Java's: the digest is right for its file and is not
GATK's. The entries of `CollectF1R2Counts`' tar come in another order.

**After a walk that fails, the port leaves no output.** GATK opens its output before the first record
and closes it whatever happens. What it leaves is a finished file, with its index, its `.md5` and the
last block of a `.vcf.gz`, that holds only the records its tool was given before the failure, in place
of the file that had the name. Nothing in it says that it is short. How short depends on how many
records each layer reads ahead. Of a VCF of 412 records whose 300th does not parse:

| Tool | Records GATK leaves | With `-L` |
|---|---|---|
| VariantFiltration, GenotypeGVCFs | 298 | 297 |
| VariantAnnotator, LeftAlignAndTrimVariants, CalculateGenotypePosteriors, ReblockGVCF, UpdateVCFSequenceDictionary | 298 | not measured |
| SelectVariants | 297 | 296 |
| RemoveNearbyIndels | 297 | not measured |
| CombineGVCFs | 296 | 295 |
| VariantsToTable, rows | 298 | 297 |

They are 299 where the tool or its writer refuses the record itself. The port puts an output in place
once the run is over: the exit code is the same, there is no new file, none of it goes to
`/dev/stdout`, and a file that had the name stays as it was. That is on purpose: the partial file
looks complete, is not, and costs the user the one they had. In 164 failed runs measured on both sides
the port left a file in one, which is GATK's: `VariantFiltration` of a record with a `FILTER` the
header does not declare. `FilterVariantTranches` leaves GATK's too when its resources overlap nothing.

**After a walk that fails, the port leaves no output: the Spark tools and the tools that read reads.**
A Spark job makes a folder before its tasks run, `OUTPUT.parts/` for reads and variants and the
output's own name for text, and a job that fails leaves it there, empty. In 201 refused runs with the
same exit code on both sides, GATK leaves:

| What GATK leaves | Runs | The port |
|---|---|---|
| the empty folder | 144 | nothing |
| the empty folder and `MarkDuplicatesSpark`'s metrics file | 3 | nothing |
| a walker's output up to the refusal, which looks complete and is not | 34 | nothing |
| an index of `BuildBamIndex` or `CreateHadoopBamSplittingIndex`, empty or cut short | 11 | nothing |
| the records of `HaplotypeCaller`, `Mutect2`, `Pileup` or `DepthOfCoverage` before the read | 9 | these too, up to another record: section 5 |

## 2. The reference's own tests

`tools/coverage/test_resources.py` replays the tool runs GATK 4.7.0.0's tests make, on both sides:
2,737 invocations over 205 tools, and 90 tests not extracted, each with its reason (39 read a bucket,
32 are disabled). 102 of the invocations are of 27 tools gatk-rs does not carry
(GATK's examples, the walkers its tests declare, Picard's NormalizeFasta) and are not replayed. The
counts per tool are `tools/coverage/test_resources/measured.json`'s. A replay the reference refuses
although its own test does not lacks something the test has: it is listed there under `refused`, and
says nothing of the port.

**None of them is excluded** (`exclusions.json` is empty). 62 commands need what the usual oracle image
lacks, and run in an image of their own, which `gatk.json` names in their `image`: `broad`, GATK's
published image, for the 51 that ask for an AVX PairHMM (GKL's `libgkl_utils.so` needs `libgomp.so.1`,
and without it GATK says "Machine does not support AVX PairHMM" of any machine) and the 2 that load
NVScoreVariants' models, and `gomp`, the oracle's with that library, for the 9 of CompareReferences'
`FULL_ALIGNMENT` (the `nucmer` that GATK unpacks from its jar needs it too). No golden is recorded
with them.

GKL's AVX PairHMM takes its logarithms from the C library, so its last digits are the image's. The port
writes those of glibc 2.35, the published image's; the `gomp` image has a later one, whose `log10f`
differs.

**CompareReferences `--base-comparison FULL_ALIGNMENT` needs MUMmer 4**, which GATK unpacks from its
jar (4.0.0rc1, for x86-64 only) and the port looks for on the `PATH`: `nucmer`, `delta-filter` and
`show-snps`, run with GATK's command lines, their table turned into GATK's VCF. Nothing of MUMmer is
copied or shipped. `conda install -c bioconda mummer4` and `brew install mummer` install 4.0.1, not
compared with 4.0.0rc1 here: the sources of `delta-filter` and `show-snps` are the same in both, and
`nucmer`'s release notes name its SAM output and its builds. Debian's `mummer` is version 3. An
insertion is written one base too far left, as GATK writes it: `show-snps` gives the base before it
and GATK takes one more off. Two indels that meet by position on two contigs are one record on the
first, as in GATK, which looks at the position alone.

**All are replayed and counted**, a refusal of the port as a divergence. A step of a test is compared on
the files it wrote or changed; what the steps before it left is compared where those are replayed.

In a few tests GATK's own bytes change with the run or the CPU. Nothing is left out of them: GATK is run
with the one unstable thing held still and every byte compared, or, where that is not possible, only the
last digits it moves are rounded. `held_still` and `last_digits` in `tools/reports/limits.json` name these
tests one by one, and `prove_limits.py` re-measures that GATK moves there:

| invocations | what moves in GATK | how it is compared |
|---|---|---|
| Mutect2 `testPermutectDataset`, and the Mutect2 step of `testDreamTumorNormal[0]` to `[7]` | the reads kept of a set above `--permutect-ref-downsample` or `--permutect-alt-downsample`, cut by a shuffle without a seed (`permutect-shuffle` in [VALIDATION.md](VALIDATION.md)) | every byte, GATK's shuffle starting from the port's seed |
| DepthOfCoverage `testGeneListAllGenesCompletelyCoveredByIntervals` | the order of a gene's transcripts, an identity hash's (section 3) | every byte, GATK run with one identity hash for every object |
| RampedHaplotypeCaller `testOfframp[2]` | the last digit of the haplotypes' `XS` score, HotSpot's `log10` stub on x86-64 (`calls-log10-cpu`) | every byte, GATK run without that stub, as on arm64 |
| RampedHaplotypeCaller `testOfframp[0]` | the last digit of the haplotypes' scores, the same stub | those scores at 10 decimals, the rest as written |
| FilterMutectCalls and LearnReadOrientationModel in `testDreamTumorNormal` and `testTwoDreamTumorSamples[1]` | the last digits of the learned priors, from the machine's `exp` and `log` (`host-libm`) | those priors at 9 significant digits, the rest as written. The calls are the same |

**Refusals in other words**, with GATK's exit status but in the last row (measured on the native 4.7.0.0 jar, 2026-12-23):

| input | GATK says | the port says |
|---|---|---|
| `-L x.vcf` with no sequence dictionary anywhere | "We require a sequence dictionary from a reference, a source of reads, or a source of variants to process intervals." | "Badly formed genome unclippedLoc" |
| `-L` on a contig a VCF 3.x does not declare | "Contig 1 given as location, but this contig isn't present in the Fasta sequence dictionary" | "Query interval ... is not valid for this input" |
| a malformed record a query of a `.vcf.gz` reaches | a line number that counts the header and the decoded lines | the file's line number |
| a record with two filters its header lacks | the first in a `HashSet`'s order | the first as written |
| PileupSpark over a FASTA without a `.fai` | a worker's failure that names a folder it draws, exit 3 | the missing index at the start, exit 2 |

## 3. Instabilities of the reference

Where GATK has no single answer, the port matches the one the oracle gives on real x86-64 and
says so; nothing here is a port bug. LocalAssembler is the one exception: there the port keeps an
order of its own instead of the oracle's.

| what | why the reference is unstable | what the port claims | source |
|---|---|---|---|
| `Double.toString` / `DecimalFormat` above 2^53 | Java 17's pre-Schubfach converter is not shortest there (JDK-4511638) | 68 values differ, all above 2^53; 0 of 903,121 below it | #115 |
| gCNV (DetermineGermlineContigPloidy, GermlineCNVCaller, PostprocessGermlineCNVCalls) | MKL, `-march` native and ifunc libm: as shipped there is no single output to match | identical in content against a frozen environment with reference BLAS (`gcnv_frozen_env.sh`) | #545, #547, #549, #1505, [gcnv-reproducible-oracle.md](gcnv-reproducible-oracle.md) |
| `Math.exp` (FilterMutectCalls, ActivityProfile) | HotSpot's intrinsic differs by host; aarch64 Java has no exp stub and runs fdlibm | `java_math_exp`: 0 of 2,000,000 differ against arm64 `Math.exp` (glibc: 192,457); aarch64 Java itself differs from the x86-64 goldens on 3 ActivityProfile lines and 1 Mutect line | #1475, #1499, [numeric-functions-a-ported-call-site-reaches.md](numeric-functions-a-ported-call-site-reaches.md) |
| NVScoreVariants after the dense layers | MKL SGEMM sums in an order set by thread count and batch size (4 threads vs 1: 2,047 of 2,840 values, up to 5 ulp) | the VCF text and its `%.3f` scores are identical, but for a score those floats carry over a rounding boundary, which GATK itself prints one way or the other by the CPU (one was -11.427 or -11.428); intermediate floats are not claimed | [nvscorevariants.md](nvscorevariants.md), #1510 |
| CreateReadCountPanelOfNormals rank | the eigensample count is decided on rounding noise in Spark fold order (8, 6 and 7 on one fixture) | the rank is not claimed; see the doc | [a-rank-is-not-a-byte.md](a-rank-is-not-a-byte.md), #1270 |
| several `--input`, neither all coordinate nor all queryname sorted | `MergingSamRecordIterator` orders the records by `System.identityHashCode`: PrintReads over the same two BAMs gave six orders in ten runs that differed in `--verbosity`, `--QUIET`, the deflater and the collector alone | the same records, one input after the other; the walkers over loci, regions and variants, whose answer depends on the order, refuse | suite `multi-input-reads` |
| HaplotypeCaller, RampedHaplotypeCaller, Mutect2 debug outputs | print `System.identityHashCode` | compared with those masked | #1477 |
| TrainVariantAnnotationsModel, ScoreVariantAnnotations HDF5 | Java HDF5 stamps the clock (12 bytes) | compared with the stamp masked | #1477 |
| AnalyzeSaturationMutagenesis `--write-rejected-reads` | races the async BAM writer (4 of 18 reference runs differ) | held at `false` | #1477 |
| BwaMemIndexImageCreator | writes heap pointers under ASLR (9 bytes) | compared with them masked | #1477, [pointers-that-reach-the-output.md](pointers-that-reach-the-output.md) |
| GenomicsDBImport | names fragments by UUID, thread and clock; writes a `Date` and an absolute path | 133 of 134 files identical | #1477 |
| DepthOfCoverage `--calculate-coverage-over-genes` | the active genes are the keys of a `HashMap`, and `RefSeqFeature` has no `hashCode` of its own, so transcripts that end together are written in their identity hashes' order: the reference on x86-64 and on arm64 give two orders, `-XX:hashCode=N` alone gives others, and with N = 2, one hash for every object, GATK writes the port's files (`gene-coverage-order` in [VALIDATION.md](VALIDATION.md)) | the genes and their figures, not the order of one gene's transcripts | [depth_of_coverage.rs](../crates/gatk-tools/src/depth_of_coverage.rs) |
| StructuralVariationDiscoveryPipelineSpark, FindBreakpointEvidenceSpark `--breakpoint-intervals` | each line ends in the seconds its assembly took, from two readings of the clock | the same line with the seconds set aside (`array-wall-clock` in [VALIDATION.md](VALIDATION.md)) | `AlignedAssemblyOrExcuse.writeIntervalFile` |
| FilterAlignmentArtifacts, joint alignments of one score | they come out of a `HashSet` of lists whose elements have no `hashCode` of their own, so either may be the best: when they are on two contigs, the call is filtered with an `ALIGN_DIFF` of 0 or without the attribute | the order of broadinstitute/gatk#9618: by position | broadinstitute/gatk#9616 |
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

**A defect of 5.0.0 that the port copies in its own code: the index of a Spark caller's `.vcf.gz`.**
`AllRefsTabixIndexCreator` takes a record on the contig of the last one or on the header's next
contig, and refuses any other. So `HaplotypeCallerSpark`, `ReadsPipelineSpark` and
`PrintVariantsSpark` do all the work, end 3 ("Sequence … added out of order") and leave no VCF when
a contig without a variant lies between two that have one. Contigs before the first variant or after
the last may be empty. GATK 4.7.0.0 does so for the three tools (measured), and the port does the
same (`DisqTabix` in `index_feature_file.rs`), except that its message names the variant by its
place, where GATK prints the whole record.

- **To avoid it.** `--create-output-variant-index false`, then `IndexFeatureFile` on the file.
- **Upstream.** Fixed in htsjdk 6.0.0: samtools/htsjdk#1806 rewrites the class without the refusal,
  and samtools/htsjdk#1807 builds on it. The refusal goes from the port when the pin moves.

## 5. Deliberate divergences from GATK 4.7.0.0

**An empty INFO list element is written `.`.** GATK 4.7.0.0 writes an allele-specific value with
an empty element where an alternate allele has no data (`AS_MQ=57.52,`, the empty one being
`<NON_REF>`'s). The port writes `AS_MQ=57.52,.`. The value is the same: both mean missing.

- **Rule.** VCF 4.5 §1: "Zero length fields are not allowed, a dot (.) must be used instead".
  §1.6.1.8: `key[=value[,...,value]]`. noodles' maintainer, @zaeleus, pointed this out in
  zaeleus/noodles#514. Benjamin decided it on 2026-12-09, under decision 0056.
- **Where.** Where the file is written, through `gatk_engine::vcf_text::ListFiller`: the two
  streaming writers (`VcfStream`, `VariantStreamWriter`), `write_variant_output` and
  `encode_vcf_until_refused`. So every GATK tool that writes a VCF follows it, streamed or not.
- **Fields.** In the port's output, only `AS_MQ` leaves an element empty. It does so at
  annotation, in Mutect2, HaplotypeCaller and VariantAnnotator, when an alternate allele (usually
  `<NON_REF>`) has no informative read.
  - Tools that pass records through also rewrite an input's empty element, whatever the field.
  - FORMAT values are not touched, because no GATK output has an empty element there.
  - At GVCF finalisation, GATK also leaves `AS_MQ`, `AS_FS` and `AS_SOR` empty. The port drops
    that slot instead, an older divergence documented in `allele_specific_site_statistics.rs` and
    `allele_specific_strand_bias.rs`, so this rule does not reach it.
- **Not covered.** The Picard tools (MergeVcfs, SortVcf, SplitVcfs, …) write through htsjdk-rs
  directly, so they keep an input's empty element, as Picard 3.5.0 does.
- **Not a list.** A key the header declares `Number=1` is written as GATK writes it, whatever commas
  it holds: FlowFeatureMapper copies the base qualities of `t0` (`t0=,7@9`) into such a key.
- **Goldens.** Only `mutect2_gvcf` carries it (`AS_MQ`, two records). Its test fills the golden's
  empty elements and nothing else, and `noodles_reader.rs` checks that every other VCF in the
  goldens parses strictly.
- **Covering arrays.** `run_array.py`'s `as-mq-missing-element` reads both forms of `AS_MQ` as one
  value, and no other key's (`limits.json`, Benjamin, 2026-12-22). Every other byte is compared.
- **Upstream.** Fixes are prepared for GATK (`AS_RMSMappingQuality`, `AS_StrandBiasTest`) and for
  htsjdk (`VCFEncoder` writing an empty element read back from a file). Once they are accepted,
  the divergence goes away.

**A total above 2^31 is not negative.** GATK's `MathUtils.sum(long[])` adds in an `int`. On a chr20
genome (2.63 G bases) its `CompareBaseQualities` writes `-156.2881` as the `%total` of the equal
qualities; the port writes the percentage, and the same counts. `DepthOfCoverage` takes its quartiles
with the same sum. Fix open upstream: broadinstitute/gatk#9146.

**Funcotator, on two odd inputs.** Whether a VCF is on b37 goes by the names and the lengths of its
contigs; GATK also compares the MD5s where the VCF's contig lines carry them. A gzipped table of a
`locatableXSV` source is refused when the sources are opened, where GATK fails at its first query.

**A pipe as a Spark tool's output receives the file.** Disq joins a Spark tool's parts in a file of
its own and gives it the output's name, so in GATK 4.7.0.0 a file takes the pipe's place and the
pipe's reader receives nothing (`PrintVariantsSpark` and `PrintReadsSpark`, measured). The port
writes into the pipe, as both do in the other tools. Over an old file or a link it does as GATK: a
new file has the name, and what the link led to is left alone.

**A folder that has the output's name is not deleted.** When a Spark tool writes reads to
`-O out.bam` and `out.bam` is a folder, GATK 4.7.0.0 deletes the folder with everything in it, puts the
file there and ends 0 (`PrintReadsSpark` to `.bam`, `.sam` and `.cram`, measured). The port leaves the
folder as it is and ends 3, and says that the output is an existing folder.

**What a failed HaplotypeCaller or Mutect2 run leaves can end elsewhere.** The refusal and the exit
status are GATK's, but the port drops the whole window of loci in which the walk failed, where GATK has
written the blocks that were over before the read. Measured on small files whose read cannot be read or
piled up in the middle of a contig:

- `HaplotypeCaller -ERC GVCF`, a read beyond the dictionary: 115 records in GATK, 114 in the port; the
  one more is the reference block `chr2:1-2700`.
- the same with `--disable-tool-default-read-filters true`, a read that starts with a deletion: 1 record
  (`chr1:1-4500`) and 0.
- without `-ERC GVCF`, the same two reads: the same records, 5 and 0.
- variants can be lost too, where the read that cannot be piled up comes after them in the same window: a
  read that ends in a deletion (`50M1D`) at `chr1:1469`, after two intervals' worth of calls: 9 records in
  GATK, the last at `chr1:1310`, and none in the port. Of 192 random inputs run by both, 189 left the same
  and 3 lost records this way.

**The partially determined PairHMM, `--use-pdhmm`, by default.** `--dragen-pd-pair-hmm-implementation
FASTEST_AVAILABLE` runs the Java kernel in the port. GATK takes GKL's where the CPU has AVX2 or AVX-512
and `libgomp.so.1` is there, as in the Broad's image. Measured on 128,505 pairs, 95 to 99.9 % of GKL's
answers have the Java kernel's bits and none is further than 5.7e-14; the 249 calls and the results file
are the same bytes, and the trace of `--debug-genotyper-output` differs in its last digits. Named
outright, `AVX_LOGLESS_CACHING` gives GKL's own bits (suite `gkl-pdhmm`), on any machine:

- without `libgomp` or AVX2, or at a `--native-dragen-pd-pair-avx-level` the CPU lacks, GATK stops and
  the port computes that level in software;
- GKL also lowers `--native-dragen-pd-pair-memory-limit` to the memory that is free, which moves the last
  digits of a few answers from one run to the next. The port keeps to the limit given;
- beside `--pair-hmm-implementation AVX_LOGLESS_CACHING`, GKL's PairHMM leaves the CPU rounding the
  smallest numbers to zero, and the port refuses (`PortLimitation`) a read unlikely enough to meet one.

**A VCF edited after it was indexed is refused where GATK answers with part of it.** Its lines are out
of order, or not where the index has them, and GATK's queries then miss some records in silence. Where
the port does not ask such a file in GATK's order it ends 3, "cannot be read as its index says", and the
message says to sort and index the file again. Benjamin decided on 2026-12-24 to keep the refusal: a
result that is short without a word is not one to copy.

| the file is read by | GATK 4.7.0.0, on small edited files and their `.vcf.gz` |
|---|---|
| `HaplotypeCaller --alleles` | 0; 208 calls for the sound file's 209 on two of them |
| `Mutect2 --alleles` | 0; 208 calls for 209 on one |
| `Mutect2 --germline-resource`, `--panel-of-normals` | 0; with a panel, 61 calls for 79 on one |
| `FastaAlternateReferenceMaker -V`, `--snp-mask` | 0; 22 bases otherwise on one |
| `GenomicsDBImport -V` | 0 with part of the file, or 2, "Error initializing GenomicsDBImporter" |
| `GroundTruthScorer --features-file` | 3 in other words, on the two files tried |

The other inputs of features (`--known-sites`, `--mask`, `--dbsnp`, `--resource`, `-V` with `-L`) are read
through the index and answer as GATK does, the missed records included.

**A damaged file that GATK takes for a shorter one is refused.** The port gives GATK's answer to a file
that is cut or altered, its exception or its result (suites `damaged-files`, `side-files` and
`reference-files`, run on GATK itself), but for the cases where GATK leaves out the rest, says nothing and
exits 0. There it ends 3, and the message says at which byte, or to index the file again:

| the file | what GATK 4.7.0.0 does |
|---|---|
| a BAM or a block-compressed VCF with an end-of-file block in its middle, as `cat a.bam b.bam` makes | stops at that block |
| a `.vcf.gz` read without its index, whose next block does not begin as a gzip member does | takes the damage for the end of the file (`GZIPInputStream`) |
| a `.tbi` that is cut or whose counts are altered | reads zeros past its end (`TabixReader`), and never returns from some |
| a `.crai` that is cut or altered | takes what is before the damage for the whole index (`Scanner` drops the `IOException`) |

GenomicsDBImport reads each sample through its index as GATK does. Where the index, a `.tbi` or a `.idx`,
does not lead to the lines, GATK imports fewer records without a message, and the port refuses the import
and leaves no workspace.

GATK also says nothing of a BAM or VCF cut between two blocks, or between two records of its last one, when
no index says how long it was. Nothing in such a file tells it from a whole one but the missing
end-of-file block; the port answers as GATK does.

**The reference is read in pieces of 256 kb** by HaplotypeCaller, Mutect2 and GenotypeGVCFs, where GATK's
cache takes 1 Mb. The bases are the same; a damaged FASTA is met at the piece that holds the damage, so
such a run can have written a few more records when it ends. Eight tools (CountReads, CountVariants,
LeftAlignIndels, SplitNCigarReads, LeftAlignAndTrimVariants, SelectVariants, ReblockGVCF,
UpdateVCFSequenceDictionary) exit 0 on an empty or cut FASTA whose index is sound, in GATK and in the
port, as long as no base is asked for.

## 6. Covering arrays that compare refusals only

An array row the reference refuses is compared like any other, so a tool can stand at share 1.000
with no accepted run behind it. Two do, because no row of theirs can be accepted offline in the
pinned image. `compare_measured.py` fails CI when a tool goes from some accepted rows to none.

| tool | why | what compares an accepted run |
|---|---|---|
| NVScoreVariants | the image has no python, so the import in `onStartup` fails before an input is opened | the `nvscorevariants` CI job, in the Broad image ([nvscorevariants.md](nvscorevariants.md)) |
| ParallelCopyGCSDirectoryIntoHDFSSpark | `runTool` demands `gs://` and `hdfs://` paths, then connects to an HDFS name node and lists the bucket | nothing: past those two refusals the port stops with its own `PortLimitation` (section 1) |

## Numeric arguments outside the values a covering array gives them

A covering array gives an argument the values its declaration or the tool's documentation allows, so
it says nothing of `-1`, of `0` where 0 means nothing, or of `NaN`. Two suites do: `argument-limits`
and `argument-limits-of-fixtures` run a command line of a tool with each of its numeric arguments at
-1, 0 and 1, or at -1.0, 0.0, 1.5 and NaN, and hold the port to GATK's files or its refusal.

- **What chose the tools.** A run of -1 and 0 over the numeric arguments of 187 tools, beside GATK
  4.7.0.0 on one Mac (2026-12-28); 21 more have none but those it leaves out, of threads, retries
  and buffers. `argument-limits-of-fixtures` holds the tools it found apart. That run is not in CI.
- **Not covered.** The 104 Picard tools whose array is not in this repository, at any of these
  values: `NaN` is refused for those that picard-rs runs, whose `CollectInsertSizeMetrics
  MINIMUM_PCT=NaN` keeps the orientations Picard drops; the others of the 187 at 1.5 and NaN; the
  arguments that set threads, `gcs-*` and deprecated ones. `--bam-partition-size` is tried at 1000
  in the place of 1, which makes one Spark task a byte.
- **HaplotypeCallerSpark** is in neither: the edges suite holds the values its region arguments
  refuse, one by one.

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
with no write-time regression. noodles-bgzf also cuts its blocks at 65,495 bytes of text and htsjdk at
65,498, so past the first block the offsets of a `.tbi` are others, and lead to the same records
(measured on a GVCF of 2.2 MB, 36 blocks in both). `VariantStreamWriter` (htsjdk_bgzf with the GKL deflater, used by
SelectVariants) writes GKL's bytes until the noodles migration moves it. Goldens and the scale
run compare decompressed content, not compressed bytes.
Which chunks a `.tbi` joins follows the block cuts too, so
the scale run computes the port's index again with GATK's cuts and wants GATK's, chunk for chunk
(`same_tabix_but_cuts`).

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
