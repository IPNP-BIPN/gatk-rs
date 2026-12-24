# Phase 0: GATK 4.7.0.0 and the port at 9ba314e5b, x86-64

Runs: [51532797572](https://github.com/IPNP-BIPN/gatk-rs/actions/runs/51532797572) (passes 1 and 2) and
[51539361932](https://github.com/IPNP-BIPN/gatk-rs/actions/runs/51539361932) (pass 3) and
[51543098169](https://github.com/IPNP-BIPN/gatk-rs/actions/runs/51543098169) (pass 4),
[51546467424](https://github.com/IPNP-BIPN/gatk-rs/actions/runs/51546467424) (pass 5),
[51548355077](https://github.com/IPNP-BIPN/gatk-rs/actions/runs/51548355077) (pass 6) and
[51554109211](https://github.com/IPNP-BIPN/gatk-rs/actions/runs/51554109211) (pass 7), artifact `phase0`.
Run 51528985701 measured only the port (GATK did not start in the pinned image) and is void for GATK.
Commands: `measure.py`, by case name. A measurement, not a golden. `.idx` files differ everywhere and were not compared further.
Every row is measured unless it says deduced, read or not verified. The census of refusals is in `census/`: 66 direct
sites, 55 calls of helpers, 323 lines of the widest net. Only the refusals of the rows below were run.

| Point | Case | GATK | Port | Class |
|---|---|---|---|---|
| A1 FlowBasedHMM | A1.FlowBasedHMM.* | exit 0, 28 s | PortLimitation | to do |
| A2 GVCF with a feature | A2.gvcf, A2.gvcfgz | exit 3, `IllegalArgumentException: GVCF assumes that the VariantContext has genotypes`, header left on disk | PortLimitation | to do: GATK's failure |
| A2 GVCF without a feature | R3.A2.empty* | exit 0, header only | PortLimitation | to do |
| A2 malformed bands | R3.A2.bands.* | exit 1, `Argument GQBands has a bad value: are malformed: ...` | PortLimitation | to do |
| A3 FASTEST_AVAILABLE, libgomp | A3.pd, A3.d378 | native kernel; same VCF and `--pdhmm-results-file` as the Java kernel, other `--debug-genotyper-output` | same VCF and results file as GATK's Java kernel | see below |
| A3 AVX_LOGLESS_CACHING, no libgomp | A3.*.pinned.AVX_LOGLESS_CACHING | exit 2, `Machine does not support OpenMP AVX PairHMM.` | PortLimitation | to do |
| A3 the same where no PDPairHMM runs | A3.m2.*, A3.hc.nopd.avx | exit 0; Mutect2 as with LOGLESS_CACHING | PortLimitation | to do: refused for nothing |
| A4 consolidate on update | A4.update-consolidate | exit 0 | PortLimitation | to do |
| A4 header with variant | A4.header-variant | exit 3, `ArithmeticException: / by zero` | PortLimitation | to do: GATK's failure |
| A4 relative header; two samples in a map stream; `.` in AD, PGT, FT; GT 0/7; relaid vidmap or callset | A4.* | exit 0 | PortLimitation | to do |
| A4 GVCF whose header has no INFO DP | A4.plain, A4.update | no INFO DP | **writes `DP=19`, no message** | to do, silent; the reader of `gendb://`, in main too |
| A4 the same with INFO DP declared | R4.A4.dpdecl, dpgiven | `DP=19` | same | done |
| A4 each side reads the other's workspace | R3.A4.cross.* | reads the port's as its own | reads GATK's as its own | done for the layout, on plain and updated; the INFO DP above aside |
| A5 .vcf output | A5.out.vcf, R5.A5.out.vcf | exit 0, 473 records | same bytes | done |
| A5 .vcf.gz, .bcf output | A5.out.*, R5.A5.out.* | exit 0 | PortLimitation | to do |
| A5 BCF input | A5.in.bcf, R3.A5.in.bcf22 | BCF 2.1 (GATK's own): the Python fails, "Tool returned: 1", exit 0 and no output; BCF 2.2: 473 records scored, as from the VCF | BCF 2.1: PortLimitation. BCF 2.2, compressed: **`Error running NVScoreVariants Python command: Could not parse the position ''`, "Tool returned: 1", exit 0, no output** | to do; the BCF check looks at the first bytes only, which are BGZF's, so the failure passes for GATK's Python and exits 0 |
| A6 .gzi present, absent; .fai absent | A6.bgz, nogzi, nofai | exit 0, same bytes as from the plain FASTA | PortLimitation | to do |
| A6 .gzi damaged | A6.badgzi | exit 3, `SAMException: Error loading GZI index` | PortLimitation | to do |
| A6 gzip that is not BGZF | A6.plain | exit 3, `IllegalArgumentException: Number of elements must be greater than 0` | PortLimitation | to do |
| A7 getSource, genotype.A | A7.* | exit 0; `"Unknown"` matches in VariantFiltration and SelectVariants, `"eval"` does not in VariantEval | PortLimitation; VariantEval gives GATK's exception class | to do |
| A7 `--mask` with counts.tsv, seg, refseq, pileup, rd, baf | mask.* | exit 0 | PortLimitation | to do |
| IndexFeatureFile on seg, refseq, interval_list, table, gff3 | index.* | exit 0, writes the .idx | **exit 2 in GATK's own words** (`no suitable codecs found`) | to do, not in the list |
| B1 strict, shuffle, sharded duplicates, PileupSpark, Concordance | B1.* | same bytes | same bytes | these commands do not reproduce the documented differences |
| B1 MarkDuplicatesSpark, several partitions | R5.B1.ungrouped, R6.B1.markdup | | same BAM and metrics; `.sbi`, and `.bai` of the sorted BAM, differ | to do |
| B1 PathSeqFilterSpark, several partitions | R5.B1.pathseq* | twice the same | **another read of a set of duplicates is kept: 4 paired and 2 unpaired records differ, no message** | to do, silent; `spark-parallel.md` says the paired output is the same. `PSFilter.java:164-173` keeps the first read that the shuffle gives (deduced). Fixed in goal/perf-spark-int4 at 7540943ea: its reads are GATK's in GATK's order (its arm64 build against R5's files) |
| B1 HaplotypeCallerSpark GVCF, several partitions | R6.B1.default.gvcf.* | twice the same, blocks end where a partition does | **30 lines of 1,392: the blocks are joined, no message** | to do, silent, not in the documents, and the same 30 lines at goal/perf-spark-int4's 7540943ea. `VariantsSparkSink.java:127` combines the blocks partition by partition (deduced) |
| B1 HaplotypeCallerSpark `--strict` GVCF, several partitions | R5.B1.strict* | twice the same; `--shuffle` gives another file | **30 lines of 1,392, with `--shuffle` or without, no message** | to do, silent; the document names `--shuffle` only, and 7540943ea still differs by 30 lines in both |
| B1 HaplotypeCallerSpark VCF, several partitions | R6.B1.default.vcf.* | two runs differ in QD (a random draw above 35, taken in the order of the threads: deduced) | same but for QD | QD not reproducible there; its Java line and witness are still to write |
| B1 PileupSpark, sharded duplicates, several partitions | R5.B1.pileup, R5.B1.sharded-dup | exit 0 | same bytes | not reproduced on these files |
| B2 VCF edited after indexing | B2.*.fwd | two calls and one base the port does not write | **HaplotypeCaller and FastaAlternateReferenceMaker answer otherwise, no message** | the refusal is in goal/perf-vcf, not in main |
| B2 Mutect2, GenomicsDBImport | B2.m2-pon.fwd, B2.gdb.i_fwd | same as the port | same | these files do not show it |
| B2 GroundTruthScorer, records moved past the interval | R7.B2.scorer.allup | exit 0, 28 reads scored | **exit 0, 27 reads, no message** | the refusal is in goal/perf-vcf, not in main |
| B2 GroundTruthScorer, records moved into the interval | R7.B2.scorer.alldown | exit 0, 27 reads scored, the moved records not seen | **exit 0, 17 reads, no message** | as above. Four smaller edits (up, down, swap, head) change neither answer |
| B4 the 8 Spark debug files | R3.B4.*, R4.B4.parts.* | exit 0. Default partitions, two runs: stable but for the vertex ids of `--graph-output`. `--bam-partition-size 1000000`, three runs: all empty but the graph. No histogram file | PortLimitation, "no stable bytes" | open: no two runs differ beyond the ids, so the refusal is not proven |
| B4 walker's `--debug-genotyper-output`, `--graph-output` | R3.B4.walker.* | | last digits, vertex ids | explained: `calls-log10-cpu` and `identity-hashes` in limits.json (deduced for these rows) |
| B4 interval list, update path | B4.interval-list | exit 0, same list | same | already works, the fixture is missing |
| A7 JEXL map literal | doc.select-map | exit 0 | PortLimitation | to do, not in the list |
| FlowBasedHMM in HaplotypeCaller and Mutect2 | | | ported, suite hc-flow | read, not run here |
| known-limits: JavaScript filter, DepthOfCoverage table, library and deletions, `-L unmapped`, CRAM on Spark, `--mask` table and GFF3 | doc.* | same content | same content (CRAM: same records, empty blocks of 20 bytes against 18) | the document is out of date on these; the gene list of DepthOfCoverage still differs in the replay |
| drop-in: BLOCK gather, OverclippedReadFilter, `-L` vcf.gz, BCF, merge-contigs | doc.*, A4.merge-contigs | same content | same content, but for the INFO DP above | the document is out of date |
| B3 messages made of a Rust value's Debug text | internal_messages.py | | 337 places (333 on one line): 81 given as GATK's USER ERROR, 2 under a Java class, 17 PORT_FAILURE, 5 PORT_LIMITATION, 16 in tests, 216 passed up to a caller | read, not run; to do, the 83 first: they pass the port's text for GATK's |

## The native PDPairHMM

`PdhmmBits.java`, 128,505 read and haplotype pairs of the A3.pd command, GKL against GATK's Java kernel:

| GKL level | same bits | largest difference in log10 |
|---|---|---|
| SCALAR | 128,491 | 5.7e-14 |
| AVX2 | 128,052 | 5.7e-14 |
| AVX-512 | 127,881 | 5.7e-14 |

All agree at the 7 digits of `--pdhmm-results-file`, and the VCFs (249 records) are the same. A file of whole doubles is not:
`--debug-genotyper-output` (R4.A3.doubles, 207,783 lines, identity hashes set aside), against GATK's Java kernel:

| | lines that differ | largest difference |
|---|---|---|
| GATK, FASTEST_AVAILABLE (AVX-512) | 3,096 | 2.8e-13 |
| GATK, GKL at SCALAR | 208 | 1.1e-13 |
| the port | 212 | 1.1e-13 |

One more line of FASTEST_AVAILABLE is not a last digit: a BQD candidate reads `n1=58 ... Ph(E)=1862.73` where the Java kernel
has `n1=57 ... Ph(E)=1841.70`. A comparison near a tie went the other way; the call did not change here, and another could.

So GATK's default answers otherwise with libgomp and AVX than without, and with the AVX level. No VCF
measured here shows it. A CPU without AVX was not run: GKL loads without checking, and SCALAR stands for it (deduced).
