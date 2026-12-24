# Phase 0: GATK 4.7.0.0 and the port at 9ba314e5b, x86-64

Runs: [51532797572](https://github.com/IPNP-BIPN/gatk-rs/actions/runs/51532797572) (passes 1 and 2) and
[51539361932](https://github.com/IPNP-BIPN/gatk-rs/actions/runs/51539361932) (pass 3), artifact `phase0`.
Run 51528985701 measured only the port (GATK did not start in the pinned image) and is void for GATK.
Commands: `measure.py`, by case name. A measurement, not a golden. `.idx` files differ everywhere and were not compared further.

| Point | Case | GATK | Port | Class |
|---|---|---|---|---|
| A1 FlowBasedHMM | A1.FlowBasedHMM.* | exit 0, 28 s | PortLimitation | to do |
| A2 GVCF with a feature | A2.gvcf, A2.gvcfgz | exit 3, `IllegalArgumentException: GVCF assumes that the VariantContext has genotypes`, header left on disk | PortLimitation | to do: GATK's failure |
| A2 GVCF without a feature | R3.A2.empty* | exit 0, header only | PortLimitation | to do |
| A2 malformed bands | R3.A2.bands.* | exit 1, `Argument GQBands has a bad value: are malformed: ...` | PortLimitation | to do |
| A3 FASTEST_AVAILABLE, libgomp | A3.pd, A3.d378 | native kernel; VCF and results file as the Java kernel's | same bytes as GATK's Java kernel | see below |
| A3 AVX_LOGLESS_CACHING, no libgomp | A3.*.pinned.AVX_LOGLESS_CACHING | exit 2, `Machine does not support OpenMP AVX PairHMM.` | PortLimitation | to do |
| A3 the same where no PDPairHMM runs | A3.m2.*, A3.hc.nopd.avx | exit 0; Mutect2 as with LOGLESS_CACHING | PortLimitation | to do: refused for nothing |
| A4 consolidate on update | A4.update-consolidate | exit 0 | PortLimitation | to do |
| A4 header with variant | A4.header-variant | exit 3, `ArithmeticException: / by zero` | PortLimitation | to do: GATK's failure |
| A4 relative header; two samples in a map stream; `.` in AD, PGT, FT; GT 0/7; relaid vidmap or callset | A4.* | exit 0 | PortLimitation | to do |
| A4 GVCF whose header has no INFO DP | A4.plain, A4.update | no INFO DP | **writes `DP=19`, no message** | to do, silent |
| A4 each side reads the other's workspace | R3.A4.cross.* | reads as its own | reads as its own | done for plain and updated |
| A5 .vcf.gz, .bcf output | A5.out.* | exit 0 | not run here | to do |
| A5 BCF input | A5.in.bcf, R3.A5.in.bcf22 | BCF 2.1 (GATK's own): exit 1, pysam reads only 2.2; BCF 2.2: exit 0 | not run here | to do, both answers |
| A6 .gzi present, absent; .fai absent | A6.bgz, nogzi, nofai | exit 0, same bytes as from the plain FASTA | PortLimitation | to do |
| A6 .gzi damaged | A6.badgzi | exit 3, `SAMException: Error loading GZI index` | PortLimitation | to do |
| A6 gzip that is not BGZF | A6.plain | exit 3, `IllegalArgumentException: Number of elements must be greater than 0` | PortLimitation | to do |
| A7 getSource, genotype.A | A7.* | exit 0; `"Unknown"` matches in VariantFiltration and SelectVariants, `"eval"` does not in VariantEval | PortLimitation; VariantEval gives GATK's exception class | to do |
| A7 `--mask` with counts.tsv, seg, refseq, pileup, rd, baf | mask.* | exit 0 | PortLimitation | to do |
| IndexFeatureFile on seg, refseq, interval_list, table, gff3 | index.* | exit 0, writes the .idx | **exit 2 in GATK's own words** (`no suitable codecs found`) | to do, not in the list |
| B1 strict, shuffle, sharded duplicates, PileupSpark, Concordance | B1.* | same bytes | same bytes | these commands do not reproduce the documented differences |
| B1 MarkDuplicatesSpark ungrouped | B1.markdup-ungrouped | | same BAM; `.sbi` and `.bai` differ | to do |
| B2 VCF edited after indexing | B2.*.fwd | loses records | **HaplotypeCaller and FastaAlternateReferenceMaker differ, no message** | fix is in goal/perf-vcf, not in main |
| B4 the 8 Spark debug files | R3.B4.* | exit 0; stable over two runs except `--graph-output` (vertex ids); region state and PairHMM files stop at a multiple of 8192 bytes; no histogram file; `alm-path` and `debug-assembly-variants-out` empty | PortLimitation | to do: the refusal's reason does not hold |
| B4 interval list, update path | B4.interval-list | exit 0, same list | same | already works, the fixture is missing |
| known-limits: JavaScript filter, DepthOfCoverage, `-L unmapped`, CRAM on Spark, `--mask` table and GFF3 | doc.* | same content | same content (CRAM: same records, other bytes) | the document is out of date |
| drop-in: BLOCK gather, OverclippedReadFilter, `-L` vcf.gz, BCF, merge-contigs | doc.*, A4.merge-contigs | same content | same content, but for the INFO DP above | the document is out of date |

## The native PDPairHMM

`PdhmmBits.java`, 128,505 read and haplotype pairs of the A3.pd command, GKL against GATK's Java kernel:

| GKL level | same bits | largest difference in log10 |
|---|---|---|
| SCALAR | 128,491 | 5.7e-14 |
| AVX2 | 128,052 | 5.7e-14 |
| AVX-512 | 127,881 | 5.7e-14 |

All agree at the 7 digits of `--pdhmm-results-file`, and the VCFs (249 records) are the same. So GATK's own answer moves with
the CPU below the printed digits; this command does not show it in an output, and one command does not prove none can.
