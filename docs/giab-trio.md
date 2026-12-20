# GIAB trio, whole genome: GATK 4.7.0.0 and the port

The trio is HG002 (son), HG003 (father) and HG004 (mother), on chr1-22 of GRCh38. Each sample
runs the germline chain, then the three are joint-called and filtered with VQSR, and hap.py v0.3.12
scores each sample against its GIAB v4.2.1 benchmark. Both sides run every step: GATK 4.7.0.0 is
the reference, and each port step reads the reference's output of the step before.

- Spec: `tools/giab/trio.json`.
- Shards, data, diffs and the report: `tools/giab/trio.py`.
- Workflow: `.github/workflows/giab-trio.yml`.

## Runs

- **Smoke, chr20-22:** [run 50142457040](https://github.com/IPNP-BIPN/gatk-rs/actions/runs/50142457040),
  port 9d2037ae (`perf/apply-bqsr-stream`). hap.py gives the same TP, FN, FP and F1 for GATK and
  the port on all three samples, SNP and INDEL, ALL and PASS (for example HG002 SNP PASS F1
  0.990988, INDEL PASS 0.982238 on both sides). HaplotypeCaller runs in 0.5 to 0.6 h of wall per
  sample against 3.7 to 4.8 h for GATK. ApplyVQSR is the exception: the port took 2,346 s (SNP) and
  107 s (INDEL) against 6 s for GATK, with identical output; fixed in
  [#1806](https://github.com/IPNP-BIPN/gatk-rs/pull/1806) (3.3 s locally). VariantRecalibrator's
  `##GATKCommandLine` dropped the `--resource` tag attributes; fixed in
  [#1805](https://github.com/IPNP-BIPN/gatk-rs/pull/1805).
- **Genome, chr1-22:** pending.

## What differed on HG002 chr20, run 49826068166, and why

That run gave identical hap.py counts on both sides. Its two `calls.vcf.gz` still differ in 29,368
lines, which fall into two classes. Neither is a difference in what the port computes from a given
read set.

### 1. The order of the random draws (29,364 lines)

GATK keeps one `java.util.Random` per JVM, seeded `47382911` (`Utils.java:52-53`); the seed is
fixed in 4.7.0.0. HaplotypeCaller draws from it in two places:

- `QualByDepth.fixTooHighQD`: when a site's QD is 35 or more, QD becomes 30 plus a Gaussian draw
  times 3.
- `ReservoirDownsampler`: one `nextInt` per read past the 50th at one alignment start, counted after
  the read filters.

On chr20, after HaplotypeCaller's filters, 15 starts hold more than 50 reads, 488 reads in all. All
of them lie in two places, 28,745,679-28,841,071 and 31,061,401-31,069,130.

What the two sides drew, found by replaying `java.util.Random(47382911)`:

- **GATK.** Its jittered QDs are draws 0, 1, 2, ... of the pure Gaussian stream, site after site
  (62,642 is 25.36, 63,117 is 28.73, and so on). It draws for the downsampler only when the reads
  at a deep start are pulled.
- **The port.** Its jittered QDs are the same stream moved 484 steps on, from the first site. It
  made the downsampler's draws for the whole contig before its first QD draw.

The cause in the port is in `traverse_with_pileups`
(`crates/gatk-engine/src/assembly_region_walker.rs:549`). It walks the whole read shard, which is
one contig, through `walk_loci` before any region is genotyped. That walk draws for the downsampler,
while GATK draws lazily as its iterator pulls reads. Two local runs of the same port binary show
it:

- with `-L chr20`, the port gives 33.56 and 33.57 at 62,642 and 63,117, its values in the CI run;
- with `-L chr20:1-70000`, which holds no deep start, it gives 25.36 and 28.73, GATK's.

Every line this explains:

| Lines | Where | What differs |
|---|---|---|
| 29,253 | everywhere | QD only: the jittered value is a different draw |
| 109 | the two deep stretches | DP, AD, PL, QUAL and the rank sums: the reservoir kept other reads |
| 2 | 31,065,184 (port only) and 31,065,356 (GATK only) | the same: a call is made on one side only |

This does not reach the trio. HaplotypeCaller with `-ERC GVCF` turns QualByDepth off
(`HaplotypeCallerEngine.java:265-277`), so the downsampler is its only consumer of the stream, and
QD is drawn in GenotypeGVCFs, which downsamples nothing. The fix in the port is to draw for the
downsampler in GATK's order, region by region. It is not Java's to fix: GATK is deterministic in
the order it has. The fix is [#1803](https://github.com/IPNP-BIPN/gatk-rs/pull/1803): on
chr20:28,000,000-32,000,000 the port's VCF is then identical to GATK's (0 diff lines over 28,536
records, against 3,169 before), at about 16% more wall time on whole chr20.

### 2. GATK's native kernel against its Java one (4 lines)

At 29,076,807, 29,076,849, 30,403,190 and 30,403,284, the reads are the same on both sides. The
hom-alt PL differs by 6 to 10, and QUAL by as much. I ran GATK 4.7.0.0 on an arm64 Mac, where GKL's
AVX kernels do not load and GATK uses its Java PairHMM and Smith-Waterman. With
`-L chr20:29070000-29085000 -L chr20:30395000-30410000` on the same BAM, it gives the port's values
at all four sites, and its VCF over both intervals is identical to the port's. So in CI these lines
are GATK's GKL native kernels on x86 against GATK's own Java kernels, which the port reproduces.
Which kernel the port should match is #1734's question.

## What differed on the chr20-22 smoke run, run 50099250712

From GatherVcfs on, both sides are identical: GatherVcfs, both VariantRecalibrator runs (`.recal`
and `.tranches`), both ApplyVQSR runs, and before them GenotypeGVCFs on all 4 shards.
BaseRecalibrator and ApplyBQSR are byte-identical on all 12 sample shards.

### Steps whose bytes differ but whose content does not

- **MarkDuplicatesSpark**, 12 of 12 shards. `md.bam` holds the same records (the decoded
  comparison) and `md.metrics` the same numbers. Only `md.bam.bai` and `md.bam.sbi` differ: both
  store BGZF virtual offsets, and the two sides compress the BAM into different blocks.
- **GenomicsDBImport**, 4 of 4 shards. Every TileDB file has the same sha256 on both sides. Each
  fragment directory and `genomicsdb_meta_<uuid>.json` is named after a random UUID and a timestamp,
  so the names differ between any two runs, GATK's included. `vcfheader.vcf` differs in its
  `##GATKCommandLine` line only.

### HaplotypeCaller, 13 lines in 5 of 12 shards

- 10 lines differ in PL, GQ or QUAL only (HG002 chr20:28833232, 30403284 and two more; HG003
  chr20:26079969, 29404930, 61031816, 61031828; HG004 chr20:29400594, 29400612).
- 1 line differs in AD, DP, SB and MQRankSum as well (HG002 chr20:30403190). AD counts the reads whose
  likelihoods favour one allele, so it moves with the PairHMM.
- 1 site has its two ALTs in the other order (HG003 chr22:15950572: GATK `T,A`, the port `A,T`).

**Cause: the x86 JVM's `Math.log10`, not the port and not GKL.** All 12 sites were rerun with GATK
4.7.0.0 in the oracle image (x86-64), on windows of GATK's own analysis-ready BAM around each site,
uploaded by run 50142457040:

| GATK 4.7.0.0, same BAM, chr20:30403190 (HG002) | QUAL | AD |
|---|---:|---|
| x86, default (GKL AVX PairHMM and Smith-Waterman) | 173.64 | 28,9 |
| x86, Java PairHMM and Java Smith-Waterman | 173.64 | 28,9 |
| x86, `-XX:+UnlockDiagnosticVMOptions -XX:DisableIntrinsic=_dlog10` | 167.64 | 30,9 |
| arm64 (Apple M4 Max), default | 167.64 | 30,9 |
| the port, x86-64 or arm64 | 167.64 | 30,9 |

Turning off the `log`, `exp` or `pow` intrinsic changes nothing; turning off `log10` alone gives the
port's line. On all 12 sites, the window reproduces CI's GATK line, and GATK with the `log10`
intrinsic off gives the port's line exactly, the chr22 ALT order included.

HotSpot on x86 computes `Math.log10` with an intrinsic that may differ from `StrictMath.log10` in the
last bit (the Java specification allows 1 ulp); on arm64 it does not. GATK calls `Math.log10` on the
genotyping path, `LoglessPairHMM` included, so its calls depend on the CPU it runs on. The port
computes `StrictMath`'s value on every CPU, so it gives GATK's arm64 output everywhere.

**Decision (Benjamin, 2026-12-18): the port keeps `StrictMath`'s `log10`,** the value GATK gives on
arm64 and on x86 with the intrinsic off. It does not emulate x86's intrinsic. These lines are
explained divergences, and the attribution step labels them on every run.

Upstream: [broadinstitute/gatk#8338](https://github.com/broadinstitute/gatk/issues/8338), open since
2023, reports the same thing for HaplotypeCaller (x86 against arm) and asks for `StrictMath`; a
maintainer declined on performance grounds. No new Java PR, the issue is linked instead.

The section 2 explanation above (GKL's native kernels) was wrong: the arm64 run that matched the port
had the Java kernels and also the strict `log10`; this x86 test separates the two.

The workflow's attribution step (`trio.py attribute`) now reruns GATK with the intrinsic off as well,
so each difference of the genome run gets its verdict in the report.

### A divergence in the port's error handling

GATK 4.7.0.0 refuses an unindexed block-compressed feature input ("An index is required but was not
found ... Try running IndexFeatureFile"), exit 2. The port's VariantRecalibrator ran on the same
inputs. That is a port bug, fixed in [#1804](https://github.com/IPNP-BIPN/gatk-rs/pull/1804).
