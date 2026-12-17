# GIAB trio, whole genome: GATK 4.7.0.0 and the port

The trio is HG002 (son), HG003 (father) and HG004 (mother), on chr1-22 of GRCh38. Each sample
runs the germline chain, then the three are joint-called and filtered with VQSR, and hap.py v0.3.12
scores each sample against its GIAB v4.2.1 benchmark. Both sides run every step: GATK 4.7.0.0 is
the reference, and each port step reads the reference's output of the step before.

- Spec: `tools/giab/trio.json`.
- Shards, data, diffs and the report: `tools/giab/trio.py`.
- Workflow: `.github/workflows/giab-trio.yml`.

## Runs

Pending: the smoke run (chr20-22) and the genome run. Their links and tables go here.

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
