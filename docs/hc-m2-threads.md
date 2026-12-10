# HaplotypeCaller and Mutect2 on several threads

HaplotypeCaller and Mutect2 call their active regions on several threads, and their output is the
same bytes as a one-thread run. This page lists what a region shares with the regions around it,
and how each item stays deterministic.

## The phases

1. **Sequential: the traversal.** Reading, downsampling, the activity profile and cutting the
   regions (`traverse_with_pileups`). Every downsampler draw from the run's `java.util.Random` is
   taken here, in the order it was taken before. Filling each region with its reads stays on the
   calling thread too: the filler is an `Rc` iterator.
2. **Parallel: one region per task.** Assembly, PairHMM likelihoods, genotyping and annotation
   (`hc_region::call_region`, `mutect2::call_region`). The calling thread hands out filled regions
   and at most `2 × threads` are out and not yet taken back (`region_pool::ordered`).
3. **Sequential: commit in region order.** Each result is taken in the order of the regions. The
   VCF writer, gVCF reference-block merging (`gvcf_blocks`) and everything else after
   `call_variants` returns are unchanged.

## What reaches past a region, and how it stays deterministic

| Item | Where | Handling |
| --- | --- | --- |
| The run's `java.util.Random`, downsampler draws | `traverse_with_pileups` | Sequential phase. Unchanged. |
| The run's `java.util.Random`, `QualByDepth`'s `fixTooHighQD` Gaussian (QD over 35) and `AS_QualByDepth` | annotation, per call | **Speculate.** A worker calls the region with a generator that is not the run's. If the generator moved, the region is called again at commit with the run's generator, in region order. If it did not move, nothing drew, and the result stands. |
| `upstreamDeletionsLoc`, which decides whether a spanning-deletion allele `*` is kept | `GenotypingEngine`, one per ploidy | **Speculate.** A worker uses a copy with an empty list that logs each `recordDeletions` and flags any `isVcCoveredByDeletion` query. If nothing queried the list, the result stands and the log is replayed into the run's engine at commit. Otherwise the region is called again at commit. Each `--ploidy-regions` engine keeps its own list, as before. |
| Contamination downsampling (`Utils.getRandomDataGenerator()`, one Well19937c) | per event, while genotyping | **One thread.** It draws on every region and the draws change the reads genotyped. |
| `AllelePseudoDepth`'s memo of prior pseudo-counts | annotation | **One thread** when the annotation is asked for. GATK's memo aliasing zeroes it from the first site with no evidence (see `allele_pseudo_depth.rs`), so later sites depend on earlier ones. |
| Side outputs written as regions go: `--bam-output`, `--alm-path`, `--debug-assembly-region-state`, `--debug-assembly-variants-out`, `--pair-hmm-results-file`, `--pdhmm-results-file`, `--haplotype-debug-histogram-output`, ramps | `RefCell`s | **One thread.** |
| Files a region writes as it goes: `--graph-output`, `--debug-graph-transformations` (DOT files in the working directory), `--capture-assembly-failure-bam`, `--flow-filter-alleles-debug-graphs` | assembler, allele filter | **One thread** (`hc_region::writes_files`). |
| `HaplotypeCallerSpark` without `--strict` | one `call_variants` per 5 kb shard | **One thread**: a pool per shard would cost more than it gives. |
| Debug prints: `--debug-genotyper-output` and pileup detection's `debug_stdout` | `thread_local!` buffers | **One thread.** A worker's lines would land in its own thread's buffer and be lost. |
| Permutect datasets (`--permutect-*-dataset`) | Mutect2, appended per call | **One thread.** |
| `--assembly-region-out` rows, pileup-detection mismatch tags, `--sample-name` read filtering | before a region is called | Sequential phase, as before. |
| Mutect2's callable-site count, F1R2 counts, pileup quality buffers | `isActive` | Sequential phase, as before. |
| PairHMM row scratch, fgkl Smith-Waterman scratch | `thread_local!` | Per thread, and reset per call. Order-independent. |
| fgkl PairHMM kernel choice, GKL variant, BAQ and recalibration tables | `LazyLock` / `OnceLock` | Read-only after first use. |
| `ReadThreadingAssembler`'s debug histograms | `Arc<Mutex<…>>` (was `RefCell`) | Only with the histogram output, which keeps to one thread. |

No item needed a change of output. A region whose result could depend on a neighbour is called
again where the one-thread run would have called it, from the same state.

**How often a region is called again** is printed under `GATK_RS_REGION_CHECK`. On the chr20
window it is rare:

| Run | Regions | Called again |
| --- | --- | --- |
| HaplotypeCaller | 19,595 | 339 (1.7 %) |
| HaplotypeCaller `-ERC GVCF` | 19,595 | 72 (0.4 %) |
| Mutect2 | 19,751 | 0 |

## Threads

- **The knob is `RAYON_NUM_THREADS`**, the variable that already sizes bwa-mem4's pool
  (`docs/spark-parallel.md`). Without it, the tools use every core. One thread runs the same loop
  as before this change.
- **`--native-pair-hmm-threads`** is GATK's thread count for the native (GKL, OpenMP) PairHMM
  inside one region, 4 by default. The port has no OpenMP kernel, so it still changes nothing, as
  before.
- **GATK's own HaplotypeCaller and Mutect2** call regions on one thread. GATK parallelises them only
  as `HaplotypeCallerSpark`, over shards, or by scattering intervals.
- **Default: every core.** The output does not depend on the thread count (the gate below), so
  nothing is gained by defaulting to one.

## Memory

At most `2 × threads` regions are out at once: being called, or called and waiting for an earlier
one. Each holds its reads and one copy of them (kept for a call again). The traversal's memory does
not change with the thread count. See the measurements for peak RSS.

## Measurements

All runs are on a 16-core Apple M-series Mac, with the `dist` profile and NA12878 (1000 Genomes high
coverage, GRCh38). Outputs are byte-identical at every thread count. The VCF, `.tbi` and Mutect2's
`.stats` all match, run with `--add-output-vcf-command-line false`.

**Full chr20 (64 Mb)**

| Tool | Threads | Wall s | User s | Peak RSS MiB |
| --- | --- | --- | --- | --- |
| HaplotypeCaller | GATK 4.7.0.0, OpenJDK 17 | 5,892 | 5,883 | 2,614 |
| HaplotypeCaller | before (#1734) | 401 | 405 | 680 |
| HaplotypeCaller | 1 | 401 | 406 | 695 |
| HaplotypeCaller | 4 | 290 | 523 | 850 |
| HaplotypeCaller | 8 | 240 | 521 | 927 |
| HaplotypeCaller | 16 | 227 | 554 | 1,141 |
| Mutect2 | GATK 4.7.0.0, OpenJDK 17 | 4,240 | 4,249 | 1,201 |
| Mutect2 | before (#1734), two runs | 578, 579 | 580, 583 | 15,243 |
| Mutect2 | 1, two runs | 592, 566 | 595, 570 | 15,241 |
| Mutect2 | 4 | 341 | 631 | 15,261 |
| Mutect2 | 8 | 287 | 641 | 15,340 |
| Mutect2 | 16 | 258 | 673 | 15,463 |

Mutect2's 15 GiB peak was there before this change, at one thread too. It came from the palindrome
(ITR) clipper, on by default: it can move a read's start past the next one's, so each contig was
walked whole with every read of it held. The walk now goes a window at a time and checks the order;
a contig the order breaks is walked whole again, the generator, the F1R2 counts and the callable
sites restored first. Full chr20 then peaks at 891 MiB at one thread and 1,517 MiB at 16 (15,240 and
15,459 before), output
byte-identical with and without `--f1r2-tar-gz`.

**One thread against before.** HaplotypeCaller `-ERC GVCF` on the window, five interleaved pairs:
32.32 s before and 32.33 s after, on average. The chr20 rows above agree within run-to-run noise.

**The chr20:10-14 Mb window, from the gate (wall s)**

| Tool | 1 | 2 | 4 | 16 |
| --- | --- | --- | --- | --- |
| HaplotypeCaller | 16.8 | 13.9 | 11.5 | 8.7 |
| HaplotypeCaller `-ERC GVCF` | 32.1 | 23.9 | 16.0 | 10.9 |
| Mutect2 | 25.1 | 21.2 | 17.1 | 14.1 |

**The ceiling is the traversal.** It stays on one thread: walking every locus, the activity
profile, downsampling and filling the regions. HaplotypeCaller's traversal alone
(`--just-determine-active-regions`) takes 6.7 s of the window's 16.8 s, so no thread count takes
the window under about 7 s. A sample of a 16-thread gVCF run finds the calling thread in
`traverse_with_pileups` for three quarters of its samples while the workers wait.

Two ways past it, not in this change:
- **Overlap the traversal with the calls.** Today each contig's traversal ends before its first
  region is called.
- **Walk shards speculatively**, as regions are called now: a shard whose downsampler drew from the
  generator is walked again in order.

## The gate

`tools/coverage/thread_independence.py --window DATA` runs HaplotypeCaller (VCF and `-ERC GVCF`) and
Mutect2 on NA12878 chr20:10-14 Mb (`tools/validation/fetch-data.sh`). It runs each at 1, 2 and 4
threads and at every core, and compares every output file byte for byte. The runs pass
`--add-output-vcf-command-line false`, so no command-line header line differs. It then runs once
more at every core with `GATK_RS_REGION_CHECK=1`: each region a worker called is called again on the
calling thread and must agree. The `hc-m2-threads` CI job runs it.
