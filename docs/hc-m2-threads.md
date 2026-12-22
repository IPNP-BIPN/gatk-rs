# What one region leaves to the next

HaplotypeCaller (and `HaplotypeCallerSpark`, `RampedHaplotypeCaller`) and Mutect2 walk their loci
and call their regions on `RAYON_NUM_THREADS` threads, the cores by default, and write the bytes one
thread writes. GATK does both on one thread. This page lists everything a locus or a region shares
with those around it, and what keeps it in the reference's order. The loop is
`gatk_tools::in_order::call_regions`.

## The steps

| Step | Where | What |
| --- | --- | --- |
| Read | a thread of its own, in order | inflating, decoding, the transformers and filters |
| Downsample | calling thread, in order | the reads of a window of loci, and each draw of the downsampler |
| Walk a window | any thread | pileups, `isActive` at each locus |
| Take a window back | calling thread, in order | activity profile, where the regions are cut, the reads of each |
| Call a region | any thread | copying its reads, trimming, assembly, Smith-Waterman, PairHMM, genotyping, annotation, reference model |
| Finish a region | calling thread, in order | the genotyping engine's list of deletions, a region called again, what is written |
| Write | a thread of its own, in order | GVCF blocks, VCF text, compression |

At most `threads + 1` windows, `2 * threads` regions and some 2,500 reads not yet downsampled are out
at once, which is what bounds the memory.

A thread with nothing to call takes parts of the PairHMM matrix of a region that has a long one
(`gatk_engine::idle`), so that one dense region does not hold the run back on its own. A part is some
of its reads, or of its haplotypes with the partially determined PairHMM: each pair's likelihood is
computed from that pair alone, and the parts are put together in their order.

## What reaches past a region

| What | How it stays in order |
| --- | --- |
| The run's `java.util.Random`, the downsampler's draws | The calling thread draws. Before a draw, every region the reference calls first is finished, since a `QD` may draw from the same generator there. |
| The same generator, `QualByDepth` over 35 and `AS_QualByDepth` | HaplotypeCaller: the thread calls the region with a generator that is not the run's; if it moved, the region is genotyped again in its turn with the run's. Mutect2, where neither annotation is a default: genotyped in turn when one is asked for. |
| `upstreamDeletionsLoc`, which decides whether a `*` is kept | The thread uses an engine with an empty list. If a `*` was dropped for want of a deletion, one from an earlier region might have kept it, so the region is genotyped again in its turn. Otherwise the deletions it recorded join the run's list in its turn. Each `--ploidy-regions` engine has its own list. |
| `HaplotypeCallerSpark` without `--strict` | GATK has an engine per 5 kb shard: the list is emptied at the first region of each. |
| Contamination downsampling's generator (`Utils.getRandomDataGenerator()`) | Genotyped in turn. |
| `AllelePseudoDepth`'s memo of prior pseudo-counts | Genotyped in turn when that annotation is asked for. |
| `--bam-output` | Genotyped in turn: each region's reads are written as it is. |
| `--permutect-*-dataset` | Genotyped in turn. |
| Resources (dbSNP, `--comp`, germline resource, panel of normals) | Read on the calling thread as the region is cut, and handed to it. |
| Pileup detection's loci and mismatch counts, Mutect2's callable sites and F1R2 counts | Each window keeps its own; they are joined as the windows are taken back. |
| `--assembly-region-out` | The rows are made as the region is cut and written in its turn. |
| Files and lines written from inside a region: `--alm-path`, `--debug-assembly-region-state`, `--debug-assembly-variants-out`, `--debug-genotyper-output`, `--pair-hmm-results-file`, `--pdhmm-results-file`, `--haplotype-debug-histogram-output`, `--graph-output`, `--debug-graph-transformations`, `--capture-assembly-failure-bam`, `--flow-filter-alleles-debug-graphs`, `--print-pileupcalling-status`, an off ramp | The whole run is on one thread. |
| Scratch memory of PairHMM, Smith-Waterman and the genotype indices (`thread_local!`) | Per thread, and no result depends on what it held. |
| Kernel choice, quality and recalibration tables (`LazyLock`, `OnceLock`) | Written once, then read. |

"Genotyped in turn" leaves everything up to the likelihoods on the threads.

## The proof

- `python3 tools/coverage/thread_independence.py --port BINARY` runs every row of the four tools'
  covering arrays at 1 and 4 threads (`spark-threads` in CI).
- `--window DATA` runs HaplotypeCaller, VCF and GVCF, and Mutect2 on NA12878 chr20:10-14 Mb at 1, 2
  and 4 threads and at every core (`hc-m2-threads` in CI). One thread calls every region in its turn,
  so equal files are also the proof that a region called ahead is the region the reference calls.
- The tests of `in_order.rs` do the same on a traversal with draws, a failure in a window, a region
  refused in its turn, and a panic on a thread.
