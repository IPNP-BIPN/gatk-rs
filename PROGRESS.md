# Progress

The running log of the port and its performance work, updated at each step. Which tools are ported
and with what evidence is in [docs/STATUS.md](docs/STATUS.md). What the port still refuses is in
[docs/known-limits.md](docs/known-limits.md). What is blocked waiting on a decision or on data is in
[BLOCKERS.md](BLOCKERS.md).

## Tools

- **312 of 312** documented GATK 4.7.0.0 and Picard 3.5.0 tools are ported and oracle-backed: 191
  GATK and 121 Picard. The 20 `Example*` tools are out of scope.
- **Port limitations** (`PORT_LIMITATION` refusals on `main`): 93 on 2026-12-10. Each is a
  feature the port refuses with its own message instead of running.

| Date | Change | PR | Limitations left |
|---|---|---|---:|
| 2026-12-10 | DenoiseReadCounts: GC-bias correction without a panel | #1759 | 92 |
| 2026-12-10 | LeftAlignAndTrimVariants: `--keep-original-ac` | #1761 | 91 |
| 2026-12-10 | LeftAlignAndTrimVariants: the SOMATIC splitter | #1762 | 90 |
| 2026-12-10 | AnnotateIntervals: mappability and segmental-duplication tracks (and a GATK off-by-one found) | #1763, broadinstitute/gatk#9623 | 89 |
| 2026-12-11 | CalibrateDragstrModel: `--parallel` and `--threads`, output identical to sequential | #1766 | 88 |
| 2026-12-11 | DepthOfCoverage: per-sample summaries and cumulative tables, the last refusal; chr20 61.1 → 1.64 GB, 536 → 319 s | #1776 | 87 |
| 2026-12-11 | CalcMetadataSpark: every Disq partition, chr20 identical to GATK | #1775 | 86 |
| 2026-12-11 | VariantRecalibrator: a streamed input's sites read from its lines (main stopped on every run without -L); chr20 identical to GATK, 27 s | #1778 | 86 |

## Concordance with GATK

Judged by decision 0056:

- GIAB F1 no lower than GATK's;
- each oracle divergence listed and judged by Benjamin;
- text written by GATK's own code compared byte for byte;
- content goldens compared on content.

| Date | Tool | Finding | PR |
|---|---|---|---|
| 2026-12-10 | GnarlyGenotyper | `<NON_REF>` counted as 9 bases: 263 QUALs 9.03 too high, 2 extra records on chr20. Fixed; now line-identical to GATK. | #1755 |
| 2026-12-10 | CalculateGenotypePosteriors | Supporting records matched on position only, ignoring the contig. Fixed. | #1743 |
| 2026-12-10 | VCF writers | Same text as GATK; the noodles BGZF output is 1.5 % larger than GATK's GKL output on x86 and 2.6 % smaller than GATK's JDK output on arm64. Accepted. | #1756 |
| 2026-12-10 | Mutect2 gVCF | `AS_MQ=57.52,` written as `57.52,.` (VCF 4.5 §1). Listed divergence. | #1737 |
| 2026-12-10 | LeftAlignAndTrimVariants | With `--split-multi-allelics`, GATK keeps both the input's and its own AC/AF/AN header lines when their descriptions differ; the port writes one. Pre-existing, to judge. | #1761 |
| 2026-12-10 | LocalAssembler | GATK itself overflows its stack at the default `-Xss`. Upstream: broadinstitute/gatk#9619, #9620. | #1758 |
| 2026-12-11 | Concordance | `isSymbolicOrSV` also drops insertions over 150 bases; the port kept them. chr20 INDEL row 739/361/20999 → GATK's 738/362/20985. Fixed. | #1771 |
| 2026-12-11 | EvaluateInfoFieldConcordance | Failed on `.vcf.gz`; kept filtered and SV records; paired any two records at a locus. Fixed, chr20 identical. | #1771 |
| 2026-12-11 | DepthOfCoverage | Counted and wrote reference-N loci (chr20's first 60 kb); accepted repeated column headings GATK refuses. Fixed. | #1776 |
| 2026-12-11 | HaplotypeCallerSpark | QD above 35 is redrawn from one static `Random` shared by Spark's threads, so GATK's own QD there changes with thread scheduling. Explained, not a port defect. | — |
| 2026-12-11 | SortVcf, FixVcfHeader, ReblockGVCF, IndexFeatureFile | VCF text identical; only the `.tbi` bytes differ, following the BGZF block layout. Judged on query answers (0056). | — |
| 2026-12-11 | MarkDuplicates (nightly) | The scale harness shipped no picard-rs binary, so the step failed before running. Fixed in the workflow. | #1767 |

## Benchmarks

**Against GATK:** [BENCHMARKS.md](BENCHMARKS.md), every tool on chr20 from the nightly x86-64 run on `main` (wall, CPU, peak RSS for both, and whether the outputs are byte-identical). On 2026-12-10: 64 tools at or under GATK in both CPU and RSS, 37 above it in one of them, 27 where only the port failed (mostly out of memory at the 14 GiB cap), 20 where both failed on a harness argument, 15 not run.

**Open PRs, port before → after** (not yet in the nightly; the machine and measure vary by row, see each PR):

| Tool | Before | After | GATK | PR |
|---|---|---|---|---|
| HaplotypeCaller, 16 threads | 401 s | 227 s | | #1738 |
| Mutect2, 16 threads | 578 s | 258 s | | #1738 |
| Mutect2 peak RSS | 15.2 GiB | 0.9 GiB | | #1739 |
| ApplyVQSR CPU | 49.3 s | 1.1 s | | #1741 |
| FilterVariantTranches CPU | 60.6 s | 0.8 s | | #1741 |
| FastaAlternateReferenceMaker | killed at 1800 s | 6.5 s / 0.44 GiB | | #1742 |
| CalculateGenotypePosteriors | killed | 4.5 s / 0.91 GiB | | #1743 |
| CollectAllelicCounts RSS | 28.1 GiB | 0.12 GiB | | #1744 |
| BaseRecalibrator.cram RSS | 22 GiB | 0.44 GiB | | #1746 |
| CombineGVCFs | 46.4 s / 24.97 GiB | 40.1 s / 0.03 GiB | | #1751 |
| ReblockGVCF | 39.5 s / 12.93 GiB | 28.1 s / 0.03 GiB | | #1751 |
| GnarlyGenotyper | 2.8 s / 1.99 GiB | 2.3 s / 0.02 GiB | | #1752 |
| VariantEval | 8.1 s / 2.75 GiB | 6.9 s / 0.03 GiB | | #1753 |
| VariantFiltration | 1.8 s / 1.50 GiB | 1.3 s / 0.07 GiB | | #1754 |
| VariantFiltration `--cluster-window-size 35` | 50.6 s | 1.3 s | | #1757 |
| LocalAssembler (CPU / RSS) | | 20 s / 0.99 GiB | 190 s / 3.58 GiB (`-Xss512m`) | #1758 |
| CountReads.cram, Linux x86 (CPU) | | 135 s; 52 s on one core | 58 s | left to noodles-cram (A7), see BLOCKERS |
| CalibrateDragstrModel chr20, 1 → 8 threads (wall) | 5.75 s | 1.64 s | | #1766 |
| ExtractOriginalAlignmentRecordsByNameSpark (wall / CPU / RSS) | 9.6 s / 12.3 s / 11.42 GiB | 7.8 s / 10.6 s / 0.05 GiB | 1.9–2.4 GiB RSS | #1765 |
| CRAMIssue8768Detector | output differed (unmapped reads compared) | byte-identical to GATK | | #1764 |

## Next

1. CountReads.cram on Linux: CRAM read-ahead threads cost more than they save (BLOCKERS.md).
2. The port limitations with no open PR, from the most used:
   - CalibrateDragstrModel: reads out of coordinate order (only reachable through a broken index);
   - the `.bci` and block-compressed depth-evidence files (CondenseDepthEvidence, PrintSVEvidence, ConvertCountsToDepthFile);
   - SVCluster `DEFRAGMENT_CNV`, CpxVariantInterpreter, FlowBasedHMM, the PathSeq Bloom filter.
3. The DenoiseReadCounts covering array: let `--annotated-intervals` reach no-panel rows.
