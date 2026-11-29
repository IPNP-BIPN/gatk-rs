# Targets, chosen from the baseline

Milestone S, S.5 (#112). A path is on this list because the baseline ([baseline.md](baseline.md))
says it is slow, not because it looks slow. Each entry carries its measured ratio, where the time
goes according to a profile, the optimisation and the argument for why it cannot move a byte
(written before the change, not after), and the suite that proves it did not.

The baseline names four tools whose steady ratio reaches 1. Two are targets; two are not yet.

## 1. `jmath`'s correctly rounded logarithm (`ModelSegments`, `VariantRecalibrator`)

**Ratio.** `ModelSegments` 18.4 steady, 4.83 cold (the only tool slower than the reference even
with the JVM's start-up charged to it); `VariantRecalibrator` 4.63 steady.

**Where the time goes.** A native profile of `ModelSegments`' baseline row (macOS `sample`): 94% of
samples in `jmath::log::ln_dd`, the 22-term double-double series behind `jmath::math::log`;
`VariantRecalibrator`'s row is dominated by the same function. Both call `Math.log` where the
reference has a hardware intrinsic, a dozen times per het per sampler evaluation in the first
case, per Gaussian per variant in the second.

**The optimisation.** In htsjdk-rs (IPNP-BIPN/htsjdk-rs#243, decision 0045 there): a fast phase,
a table, an exact reduction and a short polynomial with an error bound, answering only when
twice the bound rounds to one `f64`, and falling back to the series otherwise.

**Why it cannot move a byte.** `Math.log` is correctly rounded (decision 0006), so it has one
answer per input; the fast phase returns an answer only where it is provably that one, and the
series, unchanged, decides everything else. Checked on 200 million inputs (99.94% decided fast,
none differing) and on two million more on every CI run.

**The suites that prove it.** The `jmath` suite and its hard-to-round corpus in htsjdk-rs; here,
every conformance suite and covering array on the bump's PR, `model-segments` and
`VariantRecalibrator`'s array among them, all green; locally, the four tools' baseline rows give
identical outputs before and after.

**Result, natively (M-series, median of three, identical outputs).**

| Tool | before | after | |
|---|---:|---:|---:|
| `ModelSegments` | 5.19 s | 0.46 s | 11.3x |
| `VariantRecalibrator` | 0.358 s | 0.114 s | 3.1x |
| `HaplotypeBasedVariantRecaller` | 68 ms | 59 ms | 1.15x |
| `FlowPairHMMAlignReadsToHaplotypes` | 87 ms | 87 ms | 1.0x |

**Result on real x86-64** (`Speed` run 37923376066 on this change, `tools/speed/current.json`,
now STATUS.md's cost column; the baseline stays in `baseline.json`):

| Tool | steady, before | steady, after | cold, before | cold, after | port, before | port, after |
|---|---:|---:|---:|---:|---:|---:|
| `ModelSegments` | 18.39 | **1.50** | 4.83 | **0.38** | 9.67 s | 1.26 s |
| `VariantRecalibrator` | 4.63 | **0.75** | 0.37 | 0.06 | 1.00 s | 0.15 s |
| `HaplotypeBasedVariantRecaller` | 1.30 | 1.05 | 0.07 | 0.06 | 158 ms | 125 ms |
| `FlowPairHMMAlignReadsToHaplotypes` | 1.05 | 0.98 | 0.09 | 0.09 | 120 ms | 183 ms |

`ModelSegments` is now cheaper than the reference cold and within a factor of 1.5 of it warm;
`VariantRecalibrator` is cheaper than a warm JVM. The last two rows moved inside the noise, in
both directions, which is what an unchanged path does. The other 131 tools moved a median 7% cold
and 10% steady, at most 45%, the same spread two runs of one commit showed in the baseline.

## 2. The shipped binary's profile, `dist` (W12, P0)

**Profile.** Not one tool: the whole binary. The default `release` profile compiles each crate in
sixteen units and stops inlining at crate boundaries, so a hot call from `gatk-tools` into
`gatk-engine`, `htsjdk-*` or `jmath` is a real call. `gatk-tools` alone is 488,000 lines in one crate.

**The optimisation.** `[profile.dist]`: `inherits = "release"`, `lto = "fat"`, `codegen-units = 1`.
Every job that runs the port against the reference builds with it; `release` stays the test
profile.

**Why it cannot move a byte.** `byte-neutrality.md`, "What is admitted under classification": no
fast-math flag exists to be propagated, and Rust never contracts, so wider inlining changes which
calls are made, not which operations. The one way it could move a byte, a host transcendental
folded at compile time once its argument becomes a constant across crates, is exactly what the
arrays check, because they run the `dist` binary.

**The suites that prove it.** Every covering array, `thread_independence.py` and the end-to-end
`Speed` rows, all on `target/dist/gatk`; the in-process suites unchanged on `release`.

**Result.** Section "P0 and P3, measured" below.

## 3. A global allocator (W12, P0)

**Profile.** Every streaming tool allocates per record (a decoded BAM record, a VCF line's
fields); glibc's malloc serialises its arenas under threads and keeps freed pages per arena.

**The optimisation.** `mimalloc` as `#[global_allocator]` in `crates/gatk-cli/src/main.rs` only.

**Why it cannot move a byte.** An allocator chooses addresses, and an address reaches no output
the suites check (ASLR already moves every address on every run; the one known case is masked by
layout, `pointers-that-reach-the-output.md`). The relative order of allocations is what is new,
and the `determinism` job and every end-to-end test run the binary, so its allocator, under a
second environment.

**The suites that prove it.** Every end-to-end test and covering array, and `determinism`. Kept only
if peak RSS does not rise against glibc on any measured tool, since the gate forbids trading RSS
for CPU.

**Result: admitted, not landed by W12.** On the macOS measurement below it saves 3 to 13% of CPU on
top of `dist`, but PrintReads' peak RSS rises 8% (2,478 MB against 2,294 MB), but that host's baseline is
Apple's allocator, so the criterion as written (against glibc) is not yet measured. #1474 carries the same `#[global_allocator]` line; it is decided there, on
`Speed at scale`'s Linux rows, against this criterion. The guard admits the line in `main.rs`
either way.

## 4. PairHMM across pairs, dispatched at run time (W12, P3)

**Profile.** HaplotypeCaller and Mutect2 spend most of their compute in
`pair_hmm::reads_likelihoods_given_haplotype_log10`, which already computes four reads side by
side against one haplotype. Without `target-cpu` (refused), x86-64 compiles those four lanes to
SSE2, two per register; GKL, which GATK calls, uses AVX-512 or AVX2.

**The optimisation.** The same body, generic over the lane count, compiled three times: portable
(four lanes, SSE2 or NEON), `#[target_feature(enable = "avx2")]` (four lanes, one 256-bit register),
`#[target_feature(enable = "avx512f")]` (eight lanes, one 512-bit register), chosen once by
`is_x86_feature_detected!`. A fourth, eight lanes in the baseline vectors, is never dispatched: it
exists so that the eight-lane body is held to the single pair on a host without AVX-512.

**Why it cannot move a byte.** One read per lane, each lane doing the single pair's multiplies and
adds in `LoglessPairHMM`'s order; a lane-wise IEEE 754 multiply or add is the scalar one, bit for
bit, and nothing crosses lanes (the final sum stays scalar, per read, in the reference's order).
`avx512f` implies `fma` in Rust, so what keeps it unfused is that Rust never contracts
`a * b + c` and the guard refuses explicit fused intrinsics here; neither wrapper's x86-64 assembly
holds a `vfmadd` or `vfmsub`. Identity holds whether or not LLVM
vectorises the body, so it does not rest on the autovectoriser.

**The suites that prove it.** `reads_side_by_side_give_each_reads_own_bits` forces every kernel
the host has against `read_likelihood_given_haplotype_log10`, which `pair_hmm_port` holds to the
reference's transcription; then every HaplotypeCaller and Mutect2 suite and array.

## P0 and P3, measured (W12)

Native Apple M-series (aarch64, 16 cores, shared with other jobs), toolchain 1.97.1. Input: the
chr20 smoke slice (NA12878 30x, chr20:30-32 Mb, `tools/speed/scale.json`). Three rounds,
alternating binaries; CPU is user + sys, median; RSS is the peak over the rounds. Every output was
the same across all binaries and rounds, once the `##GATKCommandLine` line (it carries the run's
date) was left out.

| Tool | `release` CPU | `dist` | `dist` + mimalloc | RSS `dist` | RSS + mimalloc |
|---|---:|---:|---:|---:|---:|
| HaplotypeCaller, 300 kb | 11.08 s | 0.98x | 0.88x | 1.00x | 0.96x |
| Mutect2, 100 kb, `--ignore-itr-artifacts` | 2.85 s | 0.96x | 0.84x | 1.00x | 0.97x |
| PrintReads, whole slice | 5.97 s | 1.01x | 0.97x | 1.00x | **1.08x** |
| SelectVariants, gnomAD chr20, SNPs | 29.19 s | 0.88x | 0.82x | 1.00x | 1.01x |

`dist` costs build time: 704 s against 164 s for `release` on this host, with a 3.9 GB peak (it
was OOM-killed in a 7.75 GB Docker VM that other jobs shared). It makes the binary smaller,
22.1 MB against 27.9 MB. Wall time on this shared host moved by up to 2x between rounds of the same
binary, so it is not reported.

**P3 on aarch64.** The portable kernel is the one that was already there, so as expected it is
unchanged: HaplotypeCaller 10.96 s against 11.07 s (median of three, identical output). A sampled
HaplotypeCaller run puts 78% of its busy samples in
`reads_likelihoods_given_haplotype_log10_with`, which bounds what the x86-64 kernels can win.
**x86-64 is pending.** Rosetta exposes neither AVX2 nor AVX-512, so the AVX2 and AVX-512 kernels
have been checked only by their assembly (8 `vmulpd` and 4 `vaddpd` per cell, `ymm` and `zmm`
respectively) until CI's test log reports which kernels each runner held to the single pair and
`Speed`/`Speed at scale` time them.

**Found while measuring, owned elsewhere.** Without `--ignore-itr-artifacts`, Mutect2 on 100 kb
ran for more than ten minutes with nearly all its CPU in `memmove`. The runner's `contig_bases`
clones the whole contig (64 MB for chr20) for every read the palindrome clip sees. #1474 shares the
bases through an `Rc`.
## Scale J. The Spark read tools held every read (`PrintReadsSpark`, `ExtractOriginalAlignmentRecordsByNameSpark`, `FlagStatSpark`, the four Spark metrics tools)

**Ratio.** At scale (chr20 30x BAM, linux/arm64, 6 GiB container), each one killed at the limit:

| Tool | GATK CPU | GATK RSS |
|---|---:|---:|
| `PrintReadsSpark` | 71 s | 2.22 GiB |
| `ExtractOriginalAlignmentRecordsByNameSpark` | 27 s | 2.19 GiB |
| `FlagStatSpark` | 28 s | 1.59 GiB |
| `QualityScoreDistributionSpark` | 34 s | 1.58 GiB |
| `CollectQualityYieldMetricsSpark` | 28 s | 1.49 GiB |
| `MeanQualityByCycleSpark` | 24 s | 1.45 GiB |
| `CollectBaseDistributionByCycleSpark` | 31 s | 1.29 GiB |

Natively on macOS, with no limit, main holds 54 GiB (`PrintReadsSpark`) and 35 to 36 GiB (the
others).

**Where the memory goes.** `read_walker::traverse` collects the whole traversal before the tool
looks at a read. #1473 streams the writer, but its callers still hand it that list.

**The optimisation.** `traverse_iter`, the same traversal a read at a time.
- `FlagStatSpark` and the metrics tools (`spark_metric_text`) fold the reads as they come. The
  `spark_metrics` folds now take any `Borrow<BamRecord>`.
- `PrintReadsSpark` and `ExtractOriginalAlignmentRecordsByNameSpark` hand #1473's writer one
  partition as the reads come (`write_spark_streamed`), which is what `parts_of` makes of the list.
  A sharded output writes its parts as it goes, and a CRAM refuses its version only after the
  traversal, so both keep the list.

**Why it cannot move a byte.** The same reads reach the same fold or the same writer in the same
order. A traversal refusal is still the first one, and leaves no output, because the writer
renames its scratch file only at the end. A refusal of the writer's own first reads the rest of
the traversal, so a later traversal refusal still wins, as when the list was read whole. The
metrics' `--chart` refusal still comes after the traversal.

**The suites that prove it.** `spark-walkers` and the tools' covering arrays. Natively, old against
new: on chr20 the outputs are identical, and on a BAM with a malformed record in the middle every
tool gives the same exit and the same message and leaves no output. The same holds for an output
in a missing directory, with a good input and with a bad one.

**Result.** macOS native, chr20, this branch (with #1473 and #1482 under it) against main:

| Tool | main RSS | RSS | main CPU | CPU | identical |
|---|---:|---:|---:|---:|---|
| `PrintReadsSpark` (`.bai`, `.sbi`) | 53.8 GiB | 40 MB | 96 s | 43 s | `.bam` `8dafdf0c`, `.bai`, `.sbi` |
| `PrintReadsSpark` to `.sam`, 1 Mb | | 31 MB | | 6 s | `f079c14f` |
| `ExtractOriginalAlignmentRecordsByNameSpark` | 36.4 GiB | 42 MB | 40 s | 19 s | `.bam` `17819ff0`, `.bai`, `.sbi` |
| `FlagStatSpark` | 36.4 GiB | 30 MB | 42 s | 19 s | `FlagStat`'s, `5434284f` |
| `MeanQualityByCycleSpark` | 35.5 GiB | 29 MB | 43 s | 25 s | `6b5a1c63` |
| `QualityScoreDistributionSpark` | 36.3 GiB | 30 MB | 48 s | 29 s | `fab3cd23` |
| `CollectBaseDistributionByCycleSpark` | 36.3 GiB | 30 MB | 47 s | 24 s | `df9fe6d5` |
| `CollectQualityYieldMetricsSpark` | 36.3 GiB | 33 MB | 42 s | 25 s | `9b2d70ed` |

The metrics md5s are of the file without its command-line and start-time lines. Against GATK the
RSS is 0.02x. The CPU is 0.6x to 0.7x for the first three and about 1x for the metrics, where the
rest is decoding (the engine's, W12).

## Scale T. `RevertSamSpark` held every read

**Ratio.** At scale (NA12878 chr20 BAM, linux/arm64, 6 GiB container), GATK takes 81.9 s CPU and
1.13 GiB; the port was killed at the limit.

**Where the memory goes.** Every read was traversed into a `Vec`, reverted in place, and the list
handed to the writer: the whole BAM decoded at once. Natively the peak was 22.5 GB.

**The optimisation.** A run with one output and no read group lookup (no `--sanitize`, no
`--output-by-readgroup`, a `.bam` or `.sam` that is not sharded) reverts each read and hands it to
Scale J's streaming writer as it is read. Every other run is the whole one.

**Why it cannot move a byte.**
- The reads, their order and `revert_record` are the whole run's, and the writer is the one it
  called with the same header and order: one partition, written as it comes.
- The refusals keep their order: a traversal refusal anywhere, then the first read reverting
  refuses, then the writer's. Past a refusal nothing more is written, the rest of the traversal is
  read for an earlier-ranked refusal, the scratch file is never renamed, and an output directory
  the run had to make is removed again, as the whole run makes it only once every read is reverted.

**The suites that prove it.** `spark-walkers`. Natively, old against new, 224 runs give the same
files and message: a BAM, a SAM, a truncated BAM and a missing one, by fourteen option sets
(none, `--sanitize`, `--output-by-readgroup`, `-L`, `--attributes-to-clear XS` and `RG`,
`--keep-alignment-information`, `--dont-restore-original-qualities`,
`--remove-duplicate-information`, `--sort-order coordinate`, `--sample-alias` and
`--library-name`, `--keep-first-duplicate`, `--sharded-output`, `--create-output-bam-index`), by
four outputs (`.bam`, `.sam`, `.cram`, a `.bam` in a directory not yet made). chr20 gives the same
BAM and `.sbi`.

**Result.** macOS native, NA12878 chr20:

| | RSS | CPU | RSS vs GATK | CPU vs GATK |
|---|---:|---:|---:|---:|
| main | 22.5 GB | 77.5 s | | |
| streamed | 38 MB | 52.3 s | 0.03x | 0.64x |

What is left of the CPU is BGZF inflate and deflate and `reverse_complement` (htsjdk-io).
## 5. `BaseRecalibrator`'s counting on several threads (W12)

Numbered after #1541's entries 2 to 4, which this branch does not carry yet.

**Where the time goes.** A native profile of `BaseRecalibrator` on the chr20 smoke slice, on
#1515's streaming traversal (macOS `sample`): most samples are in counting, which is
`process_read`'s covariates and the table updates under it (`update_tables`, `increment_datum`,
`get_checked`), and the rest is decoding and the allocator. GATK counts on one thread, so the
counting alone is the share a second core can take, and splitting only the preparation would leave
the table updates, the largest part, on one thread.

**The optimisation.** The traversal's thread decodes, fetches each contig's bases once and hands
batches of 1,024 reads round robin to counting threads, one per spare core and at most six. Each
counting thread has an engine and tables of its own. At the end every thread's cells are added into
one engine, and `finalizeData`, the quantization and the report run on it as before.

**Why it cannot move a byte.**

- The tables are indexed by key (`NestedIntegerArray`), so the order in which cells arrive is
  nothing; the report walks them by key.
- Without BAQ, each base adds one observation and an error of exactly 0 or 1, so a cell holds whole
  numbers, its mismatch count scaled by 100,000, and these sums are exact far beyond any read
  count; adding several threads' sums gives the one thread's sum to the bit. The empirical quality
  is computed from the sums, after the merge, as before.
- With BAQ on, the errors are fractional, so their sum depends on its order. Counting then stays on
  one thread.
- GATK stops at the first read that fails. So does this: each failure carries its read's position,
  and the earliest one is returned, whether the traversal, the reference or a counting thread
  raised it.

**The suites that prove it.** `base_recalibrator`'s golden suite, now run on one thread and on three
threads handed one read at a time, the finest split there is (a planted bug that drops one thread's
share fails it); every array that runs the binary against the reference, on runners with several
cores; and the smoke slice below, identical output on every run.

**What the threads first cost, and what removed it.** Counting on seven threads first spent more
CPU and memory than one: the same instructions took 17% more cycles, and the RSS rose by 53 MB a
thread, whatever the batch size. Each engine built BAQ's 49 MB emission table, which a run without
BAQ never reads. Three fixes, each byte-neutral by construction, made the threads cheaper than
#1515's one thread:

- the BAQ table is built the first time a read is BAQ'ed (`OnceCell`);
- the per-read covariate matrix is one buffer with the same `[event][position][covariate]`
  indexing and bounds, not one allocation per event and position (450 for a 150-base read);
- a read with nothing to clip (no soft clip, its adaptor boundary outside it, no low-quality tail)
  is used as it is, where three clips each handed back a full copy of it.

The VCF known sites are also decoded a line at a time, keeping only each record's span: the whole
file and its 1.4 million records with their INFO were held together, 2.8 GB for dbSNP at chr20.
The same refusals come in the same order: eleven malformed and edge-case files (no `#CHROM`, a bad
`POS`, missing columns, a non-UTF-8 byte after a bad record, a bad genotype, CRLF, no final newline)
give the old binary's status, message and table.

**Measured (M-series, 12 performance and 4 efficiency cores, shared with other work; chr20 smoke
slice, `-L chr20:30000000-35000000`, dbSNP and Mills as known sites; release builds).** The table is
byte-identical on every run, and to GATK's.

| | GATK 4.7.0.0 | #1515 | this branch | vs GATK |
|---|---:|---:|---:|---:|
| CPU (user + sys) | 18.7, 20.5 s | 16.3, 17.3, 16.3 s | 9.9, 9.7, 9.4 s | 0.49x |
| peak memory | 662, 720 MB | 3,049 to 3,051 MB | 125, 126, 128 MB | 0.18x |
| wall | 41.3, 44.7 s | 15.8, 16.9, 15.7 s | 3.6, 3.5, 3.5 s | 0.08x |
| instructions retired | | 324.5 G | 152.3 G | |

GATK ran in the arm64 oracle image (`java -jar`, JDK 17) on the same host, with the bgzipped known
sites and their indexes; its CPU and peak memory are the container's cgroup counters, so its
memory includes the page cache and overstates its heap. Before the last three cuts below, one
counting thread took 10.9 to 11.3 s of CPU and six about 12% more, for 1.7x less wall.

Three more cuts brought it under 0.5x the CPU and 0.25x the memory, each checked the same way:

- the known sites are kept as two coordinates under their contig's name, not a `SimpleInterval`
  with its own `String` each (247 to 186 MB);
- a plain site line (eight non-empty columns, a `POS` and `QUAL` that parse, a `FILTER` other than
  `0`, an INFO without a space or an `END` key, `ACGTN` alleles none repeated) gives its span
  without decoding the record; any other line is decoded or refused as before. A test holds this to
  `decode_line`, and every one of dbSNP's 1,390,830 and Mills' 27,572 lines at chr20 takes it with
  the decoded span (CPU 13.5 to 10.4 s);
- without BAQ the reference is read by windows of a megabase, not a contig at a time (186 to
  126 MB; chr1 would have held 249 MB). The golden suite also runs against a one-base window.
## Scale A. A reads input read whole for its dictionary (`CheckReferenceCompatibility`, the variant walkers given `-I`, `GenomicsDBImport`, the interpreter tools)

**Ratio.** Measured at scale (the every-tool pass of `tools/speed/scale.json`, NA12878 chr20 30x,
968 MB BAM, linux/arm64 in the pinned container, 6 GiB limit, port at `c/streaming-guard`):
`CheckReferenceCompatibility` peak RSS 0.28 GiB for GATK, the port killed at the 6 GiB limit.

**Where the memory goes.** `runners.rs`'s `reads_dictionary` reads the whole BAM with `fs::read`
and inflates all of it with `decompress_all`, to answer two questions that need its first bytes:
is it block-compressed, and does it start with the BAM magic. The file is then opened again for
its header. Every tool that only wants a reads input's dictionary goes through it.

**The optimisation.** The sniff of `read_walker_startup_with`: `file_start` for the raw start,
`ReadsDataSource::check` (the same whole-file inflate, streamed, discarded block by block) then
`inflated_start` for the inflated start, and `open_checked` so the check is not run twice.

**Why it cannot move a byte.** The dictionary is the header's `@SQ` records, read by the same
`read_header`. The two questions get the same answers: the start is a prefix of the bytes read
before, and `check` refuses exactly the files `decompress_all` refused (it is `decompress_all` over
256-block batches), which both map to an empty dictionary. A file that cannot be read is refused
with the same `cannot_read` message.

**The suites that prove it.** `check-reference-compatibility`, `multi-variant-walker`,
`annotate-vcf-with-bam-depth`, `genomicsdb-import`, `interpreter-tools`, and the covering arrays
of the tools that reach it.

**Result.** `CheckReferenceCompatibility` on the chr20 BAM: peak RSS killed at 6 GiB before,
93 MB after (0.33x GATK's 0.28 GiB), and the table is GATK's byte for byte. CPU stays at 6.6 s
against GATK's 2 s: `check` still inflates the whole file, which GATK never does for a tool that
reads only the header. That is the reader's, engine-wide, and not this change's.

## Scale B. `FlagStat` collected every read before counting one

**Ratio.** At scale (chr20 30x BAM, linux/arm64, 6 GiB container): GATK 0.64 GiB peak RSS and
20 s CPU, the port killed at the limit. Natively on macOS, with no limit: 19.19 GiB.

**Where the memory goes.** `flag_stat` called `read_walker::traverse`, which collects the whole
traversal into a `Vec<BamRecord>`, then folded it into `FlagStatus`.

**The optimisation.** `traverse_iter`, the same traversal a read at a time, folded as it comes.

**Why it cannot move a byte.** `FlagStatus::add` sees the same reads in the same order; the report
is written only after the last one, so a refusal partway is the same `ReadsError`, printed the same
way, with nothing written before it.

**The suites that prove it.** `counting-walkers`, and `FlagStat`'s covering array.

**Result.** macOS native, chr20: 19.19 GiB to 0.10 GiB peak RSS, report identical (md5
`5434284f...`). CPU 35 s against GATK's 20 s: decoding, the engine's (W12), not this change's.

## Scale C. `UnmarkDuplicates` held the reads and the BAM it wrote (and `rewrite_to` for its archetype)

**Ratio.** At scale (chr20 30x BAM, linux/arm64, 6 GiB container): GATK 0.59 GiB peak RSS and
88 s CPU, the port killed at the limit. Natively on macOS, with no limit: 21.92 GiB.

**Where the memory goes.** `unmark_duplicates_with` collected the traversal, cleared 0x400 on
each read, and `write_records_with` encoded them into a `Vec<u8>` that `write_bam` then wrote,
asking `is_coordinate_sorted` of it by inflating it whole once more.

**The optimisation.** `sam_output::rewrite_to`: each read of `traverse_iter` through the tool's
`apply`, into `write_bam_file` (scratch file renamed on success, MD5 hashed while writing). The
`.bai` is kept under the rule `write_bam` applied, now read off the header (`sam_output::indexes`,
the same `SO:coordinate` test on the same `@HD` line). Every tool of the "rewrite a read, write it"
archetype (`AddOriginalAlignmentTags`, `RevertBaseQualityScores`, ...) can move onto it; this
change moves the one whose `apply` cannot refuse.

**Why it cannot move a byte.** The same reads reach the same `BamWriter` in the same order with the
same level and deflater, so the stream is the same; a traversal refusal leaves no file, as before.
A unit test checks `rewrite_to` against `write_records_with` and that a refusal partway leaves no
file.

**The suites that prove it.** `record-transform`, and `UnmarkDuplicates`' covering array.

**Result.** macOS native, chr20: 21.92 GiB to 0.10 GiB peak RSS; the BAM is the old port's byte for
byte (md5 `7e673ef0...`, both written to the same path). CPU 83 s against GATK's 88 s, inside the
noise of one run and short of 0.5x: decoding and deflating, the engine's (W12).

## Scale D. `AddOriginalAlignmentTags` held the reads and the BAM it wrote

**Ratio.** At scale (chr20 30x BAM, linux/arm64, 6 GiB container): GATK 0.74 GiB peak RSS and
113 s CPU, the port killed at the limit. Natively on macOS, with no limit: 32.55 GiB.

**Where the memory goes.** As in Scale C: the whole traversal collected, tagged, encoded into a
`Vec<u8>`, then inflated again by `write_bam` for its index rule.

**The optimisation.** `add_original_alignment_tags_to` over `sam_output::rewrite_to` (Scale C),
with `add_tags` as the rewrite.

**Why it cannot move a byte.** The same reads reach the same writer in the same order. On an
unpaired read the run stops with the same `IllegalStateException` and leaves no file. One order
changes, towards the reference's: in a file holding both an unpaired read and, later, a record the
decoder refuses, the unpaired read now wins, as it does in GATK, which also reads as it goes.

**The suites that prove it.** `add-oa-tags`, and the tool's covering array.

**Result.** macOS native, chr20: 32.55 GiB to 0.10 GiB peak RSS; the BAM is the old port's byte
for byte (md5 `621eb133...`). CPU 106 s against GATK's 113 s: decoding and deflating (W12).
## Scale K. The locus walkers held every read (`Pileup`, `PileupSpark`, `CallableLoci`, `CollectF1R2Counts`, `ASEReadCounter`, `GetPileupSummaries`, `CollectAllelicCounts`, `CollectAllelicCountsSpark`)

**Ratio.** At scale (chr20 30x BAM, the arguments of `tools/speed/scale.json`, linux/arm64, 6 GiB
container):

| Tool | GATK CPU | GATK RSS | port |
|---|---:|---:|---|
| `CollectF1R2Counts` | 271 s | 1.77 GiB | killed at 4.76 GiB |
| `CallableLoci` | 135 s | 1.04 GiB | killed at 4.01 GiB |
| `ASEReadCounter` | 128 s | 0.58 GiB | killed at 3.62 GiB |
| `Pileup` (10 Mb) | 122 s | 0.46 GiB | killed at 5.15 GiB |
| `GetPileupSummaries` | 30 s | 3.80 GiB | refused `-V` and `-L` `.vcf.gz` |
| `PileupSpark` (10 Mb) | 83 s | 2.90 GiB | killed at 5.98 GiB |
| `CollectAllelicCounts` | 42 s | 1.12 GiB | refused `-L` `.vcf.gz` |
| `CollectAllelicCountsSpark` | 249 s | 4.04 GiB | refused `-L` `.vcf.gz` |

**Where the memory goes.** `read_walker::traverse` collects every read, and
`locus_walker::traverse` every alignment context over them, before the tool looks at one;
`Pileup` and `CallableLoci` also held each contig's whole reference. Natively, on 5 Mb of chr20,
main holds 3 to 27 GB. `ASEReadCounter` and `GetPileupSummaries` also scanned every variant at
every locus, which never finished on the whole contig, and the two Spark tools ran the locus
traversal over every read once per 10 kb shard.

**The optimisation.** `locus_walker::for_each_streamed`: the reads come from `traverse_iter` and
are cut into segments of 4096 at a strictly increasing start. A read that reaches a segment's cut
is carried into the next one, the contexts at or past the cut wait for it, and those below the
previous cut were already given. `OverlapCursor` and `EmptyLociCursor` are `-L`'s overlap and the
empty loci over the same stream. It holds only without downsampling (`--max-depth-per-sample 0`,
every tool's default); with it, the whole-list path runs as before. The reference is read a
megabase at a time (`BaseWindow`), the sites are indexed by start, with each contig's longest span,
and `CallableLoci`'s writer takes a locus at a time. The Spark tools stream over their shards as
one interval list, and still refuse no read or a read longer than a shard through the whole list.
`GetPileupSummaries` inflates a `.vcf.gz` given to `-V`, as `ASEReadCounter` already did (`-L`'s
is #1564), and `CollectF1R2Counts` resolves each read group's sample once, where it compared the
header's twelve 40-character ids for every pileup element (40% of its samples).

**Why it cannot move a byte.** A segment's contexts are the whole traversal's at the same loci:
every read that covers a locus below the cut started before it, so it is in this segment or carried
into it, and the pileup at that locus is built from the same reads in the same order. The window's
bases are the contig query's. Any refusal of the streamed path (a read, a locus, an unsorted input,
a tool's own) drops its output and runs the whole-list path, which refuses exactly as before.

**The suites that prove it.** The locus walker's suites and the eight tools' covering arrays, and
two tests that compare the segmented traversal with the whole one: the fixture configurations
for every segment size from 1 to 1000, and a synthetic BAM whose cigars (deletions, insertions,
clips, skips) reach across the cuts, with and without empty loci. Natively, old against new, on
5 Mb of chr20 and on edge inputs (a malformed record, an unsorted BAM, a reference without the
contig, no reference, `-L`, an output in a missing directory): the same exit, message and output.

**Result.** macOS native, chr20, this branch against main:

| Tool | input | main RSS | RSS | main CPU | CPU |
|---|---|---:|---:|---:|---:|
| `Pileup` | 5 Mb | 11.6 GB | 146 MB | 9.5 s | 8.8 s |
| `CallableLoci` | 5 Mb | 26.7 GB | 145 MB | 21.9 s | 12.4 s |
| `CollectF1R2Counts` | 5 Mb | 11.0 GB | 85 MB | 23.6 s | 15.8 s |
| `ASEReadCounter` (a het VCF) | 100 kb | 365 MB | 148 MB | 25.0 s | 0.2 s |
| `GetPileupSummaries` (`-L` hapmap) | 5 Mb | 3.24 GB | 84 MB | 3.7 s | 3.2 s |
| `PileupSpark` | 200 kb | 2.50 GB | 131 MB | 4.5 s | 1.7 s |
| `PileupSpark` | 100 kb of reads, whole contig | 870 MB | 103 MB | 416 s | 0.2 s |
| `CollectAllelicCounts` (`-L` hapmap) | 5 Mb | 3.51 GB | 70 MB | 3.1 s | 2.9 s |
| `CollectAllelicCountsSpark` (`-L` hapmap) | 100 kb | 335 MB | 44 MB | 201 s | 0.1 s |

Every output is main's byte for byte (`CollectF1R2Counts`' archive by its inflated files, which
are also identical on the whole contig before and after the sample lookup). On the whole contig,
against GATK at scale (the GATK column of the first table; `-L` is the hapmap VCF inflated until
#1564 lands):

| Tool | RSS | CPU | RSS ratio | CPU ratio |
|---|---:|---:|---:|---:|
| `Pileup` (10 Mb) | 192 MB | 24.2 s | 0.41 | 0.20 |
| `CallableLoci` | 157 MB | 85.0 s | 0.15 | 0.63 |
| `CollectF1R2Counts` | 117 MB | 214.7 s | 0.06 | 0.79 |
| `ASEReadCounter` (hapmap) | 212 MB | 88.0 s | 0.36 | 0.69 |
| `GetPileupSummaries` | 304 MB | 37.4 s | 0.08 | 1.25 |
| `PileupSpark` (10 Mb) | 144 MB | 33.3 s | 0.05 | 0.40 |
| `CollectAllelicCounts` | 169 MB | 36.1 s | 0.15 | 0.86 |
| `CollectAllelicCountsSpark` | 174 MB | 49.3 s | 0.04 | 0.20 |

The RSS left is the reader's (about 100 MB on this base, a third of that with #1482) and, for
`ASEReadCounter` and `GetPileupSummaries`, the whole variant file decoded. The CPU left is decoding and the pileup itself, the
engine's (W12).

## Scale X. `GetPileupSummaries` held its `-V` whole

**Ratio.** With gnomAD chr20 sites as `-V` (5.6M records) on NA12878 chr20 30x, `-L chr20`
(W12's case; the pinned scale step uses hapmap), macOS native: the port took 104.6 s CPU and
8.25 GB. GATK 4.7.0.0, in the arm64 oracle container on the same host: 109.9 s CPU and 1.60 GB
(peak RSS of the JVM), 106 s wall.

**Where the memory goes.** The decompressed `-V` text, every decoded record, the records sorted
by start for the overlap search, and a clone of each locus's record kept until the table is
written.

**The optimisation.** With no downsampling, `-V` is read forward beside the loci
(`forward_overlaps::ForwardOverlaps`): records are taken up to the current locus, those ending
before it are dropped, and the first left in file order is the locus's record, which is what
`getValues(variants).get(0)` answers. Each locus's row is kept as it is found
(`get_pileup_summaries::Summaries`), so no record outlives its loci. A `-V` the whole run reads
otherwise (a gzip file that is not BGZF), any reader or filter refusal, a side file or a traversal
out of the dictionary's order, and a stopped traversal all fall back to the whole run, which
reads `-V` first and refuses in its own order.

**Why it cannot move a byte.** On a file sorted in the reads' dictionary order, the first record
in file order overlapping a locus is the first left in a window holding, in file order, every
record starting at or before it and ending at or after it (`answers_what_the_whole_file_answers_when_sorted`,
500 random files). The rows and the two refusals are `run`'s, one locus at a time.

**The suites that prove it.** Natively, old against new: the 19 rows of the covering array,
and 152 runs over a 2 Mb chr20 slice with 19 `-V` files (the region plain and BGZF, plain
gzip, unsorted, a malformed record mid-file and at the end, truncated BGZF, no `AF` in the header
or in the records, records on a contig before or after chr20 and on one the reads do not know,
CRLF, invalid UTF-8, no records, a long deletion, a record whose `END` spans 300 kb, no header,
a missing file) by 8 option sets (`-L chr20`, one and two small intervals, an interval elsewhere,
`--max-depth-per-sample`, the frequency bounds wide open, a read filter that keeps nothing, no
`-L`). All identical.

**Result.** The same case: 8.25 GB to 108 MB, 104.6 s to 85.8 s CPU (a loaded machine, both
sides), same table (151,059 lines).
GATK takes 109.9 s CPU and 1.60 GB on it, so the port now uses 0.78 of its CPU and 0.07 of its memory.
## 9. HaplotypeCaller's allocations: the pileup iterator, the clipper, reference confidence

**Where the time goes.** A native profile of `HaplotypeCaller -ERC GVCF` on NA12878 chr20:10-11 Mb
(one thread, glibc kept, entry 7 of #1554): about a tenth of the samples in `malloc` and `free`.
The first caller is the locus iterator (`Contexts::next` with what it inlines), which allocates
at every reference base whether or not anything changed there: two `Vec`s of downsamplers and
buckets in `collect_pending_reads` (one reservoir of the target's capacity per sample when
downsampling is on) even when no read starts at that base, a fresh `Vec` of kept states in
`update_read_states`, a pileup `Vec` grown by doubling, and the contig name copied three times.
Next come whole-read copies: `ReadClipper` copied its read on construction and again in
`clip_read` before the first op copied it a third time, and every clip in finalisation goes
through it; `calculate_ref_confidence` copied the region's evidence twice (once to filter it by
sample, once to sort it) for every GVCF region.

**The optimisation.** `collect_pending_reads` returns before building anything when the next
pending read does not start at the boundary; `update_read_states` compacts the states in place;
the pileup `Vec` is sized to the number of states; the contig name is copied twice, not three
times. `ReadClipper` borrows its read, so a clip makes the one copy its first op makes; the
evidence is filtered and sorted as references, and the locus iterator takes any iterator of
references rather than a slice of records.

**Why it cannot move a byte.** The early return takes the path the loop already took when no read
matched: nothing submitted, no random draw (the reservoir draws only in `submit`), every bucket
empty, nothing admitted. The in-place compaction keeps the surviving states in the same order and
steps each machine once, as the copy did; on an error the iteration ends either way. Sorting
references with the same stable sort and the same comparator gives the same order as sorting
copies. A copy that nothing mutates is the record it was copied from. Capacities and the number of
copies of a string are not observable in any output.

**The suites that prove it.** The locus-iterator and read-state suites in `gatk-engine`; the
HaplotypeCaller and Mutect2 arrays; locally, the GVCF and VCF of the profiled region identical to
the unchanged binary's.

**Result** (NA12878 chr20, the port on one thread, three interleaved rounds each, outputs
identical to the unchanged binary's, `GATKCommandLine` aside). Linux arm64, glibc, rustc 1.97.1;
CPU is user + sys, RAM the peak RSS. GATK 4.7.0.0 on the same rows, same machine, its pinned
arm64 image, one run each: CPU from `time`, RAM the container's cgroup `memory.peak` (which counts
its page cache, so it flatters the port slightly).

| Row | port CPU before | after | GATK CPU | after / GATK | port RAM before | after | GATK RAM | after / GATK |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `HaplotypeCaller -ERC GVCF`, 10-11 Mb | 13.56-13.91 s | 12.47-12.74 s (-8.2%) | 41.43 s | 0.30 | 97 MiB | 96 MiB | 1,114 MiB | 0.086 |
| `HaplotypeCaller`, 10-11 Mb | 7.66-7.75 s | 7.28-7.32 s (-5.2%) | 36.19 s | 0.20 | 95 MiB | 94 MiB | 1,117 MiB | 0.084 |
| `Mutect2 --ignore-itr-artifacts`, 10-10.2 Mb | 2.58-2.64 s | 2.47-2.54 s (-4.0%) | 20.09 s | 0.12 | 150 MiB | 150 MiB | 1,076 MiB | 0.14 |

On macOS, whose allocator is dearer, the GVCF row's user CPU goes from 11.9-12.9 s to 10.0-10.8 s.

## 10. Resolving a read's group by comparing ids from the end: refused

Tried and measured, not landed. NA12878's read-group ids share a long prefix, and in the
HaplotypeCaller GVCF profile `memcmp` was about half of `sample_name`'s samples, so
`read_group::resolve` compared ids from the last byte (same equality, same first match). It moved
nothing: HaplotypeCaller GVCF and Mutect2 within noise (macOS, three rounds), and
`CollectF1R2Counts` on chr20:10-15 Mb 20.5 s against 19.8 s (scale session, three alternated runs).
What costs there is the lookup per pileup element as a whole (the `RG` tag, `Attributes::get("SM")`,
the `String`), which an id-to-sample table built once per header removes: 19.8 s to 15.4 s
(-22%), on the scale session's branch.

## Not targets yet

`HaplotypeBasedVariantRecaller` (1.30 steady) and `FlowPairHMMAlignReadsToHaplotypes` (1.05) are
at or near one, and the baseline's own noise says a single tool can move by up to half between two
runs on different runners. Neither is "slow" by a margin that survives that. Their rows take 60 to
90 ms natively, too short for a sampling profiler to attribute, so there is also no profile to
choose an optimisation from. They re-enter this list when a larger input, still covered by a
golden, gives them a run long enough to profile and a ratio that clears the noise.

## Out of scope, as S.2 says

Anything that would reorder a reduction, contract an FMA or swap a `jmath` call for the host's,
however tempting a profile makes it look. Target 1 is admissible precisely because it changes how
the correctly rounded value is found and never which value it is.
