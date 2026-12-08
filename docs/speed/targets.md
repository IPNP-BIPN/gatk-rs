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

## Scale W. `VariantRecalibrator` held its driving VCFs whole

**Ratio.** W12's 40x row (104k calls, 86k training sites, 54k known sites, allele-specific QD, MQ,
FS and SOR, no `-L`): GATK arm64 takes 9.8 to 12.5 s CPU and 1.48 GB at its cgroup peak; the port
on this base, macOS native, 110.6 s CPU and 487 MB (0.33x RSS, about 10x CPU).

**Where the memory goes.** `multi_variant::open` read every `--variant` file into a `Vec` of
records before the traversal looked at the first one, then merged references into that `Vec`.

**The optimisation.** With no `-L`/`-XL` and VCF inputs, the driving files are opened for their
headers only and merged as they are read (`Merging`, the same queue as `merge_into`; one input
passes through), so a record is held only while its start is the queue's. Anything that stops
the streamed traversal (a reader's refusal, a datum's, an unwritable tranches file) starts the
whole run again with the inputs read whole, so it refuses in its own words and order. Two
things are put back first: the process's random stream, which the first attempt has drawn from,
and the tranches file, which it has emptied.

**Why it cannot move a byte.** The streamed merge pops the same records in the same order as the
whole merge (`merging_is_merging_order`, 2000 random cases), the datum loop is the same, and every
other path is the whole run, from the same random state and the same files.

**The suites that prove it.** `variant-recalibrator`, `apply-vqsr-two-modes`. Natively, old against
new: the 26 rows of the covering array, and 66 runs over a malformed record mid-file, an unsorted
file, a truncated file, no records, BGZF, a bad `QD`, two inputs, the same input twice, a missing
input and a good input with a bad one, each with and without `-L chr1` and with the tranches file
absent, already there, or in a directory that is not. The first version failed 6 of the 26 rows
(the restart reused the advanced random stream) and 6 of the edge runs (a tranches file left
behind); both are fixed and covered by those runs.

**Result.** macOS native, the 40x row: 487 MB to 329 MB peak RSS, 0.22x GATK's. CPU measured
110.6 s before and 51.0 s after, but a `sample` of both is the same: `records_at`, the resources
scanned for every record (and `memcmp` on its contig names), which this change does not touch, so
the difference is not credited to it. #1554 (W12) takes that CPU to 1.85 s. Same `vr.recal`
(73fa4dc355a0642ead8e76ac98a09011, GATK's too) and `vr.tranches`
(755319ca15df339fcd4cd8db4ce0990f) as #1554.

**Not met yet.** The resources (`--resource`, `--aggregate`) are still read whole. With
phase1 chr20 driving (637k sites) and hapmap, omni and dbsnp chr20 as resources, the old binary
passed 3.3 GB within two minutes; how much of that is the resources was not measured. A forward cursor
over a side VCF, shared with `GetPileupSummaries`' `-V`, is the next step; `VariantRecalibrator`
stays on the list until then.

## Scale N. `VcfToIntervalList` held the VCF

**Ratio.** At scale (gnomAD chr20 sites, 61 MB `.vcf.gz`, linux/arm64, 6 GiB container): GATK
7.4 s CPU, 0.51 GiB peak RSS; the port killed at the limit (9.4x).

**Where the memory goes.** `vcf_text` inflated the whole file into one string, `read_vcf` decoded
every record of it, and the intervals, the merged intervals and the output text were each a
whole list on top.

**The optimisation.** The header is read alone and the records after it one at a time
(`vcf_stream`, #1500). Each is named, merged and written as it comes, to a file beside `OUTPUT`
that is renamed onto it at the end. The merger is `IntervalMergerIterator` a step at a time
(`Merger`), which the whole-list `merge_intervals` now drains too. It keeps the group's least
start and names rather than the group, and writes each line without a string of its own.

**Why it cannot move a byte.** The text is the one `vcf_text` reads. A file that starts with the
gzip magic is inflated by `BgzfReader`, which is what `decompress_all` runs serially and refuses
the same files with. Both are decoded lossily, line by line here, which is the same text because
a newline is never part of a multi-byte sequence. The records are `read_vcf`'s, in its order. On
any refusal (a record, the inflater, no contig lines, an output that cannot be created) nothing is
written, the scratch file is removed, and the whole-text path runs and refuses as before.

**The suites that prove it.** `vcf-to-interval-list` and its golden, plus a new test for the one
case the golden leaves out: a group overlapping backwards, where `CONCAT_ALL` takes the least
start and `USE_FIRST` the first member's. Natively, old against new, the same list, exit and
message were checked:
- on gnomAD chr20 by default, with `INCLUDE_FILTERED` and with `USE_FIRST`;
- on small files: an unsorted file with touching groups and repeated names, CRLF lines, a
  malformed record in the middle, no contig lines, no `#CHROM` line, no records, a Latin-1 byte
  in plain text and in BGZF;
- on BGZF with trailing garbage, truncated BGZF, and plain gzip;
- on an output in a missing directory.

**Result.** macOS native, gnomAD chr20 (4.5 million intervals):

| | main | this | GATK |
|---|---:|---:|---:|
| RSS | 6.22 GB | 16 MB | 0.51 GiB |
| CPU | 4.85 s | 3.87 s | 7.4 s |

The RSS is 0.03x GATK's and the CPU 0.52x. Of what is left, 80% is `htsjdk-vcf`'s
`decode_line` (`parse_alleles` growing its `Vec`, the INFO split) and the single-threaded
inflater, both of which belong to the decoder (htsjdk-io).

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

## Scale E. `VariantsToTable` holds the whole VCF, and finds each kept record by a linear scan

**Ratio.** Measured at scale (the every-tool pass of `tools/speed/scale.json`, gnomAD chr20
sites, five fields, linux/arm64 in the pinned container, 6 GiB limit): GATK 75 s CPU and 0.28 GiB
peak RSS; the port 5.12 GiB (18.19x) after 32 s, then killed at the limit.

**Where the time and memory go.** The runner reads the file whole (`variant_walker_startup`),
projects every record (`vcf_records`), then maps each record `traverse` keeps back to its index
with `position(ptr::eq)`, a scan of the whole list per record: quadratic, so on 5.6 million
records the old binary did not finish natively after seven minutes at 4.4 GB.

**The optimisation.** Without `-L`, #1500's `variant_walker_startup_streamed`: the header is read,
and the record lines come one at a time from the `LineReader`, each projected by `vcf_record` (the
body of `vcf_records`, now per line) and turned into rows at once. With `-L`, the rest of the file
is read into the text and the old path runs as it was. The table, which was built whole in a
`String`, goes to `<output>.partial` a megabyte at a time and is renamed onto `-O` at the end.

**Why it cannot move a byte.** Without intervals `traverse` keeps every record in file order, so
the rows come in the same order from the same projection of the same line. The table reaches
`-O` only by the final rename, so a refusal still leaves no output (the partial file is removed
when it is dropped). A `-O` whose sibling cannot be created, and stdout, keep the old single
write, so their failures and their messages are unchanged. A refusal raised before or among the
records (no samples and no fields, a missing field) first reads the rest of the file, so a file
that cannot be decompressed is still refused as `not_block_compressed`, as the whole-text startup
did before anything else.

**The suites that prove it.** `variants-to-table`, the `VariantsToTable` covering array (23 of 23
rows match on linux/amd64), and the chr20 table itself.

**Result.** On gnomAD chr20 natively: 15 MB peak RSS and 5.4 s CPU (0.05x GATK's RSS in its
container, 0.07x its CPU), and the table is GATK's byte for byte (md5 f5a62ccd, 5 622 160 lines).
Streaming the records alone left 0.19 GB, which was the table in memory.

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
