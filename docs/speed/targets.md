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
## Scale F. `GatherVcfs` decodes every record of every input to read each one's first

**Ratio.** Measured at scale (the every-tool pass of `tools/speed/scale.json`, gnomAD chr20
sites, linux/arm64 in the pinned container, 6 GiB limit): GATK 2 s CPU and 0.27 GiB peak RSS;
the port 5 s and 4.26 GiB (15.98x), then killed at the limit.

**Where the memory goes.** `picard/gather_vcfs.rs` reads every input whole with `vcf_text` and
`read_shard` decodes all its records, on the block-copying path too, where only each file's header
and first record are looked at (`assertSameSamplesAndValidOrdering`) before the bytes are copied.

**The optimisation.** On the block-copying path, `vcf_prefix(path, 2)`: the header and the first two
record lines, read through a `BgzfReader` and no further. Two, because `VCFFileReader.iterator()`
decodes one record ahead. The block copy then reads each input a block at a time (the terminator
check reads only the last 64 KiB, which is all `check_termination` looks at) and writes to
`<output>.partial`, renamed onto the output at the end, instead of holding every input and the
output in memory.

**Why it cannot move a byte.** The output is the files' compressed blocks, which the text never
fed. The checks see the same header and the same first record. The second record is decoded as
the reference decodes it: a malformed second record still fails, with the same line number.
Measured against the oracle on a malformed third record: GATK gathers it (exit 0) and the port
used to refuse it (exit 4). It now gathers it, as GATK does. A non-BGZF gzip input gives the same
message as before (`decompress_all`'s error, unwrapped from the reader's `io::Error`). The copied
bytes are the same slices of the same files. A refusal still leaves no output, because the partial
file is removed when it is dropped; if `<output>.partial` cannot be created, the bytes are gathered in
memory and written as before, so the output's own failure keeps its place after the inputs'.

**The suites that prove it.** `gather-vcfs`, `picard-gather-vcfs`, the `GatherVcfs` covering array
(34 of 34 rows match on linux/amd64), and a unit test of `vcf_prefix`.

**Result.** On gnomAD chr20 natively: 4.94 GB and 3.77 s before, 17 MB and 0.07 s after (0.06x
GATK's RSS), and the same md5 (13bea3ff). Reading only the first records left 0.14 GB, which was
the compressed input and the output held whole.
## Scale H. `UpdateVCFSequenceDictionary` holds the whole VCF

**Ratio.** Measured at scale (the every-tool pass of `tools/speed/scale.json`, gnomAD chr20 sites,
`--source-dictionary chr20.dict --replace true`, linux/arm64 in the pinned container, 6 GiB limit):
GATK 13 s CPU and 0.53 GiB peak RSS; the port 4.13 GiB (7.75x) and killed at the limit.

**Where the memory goes.** `variant_walker_startup` reads the file whole, `read_vcf` decodes every
record, the kept records are cloned twice (`records`, `emitted`), and `write_vcf` builds the whole
output text before it is compressed: 11.8 GB natively.

**The optimisation.** Without `-L` (and outside a GenomicsDB workspace), #1500's
`variant_walker_startup_streamed` and `vcf_stream::Records`: each record is checked against the
dictionary (`check_variant`, the body of `update_dictionary`), filtered, and written by
`VariantStreamWriter`, which tabix-indexes a `.vcf.gz` as it goes.

**Why it cannot move a byte.** The header is built by the same lines in the same order, and the
records are encoded by the same `VcfEncoder` that `write_vcf` uses, after `header.write()`. The
records before the first one the dictionary refuses are written, then the refusal, as
`update_dictionary` did. The whole-text path refused an unreadable file first and a malformed
record next, before any other check. So every refusal here first reads the rest of the file and
answers with the earliest of those if there is one, and a dictionary refusal followed by a
malformed record leaves no output, as before.

**The suites that prove it.** The `UpdateVCFSequenceDictionary` covering array on linux/amd64, and
old against new natively on eight edge cases (malformed record, `--replace false`, a contig
missing from the dictionary with and without a later malformed record): same exit, same message,
same output, and the same `.idx` but for the output's modification time it records.

**Result.** On gnomAD chr20 natively: 11.8 GB and 14.9 s CPU on the whole-text path (with #1560's
linear index; the scan made it quadratic), 22 MB and 8.0 s streamed (0.04x GATK's RSS, 0.62x its
CPU). The `.vcf.gz` and its `.tbi` are the whole-text path's byte for byte, and the inflated VCF
is GATK's (md5 5329d093).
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

## Scale O. The Picard VCF writers held the VCF (`MakeSitesOnlyVcf`, `MergeVcfs`, `SplitVcfs`, `UpdateVcfSequenceDictionary`)

**Ratio.** At scale (linux/arm64, 6 GiB container), each killed at the limit:

| Tool | input | GATK CPU | GATK RSS |
|---|---|---:|---:|
| `MakeSitesOnlyVcf` | dbsnp138 chr20 | 8.2 s | 0.50 GiB |
| `MergeVcfs` | gnomAD chr20 + dbsnp138 chr20 | 17.3 s | 0.51 GiB |
| `SplitVcfs` (`STRICT false`) | gnomAD chr20 | 13.0 s | 0.55 GiB |
| `UpdateVcfSequenceDictionary` | gnomAD chr20, `chr20.dict` | 18.3 s | 0.63 GiB |

**Where the memory goes.** Each input was inflated whole into one string, decoded whole, then
written into a second whole string. `write_vcf` (the Picard writer) compressed that string in
memory before the file was written.

**The optimisation.** A Picard writer a record at a time (`picard::VcfStream`). It is #1500's
`VariantStreamWriter` given `CREATE_INDEX` and the `.idx` dictionary by its caller. As with
`SelectVariants`, a `.vcf.gz` is tabix indexed as it is written. The inputs are read with
`vcf_lines` (Scale N).
- `MakeSitesOnlyVcf` subsets each record's genotypes and writes it.
- `MergeVcfs`' library is split into the steps the whole run takes:
  - `HeaderChecks` checks each input's header in input order.
  - `finish` builds the merged header and the comparator.
  - `merge_sorted` is the same Java `PriorityQueue` of iterators, over the peeked heads of
    record streams.
  The whole-list `merge` now runs these same steps.
- `SplitVcfs` writes each record to its file as it is read. Some cases are left to the
  whole-text run: a `.vcf.gz` SNP file indexed beside a text INDEL file (they share one tabix
  creator), and two outputs of one name. The dictionary is read the way the whole run reads it,
  and `vcf_text` no longer runs first.
- `UpdateVcfSequenceDictionary` writes each record under the updated header (`updated_header`,
  which the whole run's `update` now builds too). It runs once the dictionary is read; the
  refusals of a missing dictionary come first, as before.

**Why it cannot move a byte.**
- The header and records are encoded as `write_vcf` encodes them, through the writer
  `write_variant_file` uses.
- The refusals the Picard writer makes before writing a byte are made before anything is written:
  a Tribble index with no dictionary, and a tabix the records' order refuses.
- `merge_sorted` checks each stream's order against the record it last gave, which is the
  whole-list check over each pair before the merge. Its queue makes the same comparisons in the
  same order.
- An input's header is its text up to `#CHROM`, which holds every line the contig checks, the
  dictionary and `with_contigs` read.
- On any refusal (a record, an input's header, the order, the writer) nothing is written and the
  whole-text path runs, refusing in its own words and order.

**The suites that prove it.** `make-sites-only-vcf`, `merge-vcfs` and their covering arrays.
Natively, old against new, the outputs and their `.tbi` are byte-identical, and every `.idx` too
except its timestamp. On the files above, and on small files with samples:
- `MakeSitesOnlyVcf`:
  - to `.vcf` and `.vcf.gz`, with and without `CREATE_INDEX`, with `SAMPLE` (repeated, and one
    the file lacks);
  - an unsorted input (tabix refusal), a malformed record, no contig lines, an undeclared FORMAT
    key, and truncated BGZF and plain gzip input.
- `MergeVcfs`:
  - two and three inputs in both orders, a `.list`, `COMMENT`, `CREATE_INDEX false`;
  - `SEQUENCE_DICTIONARY` with and without contig lines in the inputs;
  - unsorted, malformed, different samples, incompatible contigs, no dictionary, a missing input.
- `SplitVcfs`, over every pair of `.vcf` and `.vcf.gz` outputs including the shared index:
  - with `STRICT` and without, `CREATE_INDEX false`, and `SEQUENCE_DICTIONARY`;
  - a file of mixed, MNP and symbolic records, a clean one, an unsorted one, a malformed record,
    no contig lines, two outputs of one name, and an output name with no VCF extension.
- `UpdateVcfSequenceDictionary`, to `.vcf` and `.vcf.gz`, with and without `CREATE_INDEX`, with
  the dictionary from a `.dict`, a VCF, a VCF with no contig lines, a FASTA and a missing file,
  over a good input, a BGZF one, a malformed record, no contig lines and truncated BGZF.

**Result.** macOS native:

| Tool | main RSS | RSS | main CPU | CPU | RSS vs GATK | CPU vs GATK |
|---|---:|---:|---:|---:|---:|---:|
| `MakeSitesOnlyVcf` | 5.66 GB | 21 MB | 10.0 s | 6.3 s | 0.04x | 0.76x |
| `MergeVcfs` | 13.5 GB | 28 MB | 74.0 s | 52.4 s | 0.05x | 3.0x |
| `SplitVcfs` | 7.82 GB | 22 MB | 21.0 s | 7.7 s | 0.04x | 0.59x |
| `UpdateVcfSequenceDictionary` | 5.25 GB | 20 MB | 6.7 s | 6.8 s | 0.03x | 0.37x |

`MergeVcfs`' CPU is 70% `VcfEncoder::encode_into` checking each INFO, FORMAT and FILTER key
against the header. htsjdk-vcf does that with a linear scan of every header line, and gnomAD's
header has hundreds. Sent to htsjdk-io as a per-encoder set of ids, which answers the same
booleans; it is every VCF writer's cost, not this tool's.

A text `.vcf` with `CREATE_INDEX` read its whole output back for the `.idx` (650 MB for
`MakeSitesOnlyVcf` on gnomAD to `.vcf`); Scale P streams it.

## Scale P. The last Picard VCF writers (`VcfFormatConverter`, `FixVcfHeader`) and a text `.idx`

**Ratio.** At scale (gnomAD chr20 sites, linux/arm64, 6 GiB container), each killed at the limit:

| Tool | output | GATK CPU | GATK RSS |
|---|---|---:|---:|
| `VcfFormatConverter` | `.vcf` (`.idx`) | 24.2 s | 1.27 GiB |
| `FixVcfHeader` | `.vcf.gz` (`.tbi`) | 17.8 s | 0.98 GiB |

**Where the memory goes.** Each tool read, decoded and wrote the whole file, as in Scale O. A text
output with an index had one more copy: Scale O's writer read the whole output back for the
`.idx`.

**The optimisation.**
- `on_the_fly_index` is now `OnTheFlyIndex` fed the written text line by line. The whole-text
  path feeds it the text once; `VariantStreamWriter` feeds it each line as it writes. A text
  output's `.idx` no longer reads the file back.
- `VcfFormatConverter` writes each record as it is read, once the index check passes. A missing
  index is left to the whole run.
- `FixVcfHeader` reads the file twice, as `doWork` does. The first pass finds the lines the records
  use and the header lacks (`Invented`, which `fix` now runs too); the second writes the records
  under the fixed header. Every record is decoded in the first pass, whatever
  `CHECK_FIRST_N_RECORDS` says, as the whole read decoded them. `HEADER` is left to the whole run.

**Why it cannot move a byte.**
- `OnTheFlyIndex` sees the same lines at the same offsets and is finished at the same length, with
  the same dictionary, path, size and timestamp sources.
- The records and the header are Scale O's: `write_vcf`'s encoding through `write_variant_file`'s
  writer.
- On any refusal nothing is written and the whole run refuses as before.

**The suites that prove it.** `vcf-format-converter`, `fix-vcf-header` and every Scale O suite.
Natively, old against new, 117 runs give the same output, index and message (an `.idx` differs
only in its timestamp):
- `FixVcfHeader` with and without `CHECK_FIRST_N_RECORDS` and `HEADER`;
- `VcfFormatConverter` with `REQUIRE_INDEX` and `CREATE_INDEX` on and off;
- to `.vcf`, `.vcf.gz` and a name with no VCF extension;
- over an indexed input, an unindexed one, a BGZF one, undeclared INFO, FORMAT and FILTER keys,
  a malformed record, no contig lines, an unsorted file and truncated BGZF.
The 162 Scale O runs were repeated with this build and still match.

**Result.** macOS native:

| Tool | main RSS | RSS | main CPU | CPU | RSS vs GATK | CPU vs GATK |
|---|---:|---:|---:|---:|---:|---:|
| `VcfFormatConverter` | 5.25 GB | 34 MB | 7.0 s | 7.5 s | 0.03x | 0.31x |
| `FixVcfHeader` | 9.49 GB | 23 MB | 22.7 s | 12.0 s | 0.02x | 0.67x |
| `MakeSitesOnlyVcf` to `.vcf` (gnomAD) | 8.17 GB | 33 MB | 8.0 s | 7.6 s | | |

`FixVcfHeader`'s CPU is two decodes of the file, as GATK's is; what is left is the decoder's
(htsjdk-io).

## Scale Q. `LeftAlignAndTrimVariants` held the VCF

**Ratio.** At scale (gnomAD chr20 sites to `.vcf.gz`, linux/arm64, 6 GiB container), GATK takes
15.2 s CPU and 0.86 GiB; the port was killed at the limit (4.5 GiB, as far as it got).

**Where the memory goes.** The run read the whole file into one string, decoded every record, kept
every written record in a `Vec`, then encoded the whole output as one more string: four copies of
the file. Natively the peak was 9.30 GB.

**Where the time goes.** A `sample` profile of the streamed run: most of it in the engine bridge,
building per record a JEXL context that no expression reads (a hash map of every INFO key), and
rendering every attribute twice to bring it back. Under that, the decoder and the encoder.

**The optimisation.**
- A run with no `-L` streams: each record is read, aligned and written before the next is read,
  through `VariantStreamWriter`. A run with `-L` (whose traversal is the index's), GenomicsDB, or
  any refusal is left to the whole run, which refuses in its own words and order.
- The header and the per-record body (`LeftAligner::align`) are shared by both paths.
- The bridge is asked for no JEXL context (`to_engine_for(.., false)`).
- A record with no genotypes that the alignment leaves where it is (not split, and too long, not
  an indel, or with an empty window) is written as read, with no round trip through the engine.

**Why it cannot move a byte.**
- The streamed records are the whole run's, in its order (no `-L` means the file's order), aligned
  by the same body with the same bound from the record before, filtered by the same
  `variant_output_filter` and written by the same encoder and writer.
- The JEXL context is only read by `SelectVariants`' expressions.
- For a record with no genotypes and an unchanged place, `from_engine(to_engine(record))` is the
  record: the alleles come back by identity, every INFO value finds its own original (the decoder
  keeps one value per key), and the id, QUAL and filters are copied. The decision is the slow
  path's own: `largest_indel_length`, `is_indel` and the window on the same alleles.

**The suites that prove it.** `left-align-and-trim-variants`, `left-align-and-trim` and
`select-variants-output`. Natively, old against new, 243 runs give the same output, index and
message: nine inputs (plain, BGZF with an index, a malformed record, a contig the reference lacks,
an undeclared INFO key, unsorted, no records, missing, two samples with genotypes) by nine option
sets (none, `--split-multi-allelics`, with `--keep-original-ac`, `--sites-only-vcf-output`,
`--dont-trim-alleles`, `--max-indel-length 5`, `-L`, `-XL`, `--max-leading-bases 3`) by three
outputs (`.vcf`, `.vcf.gz`, no VCF extension). gnomAD chr20 gives the same `.vcf.gz` and `.tbi`.

**Result.** macOS native, gnomAD chr20:

| | RSS | CPU | RSS vs GATK | CPU vs GATK |
|---|---:|---:|---:|---:|
| main | 9.30 GB | 17.6 s | | |
| streamed | 152 MB | 17.3 s | | |
| no JEXL, unchanged records as read | 152 MB | 10.0 s | 0.16x | 0.66x |

The 152 MB is mostly chr20's bases, read once for the alignment, as GATK's reference cache holds
them. What is left of the CPU is the decoder and the encoder (htsjdk-io), and the BGZF codecs.

## Scale R. `ValidateVariants` held the VCF

**Ratio.** At scale (gnomAD chr20 sites against chr20, linux/arm64, 6 GiB container), GATK takes
9.1 s CPU and 1.19 GiB; the port took 5.36 GiB.

**Where the memory goes.** The run read the whole file into one string and decoded every record
before checking the first. Natively the peak was 4.94 GB.

**Where the time goes.** Once streamed, a `sample` profile put the system time (1.5 s of 7.4 s) in
`pread`: one read of the FASTA per record, for the REF check.

**The optimisation.**
- A run with no `-L` streams: each record is read and checked before the next is read. Nothing
  is written, so any refusal, the reader's included, goes to the whole run, which refuses in its
  own words and order. A run with `-L` or GenomicsDB is left to it as well.
- Both paths share the checks (`validate_variant_records`), handed the records where the whole run
  traversed them, after the arguments and the reference are checked.
- `ReferenceFileSource::query_windowed` reads a mebibase ahead on a miss and answers the queries
  inside that window from it.

**Why it cannot move a byte.**
- The streamed records are the whole run's, in its order, through the same checks; the run writes
  no file, and its only output is the refusal, which the streamed path never makes.
- The reference's flattening (upper case, IUPAC to `N`) is base by base, so a slice of a longer
  query is the shorter query; a query `query` refuses, or a read ahead that fails, goes to `query`
  itself. `reference_query`'s golden test now asks every query again through the window, forwards
  and then backwards.

**The suites that prove it.** `validate-variants`, and `reference_query`. Natively, old against
new, 144 runs give the same message and status: twelve inputs (plain, BGZF with an index, a
malformed record, a contig the reference lacks, an undeclared INFO key, unsorted, no records,
missing, two samples with genotypes, a GVCF, an overlapping GVCF, a wrong REF) by twelve option
sets (no reference, `-R`, `--warn-on-errors`, `--validation-type-to-exclude ALL` and `REF`,
`--validate-GVCF` alone, with `-L` and with `--fail-gvcf-on-overlap`, `-L`, `-XL`,
`--do-not-validate-filtered-records`).

**Result.** macOS native, gnomAD chr20:

| | RSS | CPU | RSS vs GATK | CPU vs GATK |
|---|---:|---:|---:|---:|
| main | 4.94 GB | 7.8 s | | |
| streamed | 17 MB | 7.4 s | | |
| reference read ahead | 22 MB | 5.4 s | 0.02x | 0.59x |

What is left of the CPU is the decoder (htsjdk-io).

## Scale S. `SortVcf` held every input

**Ratio.** At scale (gnomAD chr20 sites to `.vcf.gz`, linux/arm64, 6 GiB container), GATK takes
33.8 s CPU and 3.57 GiB (its `SortingCollection` spills to disk); the port was killed at the
limit.

**Where the memory goes.** Each input was read into one string and decoded whole, every record
held for one in-memory sort, and the output encoded as one more string. Natively the peak was
6.64 GB for one gnomAD chromosome and 11.5 GB for two inputs.

**The optimisation.** An external sort over the encoded lines.
- The headers are read first, all of them, and checked as before (`Checks`, which `sort` now runs
  too); the merged header is written at once.
- Each record is read, encoded under that header and kept with its key (contig index, start).
  Every 128 MiB of text the run is sorted stably and written beside the output; at the end the
  runs are merged, the lowest run winning a tie, and each line written as it comes out. A run
  that never fills one is sorted and written from memory.
- Any refusal (a reader, a dictionary, the samples, a contig the dictionary lacks, the encoder,
  the writer) leaves nothing written and the whole run refuses in its own words and order.

**Why it cannot move a byte.**
- `write_vcf` is the header followed by each record's encoding, so encoding first and ordering
  the lines after is the same text.
- The order is the whole run's stable sort: a run holds only records read after every earlier
  run's, each run is sorted stably, and the merge breaks a tie by run, so equal keys keep their
  input order across runs. The key is the comparator's (its contig lookup, `contig_indexes`).
- The output goes through Scale O's writer and index.

**The suites that prove it.** `sort-vcf`, and a unit test merging runs of one line, of a few and
of all of them over repeated keys. Natively, old against new, 204 runs give the same output,
index (but its timestamp) and message: one to three inputs (plain, unsorted, two samples,
unsorted samples, no records, a malformed record, a contig the dictionary lacks, an undeclared
INFO key, missing, no contig lines, truncated BGZF, two inputs either way round, different
samples, one with and one without a dictionary) by `SEQUENCE_DICTIONARY` (none, the reference's,
another) and `CREATE_INDEX false`, by three outputs. gnomAD chr20 gives the same `.vcf.gz` and
`.tbi`; a shuffled copy of it sorted with the original (five runs, every key tied across them)
gives the same `.vcf`.

**Result.** macOS native:

| input | main RSS | RSS | main CPU | CPU | RSS vs GATK | CPU vs GATK |
|---|---:|---:|---:|---:|---:|---:|
| gnomAD chr20 | 6.64 GB | 244 MB | 18.6 s | 8.5 s | 0.06x | 0.25x |
| it and a shuffled copy | 11.5 GB | 315 MB | 16.3 s | 16.1 s | | |

## Scale U. `IndexFeatureFile` decompressed a `.vcf.gz` twice to index it

**Ratio.** At scale (gnomAD chr20 sites to `.tbi`, linux/arm64), GATK takes 6.3 s CPU and
0.67 GiB; the port 7.1 s and 1.38 GiB (2.05x).

**Where the memory goes.** The compressed file, its whole text once to check it decodes and is
UTF-8, the whole text again with a map of its blocks for the tabix pointers, and every feature in
a `Vec` (twice, once for the order check). Natively the peak was 1.28 GB.

**The optimisation.** `build_tabix_streamed`: one pass over the blocks, a line at a time. Each
line's pointer is the block its first byte is in and that offset, the order check is
`check_ordering`'s (the last feature and the contigs met), and each feature goes to the creator
as it is found. Any refusal, of the decoding, the UTF-8, an empty file, the order, the creator or
the output name, is left to the whole run, which refuses in its own words and order.

**Why it cannot move a byte.** The features, their pointers and their order are `build_tabix`'s:
`BlockMap` maps a text offset to the last non-empty block starting at or before it, which is the
block the line's first byte is read from, and the end to the address past the last block. A line
ends at the same `\n` whichever block holds it, so checking UTF-8 a line at a time is checking the
whole text. The creator and `write_tabix` are the same.

**The suites that prove it.** `index-feature-file`, and its unit test, which now asks the one-pass
build for the golden's `.tbi` and for the refusal of a stream that is not BGZF. Natively, old
against new, 56 runs give the same files and message: VCF and BED (`.gz`), sorted, unsorted, with a
contig met twice, truncated, plain text under a `.gz` name, empty, no records, no last newline,
CRLF, invalid UTF-8, two BGZF files concatenated, missing, by `-O`, `--use-jdk-deflater` and an
output named as the input. gnomAD chr20 gives the same `.tbi`.

**Result.** macOS native, gnomAD chr20:

| | RSS | CPU | RSS vs GATK | CPU vs GATK |
|---|---:|---:|---:|---:|
| main | 1.28 GB | 2.3 s | | |
| one pass | 77 MB | 1.7 s | 0.11x | 0.28x |

The 77 MB is mostly the compressed file, read whole as before.

## Scale V. `CountVariants` held the text to count its lines

**Ratio.** At scale (gnomAD chr20 sites, linux/arm64), GATK takes 6.5 s CPU and 0.61 GiB; the
port 1.9 s and 0.73 GiB (1.19x).

**Where the memory goes.** The whole decompressed text, and a `Locus` for every record. Natively
the peak was 701 MB.

**The optimisation.** A VCF with a `#CHROM` line and no `-L` is counted as its lines are read:
each line `feature_of_line` finds a feature in counts one. Anything else, and any refusal (the
reader, the output), is the whole run.

**Why it cannot move a byte.** With no `-L` the count is the number of features `features` finds in
the text; the header lines up to `#CHROM` all start with `#` and find none, and the lines after it
are the same lines, read through the same reader.

**The suites that prove it.** `count-variants`. Natively, old against new, 75 runs give the same
count, file and message: fifteen inputs (plain, BGZF with an index, unsorted, truncated, plain
text under a `.gz` name, empty, no records, no last newline, CRLF, invalid UTF-8, a malformed
record, no `#CHROM` line, BED plain and compressed, missing) by no `-O`, `-O`, `-L`, `-XL` and an
`-O` in a directory that is not there.

**Result.** macOS native, gnomAD chr20: 701 MB to 13 MB, 1.2 s CPU either way: 0.02x RSS and 0.17x
CPU of GATK.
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
