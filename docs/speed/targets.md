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

## Scale I. `RemoveNearbyIndels` holds the whole VCF

**Ratio.** Measured at scale (the every-tool pass of `tools/speed/scale.json`, gnomAD chr20 sites,
linux/arm64 in the pinned container, 6 GiB limit): GATK 15 s CPU and 0.53 GiB peak RSS; the port
58 s (3.77x) and 5.31 GiB (10.04x).

**Where the time and memory go.** The quadratic index scan of `variants_in_traversal` (#1560, Scale
G) for the time. For the memory, `variant_walker_startup` reads the file whole, `read_vcf` decodes
every record, they are cloned twice, and `write_vcf` builds the whole output text: 11.7 GB natively.

**The optimisation.** `VariantBuffer` becomes `IndelSpacing`, fed one `Site` (index, indel or not,
contig, start, stop) at a time, which emits increasing indices. `remove_nearby_indels` is that loop
over a slice, so its unit tests now test the streaming core. Without `-L`, the runner reads records
from #1500's `vcf_stream`, holds each one only while the buffer can still emit it, and writes it
through `VariantStreamWriter` when it does.

**Why it cannot move a byte.** The buffer makes the same decisions over the same sites, in the same
order. The emitted indices increase, so writing each record when it is emitted gives the order the
whole list gave. Records are encoded by `write_vcf`'s own `VcfEncoder` after `header.write()`. Every
refusal first reads the rest of the file, so an unreadable file and then a malformed record are
still refused first, before any output, as on the whole-text path.

**The suites that prove it.** `remove-nearby-indels`' unit tests, its covering array on
linux/amd64, and old against new natively on gnomAD chr20 (spacing 1 and 50) and on twelve small
cases (malformed record, `--variant-output-filtering` without `-L`, `--sites-only-vcf-output`,
spacings).

**Result.** gnomAD chr20 natively: 22 MB peak RSS and 7.8 s CPU (0.04x GATK's RSS, 0.52x its CPU),
from 11.7 GB and 14.9 s on the whole-text path with #1560. The `.vcf.gz` and its `.tbi` are
identical byte for byte at spacing 1 and at spacing 50, and the inflated VCF is GATK's (md5
8546ba19).

## Every tool at scale: the ranked table

Every tool of the inventory (`tools/coverage/arrays/*.t2.json`, the Picard arrays and
`MarkDuplicates`, 209 in all) is either a step of `tools/speed/scale.json` (164 steps, 159 tools)
or carries a written reason under its `not_measured` key (50 tools). `bench.py --check` fails on any
tool that is neither. Each step runs both sides in the pinned container under one memory limit
and one thread count, sides alternating (`timer.py`, wait4 rusage: CPU is user plus system, RSS
the peak). The bar is the milestone's: CPU at most 0.5x GATK's and peak RSS at most 0.25x.

**These rows are a local pass, not the measurement.** Apple M4 Max, linux/arm64 in
`gatk-rs-oracle-arm64:4.7.0.0`, 6 GiB, 4 threads, one run per side, GATK heap `-Xmx3584m`, the port
at `c/streaming-guard` (f0498420, the streaming reads stack that main does not have yet). The
`Speed at scale` workflow regenerates this table on x86-64 and arm64 runners (14 GiB, three runs per
side) with `bench.py --rank`.

Gaps in this pass: the local Docker daemon went down mid-run, which lost `MarkDuplicatesSpark` and
with it every step after it in the germline, joint and somatic chains ("no reference output");
`BwaMemIndexImageCreator` has no BWA library on arm64, so the BWA and SV chains cannot run here;
the CRAM steps ran before `--disable-sequence-dictionary-validation` was added (the CRAM carries
the full 3366-contig header, the reference only chr20); and five GATK command lines were wrong and
are fixed in `scale.json` (`CompareIntervalLists`, `LocalAssembler`, `CollectInsertSizeMetricsSpark`,
`CollectMultipleMetricsSpark`, `GetPileupSummaries`).

The fixes the table has led to so far, each with its own entry here, its profile and its proof of
unchanged bytes: #1553 (`CheckReferenceCompatibility`, a reads input read whole for its
dictionary), #1555 (`FlagStat`), #1556 (`UnmarkDuplicates`, with `sam_output::rewrite_to`), #1557
(`AddOriginalAlignmentTags`), #1558 (`VariantsToTable`), #1559 (`GatherVcfs`), #1560 (every
variant walker: a quadratic index scan), #1561 (`UpdateVCFSequenceDictionary`) and the
`RemoveNearbyIndels` change.

| step | host | GATK CPU | port CPU | CPU ratio | GATK peak RSS | port peak RSS | RSS ratio | reps | CPU ≤ 0.5x and RSS ≤ 0.25x |
|---|---|---:|---:|---:|---:|---:|---:|---:|:-:|
| CollectAllelicCountsSpark | aarch64 - | 249 s | 9 s | 0.04 | 4.04 GiB | 0.05 GiB | 0.01 | 1 | exit 2 |
| BQSRPipelineSpark | aarch64 - | 670 s | 12 s | 0.02 | 3.83 GiB | 0.08 GiB | 0.02 | 1 | exit 2 |
| SortSamSpark | aarch64 - | 146 s | 18 s | 0.12 | 3.75 GiB | 5.98 GiB | 1.59 | 1 | killed: out of memory |
| SortVcf | aarch64 - | 34 s | 4 s | 0.13 | 3.57 GiB | 5.98 GiB | 1.68 | 1 | killed: out of memory |
| BaseRecalibratorSpark | aarch64 - | 192 s | 11 s | 0.06 | 2.90 GiB | 0.08 GiB | 0.03 | 1 | exit 2 |
| PileupSpark | aarch64 - | 83 s | 26 s | 0.31 | 2.90 GiB | 5.98 GiB | 2.06 | 1 | killed: out of memory |
| PrintReadsSpark | aarch64 - | 71 s | 24 s | 0.33 | 2.22 GiB | 5.94 GiB | 2.68 | 1 | killed: out of memory |
| ExtractOriginalAlignmentRecordsByNameSpark | aarch64 - | 27 s | 21 s | 0.80 | 2.19 GiB | 4.66 GiB | 2.13 | 1 | killed: out of memory |
| CalcMetadataSpark | aarch64 - | 45 s | 16 s | 0.37 | 1.85 GiB | 0.05 GiB | 0.03 | 1 | exit 2 |
| CollectF1R2Counts | aarch64 - | 271 s | 18 s | 0.07 | 1.77 GiB | 4.76 GiB | 2.69 | 1 | killed: out of memory |
| FlagStatSpark | aarch64 - | 28 s | 19 s | 0.67 | 1.59 GiB | 5.98 GiB | 3.76 | 1 | killed: out of memory |
| QualityScoreDistributionSpark | aarch64 - | 34 s | 30 s | 0.90 | 1.58 GiB | 5.98 GiB | 3.79 | 1 | killed: out of memory |
| CollectQualityYieldMetricsSpark | aarch64 - | 28 s | 19 s | 0.68 | 1.49 GiB | 5.98 GiB | 4.00 | 1 | killed: out of memory |
| MeanQualityByCycleSpark | aarch64 - | 24 s | 19 s | 0.76 | 1.45 GiB | 5.98 GiB | 4.13 | 1 | killed: out of memory |
| CollectBaseDistributionByCycleSpark | aarch64 - | 31 s | 21 s | 0.68 | 1.29 GiB | 5.98 GiB | 4.63 | 1 | killed: out of memory |
| VcfFormatConverter | aarch64 - | 24 s | 5 s | 0.23 | 1.27 GiB | 3.54 GiB | 2.78 | 1 | killed: out of memory |
| RevertSamSpark | aarch64 - | 82 s | 18 s | 0.22 | 1.13 GiB | 5.98 GiB | 5.27 | 1 | killed: out of memory |
| CollectAllelicCounts | aarch64 - | 42 s | 9 s | 0.22 | 1.12 GiB | 0.05 GiB | 0.04 | 1 | exit 2 |
| CallableLoci | aarch64 - | 135 s | 15 s | 0.11 | 1.04 GiB | 4.01 GiB | 3.86 | 1 | killed: out of memory |
| FixVcfHeader | aarch64 - | 18 s | 8 s | 0.43 | 0.98 GiB | 3.82 GiB | 3.89 | 1 | killed: out of memory |
| LeftAlignAndTrimVariants | aarch64 - | 15 s | 7 s | 0.49 | 0.86 GiB | 4.51 GiB | 5.27 | 1 | killed: out of memory |
| DepthOfCoverage | aarch64 - | 688 s | 6 s | 0.01 | 0.77 GiB | 0.05 GiB | 0.07 | 1 | exit 3 |
| AddOriginalAlignmentTags | aarch64 - | 113 s | 17 s | 0.15 | 0.74 GiB | 5.98 GiB | 8.03 | 1 | killed: out of memory |
| FlagStat | aarch64 - | 20 s | 14 s | 0.67 | 0.64 GiB | 5.98 GiB | 9.34 | 1 | killed: out of memory |
| UpdateVcfSequenceDictionary | aarch64 - | 18 s | 4 s | 0.23 | 0.63 GiB | 4.08 GiB | 6.48 | 1 | killed: out of memory |
| UnmarkDuplicates | aarch64 - | 88 s | 17 s | 0.19 | 0.59 GiB | 5.98 GiB | 10.20 | 1 | killed: out of memory |
| ASEReadCounter | aarch64 - | 128 s | 17 s | 0.13 | 0.58 GiB | 3.62 GiB | 6.29 | 1 | killed: out of memory |
| SelectVariants.gnomad | aarch64 - | 13 s | 7 s | 0.58 | 0.56 GiB | 5.68 GiB | 10.18 | 1 | killed: out of memory |
| LearnReadOrientationModel | aarch64 - | 10 s | 0 s | 0.00 | 0.56 GiB | 0.04 GiB | 0.07 | 1 | exit 101 |
| SplitVcfs | aarch64 - | 13 s | 5 s | 0.40 | 0.55 GiB | 3.99 GiB | 7.23 | 1 | killed: out of memory |
| UpdateVCFSequenceDictionary | aarch64 - | 13 s | 4 s | 0.33 | 0.53 GiB | 4.13 GiB | 7.75 | 1 | killed: out of memory |
| RemoveNearbyIndels | aarch64 - | 15 s | 58 s | 3.77 | 0.53 GiB | 5.31 GiB | 10.04 | 1 | killed: out of memory |
| MergeVcfs | aarch64 - | 17 s | 7 s | 0.43 | 0.51 GiB | 4.51 GiB | 8.78 | 1 | killed: out of memory |
| VcfToIntervalList | aarch64 - | 7 s | 8 s | 1.06 | 0.51 GiB | 4.79 GiB | 9.40 | 1 | killed: out of memory |
| MakeSitesOnlyVcf | aarch64 - | 8 s | 5 s | 0.65 | 0.50 GiB | 3.80 GiB | 7.68 | 1 | killed: out of memory |
| Pileup | aarch64 - | 122 s | 17 s | 0.14 | 0.46 GiB | 5.15 GiB | 11.08 | 1 | killed: out of memory |
| SplitCRAM | aarch64 - | 4 s | 10 s | 2.79 | 0.45 GiB | 2.64 GiB | 5.81 | 1 | killed: out of memory |
| VariantsToTable | aarch64 - | 75 s | 32 s | 0.43 | 0.28 GiB | 5.12 GiB | 18.19 | 1 | killed: out of memory |
| PrintFileDiagnostics | aarch64 - | 8 s | 0 s | 0.02 | 0.28 GiB | 0.29 GiB | 1.04 | 1 | exit 3 |
| CheckReferenceCompatibility | aarch64 - | 2 s | 50 s | 20.82 | 0.28 GiB | 5.98 GiB | 21.43 | 1 | killed: out of memory |
| GatherVcfsCloud | aarch64 - | 3 s | 1 s | 0.33 | 0.27 GiB | 0.70 GiB | 2.60 | 1 | exit 3 |
| GatherVcfs | aarch64 - | 2 s | 5 s | 2.28 | 0.27 GiB | 4.26 GiB | 15.98 | 1 | killed: out of memory |
| ValidateVariants | aarch64 - | 9 s | 8 s | 0.92 | 1.19 GiB | 5.36 GiB | 4.49 | 1 | ❌ neither |
| IndexFeatureFile | aarch64 - | 6 s | 7 s | 1.13 | 0.67 GiB | 1.37 GiB | 2.05 | 1 | ❌ neither |
| CountVariants | aarch64 - | 7 s | 2 s | 0.29 | 0.61 GiB | 0.73 GiB | 1.19 | 1 | 🔴 CPU only |
| PrintDistantMates | aarch64 - | 36 s | 37 s | 1.05 | 1.81 GiB | 1.46 GiB | 0.81 | 1 | ❌ neither |
| CountVariantsSpark | aarch64 - | 10 s | 2 s | 0.17 | 1.28 GiB | 0.72 GiB | 0.57 | 1 | 🔴 CPU only |
| PreprocessIntervals | aarch64 - | 2 s | 153 s | 65.06 | 0.34 GiB | 0.14 GiB | 0.40 | 1 | ❌ neither |
| PrintBGZFBlockInformation | aarch64 - | 3 s | 0 s | 0.01 | 0.30 GiB | 0.07 GiB | 0.22 | 1 | ✅ met |
| PrintReadsHeader | aarch64 - | 2 s | 7 s | 3.10 | 0.29 GiB | 0.05 GiB | 0.18 | 1 | 🔴 RSS only |
| GetSampleName | aarch64 - | 2 s | 6 s | 2.87 | 0.30 GiB | 0.05 GiB | 0.16 | 1 | 🔴 RSS only |
| CountBases | aarch64 - | 24 s | 32 s | 1.32 | 0.53 GiB | 0.05 GiB | 0.09 | 1 | 🔴 RSS only |
| DumpTabixIndex | aarch64 - | 3 s | 0 s | 0.00 | 0.27 GiB | 0.02 GiB | 0.07 | 1 | ✅ met |
| PrintReads | aarch64 - | 78 s | 81 s | 1.03 | 0.73 GiB | 0.05 GiB | 0.07 | 1 | 🔴 RSS only |
| CountReads | aarch64 - | 24 s | 31 s | 1.26 | 0.81 GiB | 0.05 GiB | 0.06 | 1 | 🔴 RSS only |
| FilterIntervals | aarch64 - | 3 s | 4 s | 1.04 | 0.53 GiB | 0.03 GiB | 0.06 | 1 | 🔴 RSS only |
| CountReadsSpark | aarch64 - | 21 s | 33 s | 1.60 | 1.35 GiB | 0.05 GiB | 0.04 | 1 | 🔴 RSS only |
| AnnotateIntervals | aarch64 - | 4 s | 0 s | 0.11 | 0.47 GiB | 0.02 GiB | 0.04 | 1 | ✅ met |
| CountBasesSpark | aarch64 - | 30 s | 33 s | 1.10 | 1.61 GiB | 0.05 GiB | 0.03 | 1 | 🔴 RSS only |
| BaseRecalibrator.cram | aarch64 - | GATK did not finish (exit 2) |
| BwaMemIndexImageCreator | aarch64 - | GATK did not finish (exit 3) |
| CRAMIssue8768Detector | aarch64 - | GATK did not finish (exit 1) |
| CollectInsertSizeMetricsSpark | aarch64 - | GATK did not finish (exit 1) |
| CollectMultipleMetricsSpark | aarch64 - | GATK did not finish (exit 52) |
| CompareIntervalLists | aarch64 - | GATK did not finish (exit 3) |
| CountReads.cram | aarch64 - | GATK did not finish (exit 2) |
| FlagStat.cram | aarch64 - | GATK did not finish (exit 2) |
| GetPileupSummaries | aarch64 - | GATK did not finish (exit 137) |
| LocalAssembler | aarch64 - | GATK did not finish (exit 1) |
| PrintReads.cram | aarch64 - | GATK did not finish (exit 2) |
| AlleleFrequencyQC | ? | not run: no reference output from GenotypeGVCFs to run on |
| AnalyzeCovariates | ? | not run: no reference output from BaseRecalibrator to run on |
| AnnotateVcfWithBamDepth | ? | not run: no reference output from GenotypeGVCFs to run on |
| AnnotateVcfWithExpectedAlleleFraction | ? | not run: no reference output from GenotypeGVCFs, CalculateMixingFractions to run on |
| ApplyBQSR | ? | not run: no reference output from MarkDuplicatesSpark, BaseRecalibrator to run on |
| ApplyBQSRSpark | ? | not run: no reference output from BaseRecalibrator to run on |
| ApplyVQSR | ? | not run: no reference output from GenotypeGVCFs, VariantRecalibrator to run on |
| BaseRecalibrator | ? | not run: no reference output from MarkDuplicatesSpark to run on |
| BwaAndMarkDuplicatesPipelineSpark | aarch64 - | not run: no reference output from BwaMemIndexImageCreator to run on |
| BwaSpark | aarch64 - | not run: no reference output from BwaMemIndexImageCreator to run on |
| CalculateContamination | aarch64 - | not run: no reference output from GetPileupSummaries to run on |
| CalculateGenotypePosteriors | ? | not run: no reference output from GenotypeGVCFs to run on |
| CalculateMixingFractions | ? | not run: no reference output from GenotypeGVCFs to run on |
| CallCopyRatioSegments | aarch64 - | not run: no reference output from ModelSegments to run on |
| CollectReadCounts | aarch64 - | not run: no reference output from ApplyBQSR to run on |
| CollectSVEvidence | ? | not run: timer failed: failed to connect to the docker API at unix:///Users/benjamin/.docker/run/docker.sock; check if the path is correct and if the daemon is running: dial unix /Users/benjamin/.docker/run/docker.sock: connect: no such file or directory |
| CombineGVCFs | ? | not run: no reference output from HaplotypeCaller to run on |
| CombineSegmentBreakpoints | aarch64 - | not run: no reference output from ModelSegments, CallCopyRatioSegments to run on |
| CompareBaseQualities | ? | not run: no reference output from MarkDuplicatesSpark, ApplyBQSR to run on |
| CompareDuplicatesSpark | ? | not run: no reference output from MarkDuplicatesSpark to run on |
| Concordance | ? | not run: no reference output from GenotypeGVCFs, FilterMutectCalls to run on |
| CondenseDepthEvidence | ? | not run: no reference output from CollectSVEvidence to run on |
| ConvertCountsToDepthFile | aarch64 - | not run: no reference output from CollectReadCounts to run on |
| CountFalsePositives | ? | not run: no reference output from FilterMutectCalls to run on |
| DenoiseReadCounts | aarch64 - | not run: no reference output from CollectReadCounts to run on |
| DiscoverVariantsFromContigAlignmentsSAMSpark | ? | not run: no reference output from FindBreakpointEvidenceSpark to run on |
| EvaluateInfoFieldConcordance | ? | not run: no reference output from GenotypeGVCFs, ApplyVQSR to run on |
| ExampleMultiFeatureWalker | ? | not run: no reference output from CollectSVEvidence to run on |
| ExtractSVEvidenceSpark | ? | not run: timer failed: failed to connect to the docker API at unix:///Users/benjamin/.docker/run/docker.sock; check if the path is correct and if the daemon is running: dial unix /Users/benjamin/.docker/run/docker.sock: connect: no such file or directory |
| ExtractVariantAnnotations | ? | not run: no reference output from GenotypeGVCFs to run on |
| FastaAlternateReferenceMaker | ? | not run: no reference output from GenotypeGVCFs to run on |
| FilterAlignmentArtifacts | ? | not run: no reference output from ApplyBQSR, FilterMutectCalls, BwaMemIndexImageCreator to run on |
| FilterMutectCalls | ? | not run: no reference output from Mutect2 to run on |
| FilterVariantTranches | ? | not run: no reference output from ApplyVQSR to run on |
| FilterVcf | ? | not run: no reference output from GenotypeGVCFs to run on |
| FindBadGenomicKmersSpark | aarch64 - | not run: timer failed: time="2026-11-25T13:22:20+01:00" level=error msg="error waiting for container: unexpected EOF" |
| FindBreakpointEvidenceSpark | ? | not run: no reference output from BwaMemIndexImageCreator, FindBadGenomicKmersSpark to run on |
| GatherBQSRReports | ? | not run: no reference output from BaseRecalibrator to run on |
| GatherPileupSummaries | aarch64 - | not run: no reference output from GetPileupSummaries to run on |
| GatherTranches | ? | not run: no reference output from VariantRecalibrator to run on |
| GenomicsDBImport | ? | not run: no reference output from HaplotypeCaller to run on |
| GenotypeGVCFs | ? | not run: no reference output from HaplotypeCaller to run on |
| GnarlyGenotyper | ? | not run: no reference output from ReblockGVCF to run on |
| HaplotypeCaller | ? | not run: no reference output from ApplyBQSR to run on |
| HaplotypeCallerSpark | ? | not run: no reference output from ApplyBQSR to run on |
| MarkDuplicates | ? | not run: timer failed: failed to connect to the docker API at unix:///Users/benjamin/.docker/run/docker.sock; check if the path is correct and if the daemon is running: dial unix /Users/benjamin/.docker/run/docker.sock: connect: no such file or directory |
| MarkDuplicatesSpark | ? | not run: timer failed: failed to connect to the docker API at unix:///Users/benjamin/.docker/run/docker.sock; check if the path is correct and if the daemon is running: dial unix /Users/benjamin/.docker/run/docker.sock: connect: no such file or directory |
| MergeAnnotatedRegions | aarch64 - | not run: no reference output from ModelSegments to run on |
| MergeAnnotatedRegionsByAnnotation | aarch64 - | not run: no reference output from CallCopyRatioSegments to run on |
| MergeMutectStats | ? | not run: no reference output from Mutect2 to run on |
| ModelSegments | aarch64 - | not run: no reference output from DenoiseReadCounts to run on |
| Mutect2 | ? | not run: no reference output from ApplyBQSR to run on |
| PathSeqBuildKmers | ? | not run: timer failed: failed to connect to the docker API at unix:///Users/benjamin/.docker/run/docker.sock; check if the path is correct and if the daemon is running: dial unix /Users/benjamin/.docker/run/docker.sock: connect: no such file or directory |
| PathSeqFilterSpark | ? | not run: no reference output from PathSeqBuildKmers to run on |
| PrintReadCounts | aarch64 - | not run: no reference output from CollectReadCounts to run on |
| PrintSVEvidence | ? | not run: no reference output from CollectSVEvidence to run on |
| PrintVariantsSpark | aarch64 - | not run: timer failed:  |
| ReadsPipelineSpark | ? | not run: timer failed: time="2026-11-25T13:23:10+01:00" level=error msg="Error waiting for container: Canceled: grpc: the client connection is closing: context canceled" |
| ReblockGVCF | ? | not run: no reference output from HaplotypeCaller to run on |
| ReferenceBlockConcordance | ? | not run: no reference output from HaplotypeCaller, ReblockGVCF to run on |
| RenameSampleInVcf | ? | not run: no reference output from GenotypeGVCFs to run on |
| ScoreVariantAnnotations | ? | not run: no reference output from GenotypeGVCFs, TrainVariantAnnotationsModel to run on |
| SelectVariants | ? | not run: no reference output from ApplyVQSR to run on |
| SiteDepthtoBAF | ? | not run: no reference output from CollectSVEvidence to run on |
| StructuralVariantDiscoverer | ? | not run: no reference output from FindBreakpointEvidenceSpark to run on |
| StructuralVariationDiscoveryPipelineSpark | ? | not run: no reference output from BwaMemIndexImageCreator, FindBadGenomicKmersSpark to run on |
| SvDiscoverFromLocalAssemblyContigAlignmentsSpark | ? | not run: no reference output from FindBreakpointEvidenceSpark to run on |
| TagGermlineEvents | aarch64 - | not run: no reference output from CallCopyRatioSegments to run on |
| TrainVariantAnnotationsModel | ? | not run: no reference output from ExtractVariantAnnotations to run on |
| VCFComparator | ? | not run: no reference output from HaplotypeCaller, ReblockGVCF to run on |
| ValidateBasicSomaticShortMutations | ? | not run: no reference output from FilterMutectCalls to run on |
| VariantAnnotator | ? | not run: no reference output from GenotypeGVCFs to run on |
| VariantEval | ? | not run: no reference output from GenotypeGVCFs to run on |
| VariantFiltration | ? | not run: no reference output from GenotypeGVCFs to run on |
| VariantRecalibrator | ? | not run: no reference output from GenotypeGVCFs to run on |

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
`Speed` rows, all on `target/dist/gatk-rs`; the in-process suites unchanged on `release`.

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

## 14. The region callers on several threads

**Ratio.** GATK's `HaplotypeCaller` and `Mutect2` call their regions on one thread. Before this
entry the port did as well, except for its Spark tool's shards.

**Where the time goes.** Assembly and the PairHMM are nearly all of a region's time and need nothing
from another region. The rest is a chain: reads in order, loci in order, records in order.

**The optimisation.** One pool of threads walks windows of loci and calls regions, up to the
annotated records. The reads are read ahead, and the output is written, on a thread each. What is
left on the calling thread is the downsampler, the cut of the regions and the order of the output.

**Why it cannot move a byte.** [hc-m2-threads.md](../hc-m2-threads.md) lists what a region leaves to
the next. A region that needed any of it is genotyped again in its turn, and what cannot be undone
stays in turn or on one thread.

**The suites that prove it.** `thread_independence.py`, on the covering arrays at 1 and 4 threads
and on NA12878 chr20:10-14 Mb at 1, 2, 4 and all threads; the tests of `in_order.rs`.

**Result.** HG002 chr20:1-3000000, macOS arm64, 8 threads, medians of five runs that alternate with
the build before this entry, whose callers used the threads for the PairHMM and the reads alone:

| | Wall | CPU |
|---|---:|---:|
| `HaplotypeCaller` | 3.44 → 0.95 s | 7.14 → 5.93 s |
| `HaplotypeCaller -ERC GVCF` | 4.79 → 1.21 s | 11.49 → 8.92 s |
| `Mutect2` | 3.93 → 1.09 s | 8.47 → 6.95 s |

It costs memory, the regions and the reads in flight: 129 to 144 MiB before, 217 to 225 after. Entry
18 gives most of it back.

## 15. The joint callers on several threads

**Ratio.** Entry 12's: one thread for the port as for GATK.

**Where the time goes.** Decoding the input's lines, the annotations and the output's text, a record
at a time; in `GenomicsDBImport`, half of it in the deflate of TileDB's tiles.

**The optimisation.** Each input is cut into pieces of whole lines, which the threads inflate,
decode and, for the tools that take one record at a time, call. The merge stays in order on the
calling thread, and the merged records are made and encoded on the threads. A thread writes; the
output's blocks are deflated beside it. `ReblockGVCF` reblocks pieces too, cut at a variant that
nothing before it reaches, and the query of a workspace is cut between two records.
`GenomicsDBImport` makes its cells and tiles on the threads, and keeps the columns a thread has just
deflated, which come back between samples.

**Why it cannot move a byte.** Pieces and records are numbered and taken in their order. Blocks are
cut where one thread cuts them, so the compressed file and its index are the same too. A piece that
starts from a guess (no reference block open, or the calls that go on over its first column) is
checked against what the piece before it left, and done again in its turn when they differ.

**The suites that prove it.** The goldens of these tools; `bgzf`'s test of the threaded writer
against the serial one; whole files compared at 1 and 8 threads.

**Result.** Three 1000 Genomes samples, chr20:1-8000000, measured as entry 14: `CombineGVCFs` 12.40
→ 1.33 s of wall, `GenotypeGVCFs` 2.05 → 0.37 s, from a workspace 3.76 → 1.18 s, `ReblockGVCF` 1.31
→ 0.36 s, `GenomicsDBImport` 3.58 → 0.95 s. The CPU of `GenotypeGVCFs` and `ReblockGVCF` went up
with it, 2.04 → 2.75 and 1.30 → 2.86 s; what entries 19 and 20 take off is in the last table.

## 16. The pair-HMM on the cells that count

**Ratio.** Entry 12's.

**Where the time goes.** The Java-order kernel was 40 % of HaplotypeCaller's CPU. It computes every
cell of a read against every haplotype, though nearly all of a likelihood comes from the few
diagonals next to where the read lies.

**The optimisation.** `pair_hmm_band`, for 3 to 31 haplotypes. A pass over the read in bytes,
against the letters that any of its haplotypes has at each column, gives an upper bound of every
cell of all the haplotypes at once; a pass back chooses the diagonals. The Java-order recurrence
then runs on these alone, twice side by side: once with nothing coming in from outside, once with
the bounds.

**Why it cannot move a byte.** The recurrence adds and multiplies numbers that are not negative, and
rounding keeps their order, so the whole matrix's sum lies between the two. The caller sees its
`StrictMath.log10`: where both ends have the same, that is the answer. Where they have not, the band
is widened once, then the whole matrix is computed. A likelihood that `normalizeLikelihoods` raises,
or of a read that the filter drops, need only be shown to be low enough. The results file, the debug
output and a disabled cap keep the whole matrices.

**The suites that prove it.** `pair_hmm_band`'s tests hold every cell of the whole matrices against
its bound, and the normalised answers against the Java-order kernel's bits, on random regions with
repeats, `N`, low and varying gap qualities, and reads that go past the haplotypes.

**Result.** On pairs of HG002 chr20 with 3 to 31 haplotypes, 0.52 to 0.66 of the cycles of the
kernel it replaces. AVX-512 keeps its eight-lane kernel, which it was not measured against.

## 17. The active regions, one read after the other

**Ratio.** Entry 12's.

**Where the time goes.** Each locus had its pileup made, an element for each read, only to add up
the same few numbers for each element. With several samples each pileup was split as well, and the
header looked through for each read's sample once more for every sample: over half of the CPU of
`HaplotypeCaller` on three samples.

**The optimisation.** The reads of a window add to the sums of the loci they cover, a run of bases
at a time. `HaplotypeCaller` keeps one set of sums for each sample, `Mutect2` the alternates and the
F1R2 counts of each. The reference model of a GVCF is added up in the same way.

**Why it cannot move a byte.** The sums are floating point, so their order counts: the reads are
taken in the order a pileup holds them, one sample's after the other's, and add the very terms the
elements did. A window that is not sorted, or has a read without bases, is walked by pileups, which
tell what becomes of it. So is one with pileup detection or `--ploidy-regions`.

**The suites that prove it.** `hc_is_active` and the tests in `mutect2.rs` and
`reference_confidence_model.rs` hold both ways against each other on random reads of several
samples; `hc_is_active`'s golden is GATK's.

**Result.** `HaplotypeCaller` on three samples, chr20:5000000-5400000: 390 → 192 G instructions.
`Mutect2` on several tumour samples with F1R2 counts: 273 → 231 G. One sample is in the table at the
end of entry 22.

## 18. The callers' reference in pieces

**Ratio.** Memory, not time: 62 of the 213 MiB of `HaplotypeCaller`'s peak on 8 threads were one
contig's bases.

**Where the memory goes.** The callers read a contig's bases whole, 62 MiB for chr20 and 238 MiB for
chr1, to look at a few hundred at a time.

**The optimisation.** `SharedReference` reads the reference 262,144 bases at a time and holds the
six pieces used last, for all the threads. A stretch across a border is put together from two.

**Why it cannot move a byte.** The bases are the same; only where they are held changes. What asks
past a contig's end gets what the whole contig gave, the bases up to the end.

**The suites that prove it.** `region_callers_against_gatk` holds GATK 4.7.0.0's own records of
reads at both ends of a contig, across the first border and with the largest region at 50, 300 and
2,147,483,647 bases. At the last, GATK's `int` wraps: it cuts the regions at every locus, loses
calls and writes one twice, and so does the port now.

**Result.** HG002 chr20:1-3000000, peak footprint on 8 threads: 213 → 150 MiB, for the same
instructions.

## 19. `GenotypeGVCFs`, less copied and less waited for

**Ratio.** Entry 12's.

**Where the time goes.** A quarter in the allocator: a site's genotypes, alleles and INFO texts were
copied at each of a dozen steps. macOS's allocator takes 28 ns for a pair of calls with one thread
and 50 to 90 with several, so the threads of entry 15 paid for the copies twice. With
`--include-non-variant-sites` every base merged the same records again.

**The optimisation.** The merge, the frequencies, the subsetting and the annotations read the
genotypes where they are and make one copy of what is written; the last steps change it in place.
The likelihoods' working vectors stay with the thread. By locus, a base whose records are those of
the base before, with none that starts there, takes the same line but for POS and REF, and the bases
are called on the threads by stretches.

**Why it cannot move a byte.** The same operations in the same order on the same numbers. A stretch
begins with the records that reach into it, and the calls that need the base before them are made in
their turn.

**The suites that prove it.** The goldens of `GenotypeGVCFs`; `loci_called_ahead_are_the_walks`
holds the stretches against the walk one base after the other on random records.

**Result.** Three samples, chr20:1-8000000, one thread: 37.6 → 27.2 G instructions. With
`--include-non-variant-sites` on chr20:1-1000000: 77.4 → 18.1 G.

## 20. A line's columns, for `CombineGVCFs`, `GenomicsDBImport` and `ReblockGVCF`

**Ratio.** Entry 12's.

**Where the time goes.** `str::split(char)`: 24 % of CombineGVCFs, 16 % of GenomicsDBImport, 11 % of
ReblockGVCF. For each field it starts a word search and then compares the character it found, and
most fields of a reference block are one to four bytes long.

**The optimisation.** `feature_reader::split_byte` reads those bytes one after the other.
GenomicsDBImport makes a plain block's cell before it looks for values its reader would lose, which
such a line cannot hold. A block's number is read in one pass instead of three. `CombineGVCFs`
writes a plain block's line at once, without a record for the encoder to print.

**Why it cannot move a byte.** The same fields and the same numbers accepted.

**The suites that prove it.** `split_byte_is_split`,
`a_block_held_as_its_line_is_merged_as_its_record_is`, `a_number_is_read_only_as_java_prints_it`,
the goldens of the three tools.

**Result.** One thread, chr20:1-8000000, instructions: `CombineGVCFs` 79.1 → 58.9 G,
`GenomicsDBImport` 104.8 → 90.3 G, `ReblockGVCF` 9.3 → 8.8 G.

## 21. A GenomicsDB workspace, read by the cell

**Ratio.** Entry 12's.

**Where the time and memory go.** Over half of `GenotypeGVCFs` on a workspace was the query. Each of
its sixty windows kept a mebibyte that was already read. Each cell had its ALT made anew and each
record of reference blocks alone had its alleles merged before it was found to be one that
`GenotypeGVCFs` drops. The header looked for each contig in every line.

**The optimisation.** A window lets go of what is behind each time it reads a tile. A cell keeps the
ALT of the one before it when they are the same bytes. The records to drop are asked first, on the
cells' own fields. The contigs are looked up in a set, and a tile's sums are kept in a register.

**Why it cannot move a byte.** The windows hold every byte from the cell being read on. The question
about a block is the one that was asked after the merge, with the same REF; a record that is not
taken there goes the whole way as before.

**The suites that prove it.** `genomicsdb_query`'s tests, among them
`a_record_taken_as_plain_is_written_as_a_plain_line`; `genomicsdb_query_end_to_end`.

**Result.** Three samples, chr20:1-8000000, one thread: 89.4 → 70.2 G instructions, 126 → 74 MiB.

## 22. What the PairHMMs keep for each thread

**Ratio.** Memory, not time: on the heaviest regions of chr20 (28.0-30.5 Mb, HG002 at 30x), fgkl's
matrices were 69 of the 169 MiB that `HaplotypeCaller` had live on 4 threads.

**Where the memory goes.** fgkl keeps, for each thread, a state for every read base, every lane and
every column of the longest haplotype it has met, once for each of its kernels: `f32` and `f64`, and
on AVX-512 the two again in AVX2's lanes, for a region's last reads. The Java-order kernel kept a
column for each haplotype.

**The optimisation.** fgkl's `f64` kernel is not run: what it would answer again is known to lie
under 10^-64, which is enough beside a better haplotype, or to drop the read. A read of which
neither can be said goes to the Java order. The Java-order kernel holds a column only while a
haplotype still resumes from it, and haplotypes that resume at the same one share it.

**Why it cannot move a byte.** An answer that counts is the Java order's, as before (entry 13). A
shared column holds the bits its copies held.

**The suites that prove it.** `normalised_answers_are_the_java_order_kernels`, which meets lost
answers and reads whose every answer is lost;
`haplotypes_sharing_prefixes_give_each_pairs_own_bits`, on every kernel the host has.

**Result.** chr20:28000000-30500000, 4 threads, peak footprint: `HaplotypeCaller` 209 → 172 MiB,
`Mutect2` 213 → 170 MiB. fgkl still keeps a state for columns no haplotype resumes from; that is a
change to fgkl.

Entries 14 to 22 together: instructions retired and peak footprint, one run each, since the machine
was shared. HG002 chr20:1-3000000 for the callers (three 1000 Genomes samples where it says so),
three 1000 Genomes samples, chr20:1-8000000, for the joint callers (one for `ReblockGVCF`); macOS
arm64.

| | 1 thread | | 8 threads | |
|---|---:|---:|---:|---:|
| `HaplotypeCaller` | 138.7 → 82.0 G | 106 → 50 MiB | 139.3 → 83.0 G | 136 → 140 MiB |
| `HaplotypeCaller -ERC GVCF` | 220.7 → 107.8 G | 113 → 49 MiB | 221.3 → 108.5 G | 144 → 151 MiB |
| `HaplotypeCaller`, three samples | 2969.8 → 1108.9 G | 173 → 115 MiB | 2964.6 → 1112.2 G | 193 → 262 MiB |
| `Mutect2` | 162.3 → 102.1 G | 106 → 47 MiB | 163.1 → 102.4 G | 128 → 149 MiB |
| `HaplotypeCallerSpark` | 193.6 → 82.2 G | 104 → 47 MiB | 196.1 → 83.4 G | 138 → 131 MiB |
| `RampedHaplotypeCaller` | 139.1 → 82.5 G | 114 → 50 MiB | 140.0 → 83.6 G | 137 → 145 MiB |
| `GenotypeGVCFs` | 37.7 → 26.8 G | 24 → 26 MiB | 37.8 → 27.0 G | 25 → 77 MiB |
| `GenotypeGVCFs`, workspace | 102.8 → 70.1 G | 103 → 75 MiB | 102.6 → 74.2 G | 109 → 84 MiB |
| `CombineGVCFs` | 253.8 → 58.8 G | 28 → 32 MiB | 254.5 → 60.1 G | 28 → 68 MiB |
| `ReblockGVCF` | 27.4 → 8.0 G | 24 → 24 MiB | 27.5 → 8.1 G | 24 → 43 MiB |
| `GenomicsDBImport` | 137.9 → 90.1 G | 82 → 34 MiB | 138.2 → 90.9 G | 82 → 68 MiB |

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

## 6. The four fixture losers, again (W12 §3b)

**Ratio.** After entry 1, on x86-64 (`tools/speed/current.json`): `FlowPairHMMAlignReadsToHaplotypes`
2.83 steady, `ModelSegments` 1.51, `VariantRecalibrator` 1.01, `HaplotypeBasedVariantRecaller` 0.97;
peak RSS 0.04x to 0.09x the reference's on all four, so only CPU is at stake.

**Where the time goes, and the optimisation.** Profiles by macOS `sample`, on longer runs of the
same rows where the fixture is too short to sample (more MCMC samples, or the input repeated):

| Tool | profile | change |
|---|---|---|
| `FlowPairHMMAlignReadsToHaplotypes` | `jmath::math::log10` per cell, on a few hundred distinct inputs | a per-thread direct-mapped cache of `log10` by the input's bits |
| `ModelSegments` | `hetLogLikelihood`'s logarithms and log-gammas, a dozen per het per sampler evaluation | three per-thread caches keyed by their inputs' bits: the whole answer (a segment's hets repeat counts), the terms the outlier probability does not enter (its sampler moves `pi` alone), the outlier term's count-only parts |
| `VariantRecalibrator` | every resource scanned whole per variant; then `Math.log(10)` per datum per Gaussian, an array per evaluation, a temporary matrix per scatter term | the resources indexed by contig and start, in file order; `log(10)` once; the cross terms and scatter terms summed in place |
| `HaplotypeBasedVariantRecaller` | the one-read PairHMM | the engine's batched recursion, several reads side by side |

**Why it cannot move a byte.** Each cache holds the value of a pure function of exactly the bits it
is keyed by, so a hit returns the bits the computation returns, and a collision only recomputes.
The `ModelSegments` terms are cached as the operands they were, so every sum keeps its order.
The resource index returns the scan's records in the scan's order, filtered by the same
predicate. The EM's in-place sums are the same multiplies and adds in the same order (a term
added as formed is what `plusEquals` of the term matrix does element by element). The batched
PairHMM does each lane's own unfused operations.

**The suites that prove it.** `pair_hmm_port` (batched against one-read, bit for bit); new unit
tests: the flow `log10` cache against `jmath`, the `ModelSegments` likelihood against the
uncached body kept under `cfg(test)` over more keys than slots (a planted reordering fails it),
the resource index against the scan. The tools' suites, and locally every output file of the four
fixture rows, and of `ModelSegments` at 2000 samples, identical to main's. `ModelSegments`' sampler
is otherwise covered only by the x86 conformance job: its outputs differ from an **arm64** JVM's
on main already (its `Math.exp` is not x86's), so a local oracle run cannot vouch for it.

**Result, natively (M-series, one binary each side, minimum CPU of five, alternated twice,
identical outputs).** x86-64 pending: the `Speed` run on this branch.

| Tool | main | this change | |
|---|---:|---:|---:|
| `FlowPairHMMAlignReadsToHaplotypes` | 169 ms | 21 ms | 8.0x |
| `ModelSegments` | 490 ms | 216 ms | 2.3x |
| `ModelSegments`, 2000 samples | 10.04 s | 4.16 s | 2.4x |
| `VariantRecalibrator` | 110 ms | 56 ms | 2.0x |
| `HaplotypeBasedVariantRecaller` | 20 ms (340M instructions) | 16.5 ms (242M) | 1.2x |

## 7. The allocator, measured against glibc (W12, P0)

**Profile.** Entry 3 (#1541) measured mimalloc against Apple's allocator only: 3 to 13% less CPU,
and PrintReads' peak RSS 8% higher. Its own criterion is against glibc, which is what the shipped
Linux binary links.

**The optimisation.** The same `#[global_allocator]` line in `crates/gatk-cli/src/main.rs`.

**Why it cannot move a byte.** Entry 3's argument: an allocator chooses addresses, and no address
reaches an output the suites check.

**The suites that prove it.** Entry 3's. The decision rule, written before measuring: kept only if,
on Linux against glibc, no measured tool's peak RSS rises and the CPU of each falls or holds.

**Result: refused.** Linux arm64 (Docker, `rust:1.97.1-bookworm`, glibc 2.36), the streaming base
`c/streaming-guard` (f0498420) since main holds whole inputs, the same build with and without the
line, three rounds alternated, GNU `time`. PrintReads, chr20:30-32 Mb of NA12878 30x:

| | user + sys | peak RSS |
|---|---:|---:|
| glibc | 13.0 to 13.5 s | 32 to 37 MB |
| mimalloc | 13.1 to 13.7 s | 81 to 102 MB |

The reads are the same; the headers differ only by the output path in `@PG`. CPU holds and peak RSS
rises 2.5x, so the rule above refuses it. HaplotypeCaller and Mutect2 on the same slice were killed
by the shared Docker VM before finishing on both allocators, so they were not measured there.

**The others, and the threaded callers.** The same PrintReads row with jemalloc (`tikv-jemallocator`
0.6) and with both allocators told to return memory at once (`MIMALLOC_PURGE_DELAY=0
MIMALLOC_ARENA_EAGER_COMMIT=0`, `_RJEM_MALLOC_CONF=dirty_decay_ms:0,muzzy_decay_ms:0`): mimalloc so
tuned holds glibc's 34 to 41 MB at the same CPU; jemalloc takes 74 to 110 MB either way, at no less
CPU. Then HaplotypeCaller and Mutect2 on #1474's branch (`c/hc-multicore`, e8ed8e2f, which streams
its output), 4 threads, its `#[global_allocator]` line against the same build without it:

| Row | allocator | user + sys | peak RSS | wall |
|---|---|---:|---:|---:|
| HaplotypeCaller, 1 Mb | glibc | 8.2 to 9.8 s | 99 to 103 MB | 6.3 to 7.4 s |
| | mimalloc | 7.8 to 8.6 s | 156 to 171 MB | 5.2 to 5.7 s |
| | mimalloc, tuned | 6.9 to 8.9 s | 116 to 124 MB | 4.7 to 5.8 s |
| HaplotypeCaller, 1 Mb, `-ERC GVCF` | glibc | 16.7 to 20.3 s | 103 MB | 11.7 to 12.1 s |
| | mimalloc | 13.2 to 15.2 s | 169 to 172 MB | 6.5 to 7.6 s |
| | mimalloc, tuned | 14.6 to 22.1 s | 121 to 135 MB | 6.9 to 10.7 s |
| Mutect2, 200 kb | glibc | 2.8 to 2.9 s | 154 to 157 MB | 2.1 to 2.2 s |
| | mimalloc | 2.3 to 2.4 s | 212 to 238 MB | 1.6 to 1.8 s |
| | mimalloc, tuned | 2.4 to 2.5 s | 183 to 188 MB | 1.7 to 1.8 s |

Every VCF, GVCF and stats file is the same across allocators (the `.idx` differs by its file
timestamp only). Under threads mimalloc buys 10 to 20% of CPU and a third of the wall clock for 45 to
65% more peak RSS, 20% when tuned: the trade the rule refuses. So glibc stays, and #1474's
`#[global_allocator]` line should not land. What would let it back is an allocator that keeps the
threaded gain without the resident growth, measured against this table.

## 8. Profile-guided optimisation of the shipped binary (W12, P0)

**Profile.** The binary's hot paths (the PairHMM, BGZF, the VCF and BAM codecs, the read
walkers) are a small part of a 28 MB binary built without knowing which branches are taken.

**The optimisation.** `-Cprofile-generate`, a training run over the speed rows and the chr20 smoke
slice, `llvm-profdata merge`, `-Cprofile-use`. Only the build changes.

**Why it cannot move a byte.** A profile steers inlining, block layout and branch weights, never the
meaning of an operation. Rust has no fast-math, so LLVM may not reassociate, contract or otherwise
change a floating-point result whatever it inlines; integer and memory semantics are the language's.
What could move bytes is a miscompile, and the suites run the PGO binary to catch one, as they would
any compiler change.

**The suites that prove it.** Every end-to-end test and covering array, run on the PGO binary, and
the smoke slice's outputs compared with the non-PGO binary's. Kept only if CPU falls with no RSS rise.

**Result: promising, not landed.** Linux arm64 (Docker, `rust:1.97.1-bookworm`), main, trained on
the 139 fixture rows of `current.json`, three rounds alternated, user + sys from GNU `time`, on a
machine other jobs shared. Every output of the 139 rows (215 files) is the same as the non-PGO
binary's, apart from one `# Started on` timestamp that also differs between two non-PGO runs.

| Run | base | PGO |
|---|---:|---:|
| the 139 fixture rows, total | 1.20 s | 0.93 s |
| `ModelSegments`, 2000 samples | 10.6 to 14.6 s | 9.0 to 12.1 s |
| `VariantRecalibrator`, the fixture repeated 40x | 222 to 254 s | 232 to 271 s |

Peak RSS moved by a median of 3% down. The fixture rows are the training set, so their total is
optimistic; `ModelSegments` gains about 14% by the best of three. `VariantRecalibrator` on main is
the quadratic resource scan of entry 6, which no profile can shorten. The spread between rounds of
one binary is as large as the gain, so landing it waits on x86-64 numbers from a CI job. The release
build then needs a training step: three builds rather than one, and training inputs it can reach.

## 11. `VariantRecalibrator`'s resident set: each resource kept as what the lookup reads

**Ratio.** On the 40x input (`vrbig4`: 104,000 calls and 140,120 resource records, 25 MB of
text), with #1554's index, macOS: 1.82 s of CPU against GATK's 9.8-12.5 s (0.15-0.19), but
502 MB of peak RSS against a 1.48 GB cgroup peak for GATK (its page cache is the 25 MB of input):
0.34, above the programme's 0.25 bound for memory, the priority.

**Where the memory goes.** A heap snapshot at the plateau: 4.19 million live blocks averaging
73 bytes, about seventeen per record. Every resource is read whole and kept as
`VariantContext`s: contig, ID, alleles and their bases, filters, INFO keys and values, a genotype
with its sample name and allele copies. Clearing only the INFO and the ID, after each read,
brought the peak to 458 MB: the rest of the record is the bulk.

**The optimisation.** Each resource is reduced, right after it is read, to what the lookup reads
of a training record, none of which depends on the variant looking it up: its start and stop, its
reference bases and alternates' display strings (`isAlleleInList`), the class its type asks
(`checkVariationClass(evalVC, trainVC)`), whether it is unfiltered with more than one allele, and
whether it has no genotype or is polymorphic in its samples (`isValidVariant`). The records are
then dropped.

**Why it cannot move a byte.** Every one of those values is a pure function of the training record
alone, computed with the functions the lookup called, and the lookup combines them in the order
it did: `!filtered && alleles > 1 && sameClass && (trust || untyped || polymorphic)` with each
operand already known, and pure operands make short-circuiting invisible. The one message that
names a training record prints the variant's contig, which the index matched, and the record's
start, which is kept. The calls are untouched, and so are the recal file and the tranches made
from them.

**The suites that prove it.** `VariantRecalibrator`'s array; the index test, now comparing each
slim entry to the one built from the record the scan finds; locally, the 40x row's recal file and
tranches identical before and after.

**Result** (the 40x row, recal file and tranches identical, the fixture row identical too; CPU
user + sys, RAM peak RSS; the port on macOS, min and max of three runs; GATK 4.7.0.0 in its arm64
image, one run, its RAM the cgroup `memory.peak`):

| | CPU | RAM | CPU / GATK | RAM / GATK |
|---|---:|---:|---:|---:|
| #1554 without this entry | 1.82 s | 462-502 MiB | 0.19 | 0.40-0.43 |
| with it | 1.92-1.99 s | 420-435 MiB | 0.20 | 0.36-0.37 |
| GATK | 9.77 s | 1,163 MiB | | |

Still above the 0.25 bound for memory: what remains is the calls, which `multi_variant::open`
reads whole for every walker over several VCFs, about 3.6 million live blocks at the plateau.
Streaming them is the scale session's multi-variant work (`scale-fix/multi-variant-stream`).

Since main began keeping only a resource's records at a driving site (`read_feature_vcf_at`), the
reduction applies to those records; the numbers above predate that and were not re-measured.

## 12. The region callers and the joint callers

**Ratio.** On GIAB HG002 chr20 30x, x86-64, 4 threads, before this entry: `HaplotypeCaller` 689 s
wall, 1,591 s CPU and 0.42 GiB against GATK's 5,215 s, 5,295 s and 1.64 GiB; `Mutect2` killed at a
14 GiB limit; `HaplotypeCallerSpark` 9.5 GiB. x86-64 has not been measured since: the table below is
the port before and after on macOS arm64.

**Where the time and memory go.** Outside the PairHMM (entry 4), the time was spread: a full
Smith-Waterman matrix per read, exact rank-sum p-values by enumeration, `isActive`'s sums at each
locus, assembly graphs in many small allocations, reads copied from step to step. `Mutect2` and
`HaplotypeCallerSpark` held a contig's reads, regions and calls; `CombineGVCFs`, `GenotypeGVCFs` and
`ReblockGVCF` their whole input under `-L`. Some options cost out of proportion: `--alleles`,
`--dbsnp` and `--comparison` went through their file at each locus or call,
`--include-non-variant-sites` through every record at each base, and `--dragen-378-concordance-mode`
called `pow` for each cell of its PairHMM.

**The optimisation.** One commit each. The aligner fills a band, and the full matrix when the band
cannot prove its answer. The partially determined PairHMM takes four reads at a time over one row,
from tables. Reads, regions, calls and pileups are held for a window of the walk; feature inputs,
GVCFs and `Mutect2`'s resources are read by position; `--bam-output` is sorted on disk.

**Why it cannot move a byte.** Each commit says why for its own change. The arithmetic keeps the
reference's operations in their order, unfused. What is read by position takes the whole read when
the file is not in order.

**The suites that prove it.** The goldens of the callers and of the joint callers, and tests that
keep the code replaced as their oracle: the partially determined PairHMM bit for bit, the lookup of
the given alleles, the records over each base.

**Result.** Release build, 1 thread unless said, base one run and after the median of three, the
output identical once decompressed. The callers on HG002 chr20:1-3000000 (30x), the joint callers on
three 1000 Genomes samples, chr20:1-10000000. On that window the records of `HaplotypeCaller`, with
and without `--pileup-detection`, and of `Mutect2` are also those of a local run of GATK 4.7.0.0. A
commit's own numbers were taken with fgkl's PairHMM in the build; the table's callers were not.

| | CPU | Peak RSS |
|---|---:|---:|
| `HaplotypeCaller` | 18.4 → 7.3 s | 116 → 117 MiB |
| `HaplotypeCaller -ERC GVCF`, allele-specific annotations | 29.9 → 12.2 s | 123 → 120 MiB |
| `HaplotypeCaller --dbsnp` | 316 → 7.5 s | 8,690 → 120 MiB |
| `HaplotypeCaller --pileup-detection` | 26.2 → 9.7 s | 420 → 141 MiB |
| `HaplotypeCaller --dragen-378-concordance-mode` | 246 → 15.5 s | 470 → 142 MiB |
| `Mutect2` | 24.0 → 9.5 s | 657 → 114 MiB |
| `Mutect2`, resource, panel, F1R2 | 28.9 → 13.2 s | 2,215 → 126 MiB |
| `Mutect2 --pileup-detection` | 31.2 → 11.3 s | 1,003 → 142 MiB |
| `HaplotypeCallerSpark` | 49.2 → 13.4 s | 7,430 → 111 MiB |
| `HaplotypeCallerSpark -ERC GVCF` | 59.9 → 18.1 s | 9,961 → 113 MiB |
| `CombineGVCFs` | 57.0 → 19.2 s | 36,643 → 35 MiB |
| `GenotypeGVCFs`, one GVCF | 14.1 → 2.9 s | 11,224 → 30 MiB |
| `ReblockGVCF` | 14.5 → 3.6 s | 5,459 → 29 MiB |
| `GnarlyGenotyper` | 4.0 → 3.9 s | 1,635 → 134 MiB |
| `VariantEval` | 5.6 → 1.9 s | 3,278 → 27 MiB |
| `BwaMemIndexImageCreator`, chr20 | 14.7 → 12.2 s | 6,057 → 332 MiB |

Over the whole of chr20, 4 threads, one run each, the output also identical: `HaplotypeCaller` 971 →
510 s of CPU, 452 → 396 MiB (126,137 records); its GVCF 1,285 → 631 s, 511 → 389 MiB (10,797,380);
`Mutect2` 1,158 → 578 s, 12,478 → 393 MiB (138,285).

What is left in `HaplotypeCaller`: on this region the Java-order PairHMM (35% of the time), the
allocator (14%, spread; entry 7 says why the system's stays) and assembly (16%, spread); in a dense
region, chr20:28.5-28.7 Mb, the PairHMM is 85% (entry 13). In memory, what is left is the contig's
bases and the allocator's fragmentation. `GenomicsDBImport` is unchanged: half of it is the C zlib
deflate TileDB's bytes need. `GenotypeGVCFs --include-non-variant-sites` spends 45% in the
allocator, a record at a time.

## 13. The PairHMM answers that do not count

**Ratio.** Entry 12's.

**Where the time goes.** The Java-order PairHMM, most of the time of the callers in a region of many
haplotypes. fgkl's kernel (#1734) is several times faster, but it breaks ties that `LoglessPairHMM`
has: alone, over HG002 chr20, it moves one GVCF record and 16 of `Mutect2`'s.

**The optimisation.** With 16 haplotypes or more, fgkl answers every pair in single precision. The
Java order then answers again those within the mismapping cap of their read's best answer, for the
reads the engine keeps: 48% of the pairs, 36% of their cells.

**Why it cannot move a byte.** The engine raises the other answers to a floor, or drops their read.
The comparisons allow for more than fgkl's error, which
[fgkl-and-lorikeet.md](../fgkl-and-lorikeet.md#the-default) bounds.

**The suites that prove it.** `pairhmm_fgkl`'s test compares the normalised answers with the Java
order's, bit for bit. The callers' goldens run the default, but most of their regions have too few
haplotypes for fgkl.

**Result.** HG002 chr20, 4 threads, one run each, macOS arm64, the output identical once decompressed.
The machine was shared, so only the instructions retired are given.

| | Instructions |
|---|---:|
| `HaplotypeCaller` | 8,686 → 6,609 G |
| `HaplotypeCaller -ERC GVCF` | 10,464 → 8,373 G |
| `Mutect2` | 9,691 → 7,592 G |
| `Mutect2`, resource, panel, F1R2 | 11,043 → 8,932 G |

**What was tried and left out.** Two rows of the Java-order sweep at a time, for the same bits: 8%
more cycles, since the arithmetic bounds it and not the wait on a row's deletions. fgkl below 16
haplotypes: 80% of the pairs are computed again, for up to 9% more instructions. For
`GenomicsDBImport`, zlib's match search comparing eight bytes at a time, for the same bytes: 5% fewer
cycles, too little for a deflate of our own.

## Scale A. A reads input read whole for its dictionary (`CheckReferenceCompatibility`, the variant walkers given `-I`, `GenomicsDBImport`, the interpreter tools)

**Ratio.** Measured at scale (the every-tool pass of `tools/speed/scale.json`, NA12878 chr20 30x,
968 MB BAM, linux/arm64 in the pinned container, 6 GiB limit, port at `c/streaming-guard`):
`CheckReferenceCompatibility` peak RSS 0.28 GiB for GATK, the port killed at the 6 GiB limit.

**Where the memory goes.** `runners.rs`'s `reads_dictionary` reads the whole BAM with `fs::read`
and inflates all of it with `decompress_all`, to answer two questions that need its first bytes:
is it block-compressed, and does it start with the BAM magic. The file is then opened again for
its header. Every tool that only wants a reads input's dictionary goes through it.

**The optimisation.** The sniff of `read_walker_startup_with`: `file_start` for the raw start,
`inflated_start` for the inflated start, and `open_unindexed`, which reads the header only (main's
`d1b9e4d0` dropped the whole-file `check` from every reads open).

**Why it cannot move a byte.** The dictionary is the header's `@SQ` records, read by the same
`read_header`. The two questions get the same answers: the start is a prefix of the bytes read
before. A file damaged past its header gives its header's dictionary rather than an empty one, as
GATK's `SamReaderFactory.open`, which reads the header only, does. A file that cannot be read is
refused with the same `cannot_read` message.

**The suites that prove it.** `check-reference-compatibility`, `multi-variant-walker`,
`annotate-vcf-with-bam-depth`, `genomicsdb-import`, `interpreter-tools`, and the covering arrays
of the tools that reach it.

**Result.** `CheckReferenceCompatibility` on the chr20 BAM: peak RSS killed at 6 GiB before,
93 MB after (0.33x GATK's 0.28 GiB), and the table is GATK's byte for byte. CPU was 6.6 s
against GATK's 2 s, measured while `check` still inflated the whole file; with it gone the open
reads the header only, and the CPU is not yet measured again.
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

## Scale G. Every variant walker that traverses with `variants_in_traversal` finds each kept record by a scan

**Ratio.** Measured at scale (the every-tool pass of `tools/speed/scale.json`, gnomAD chr20 sites,
linux/arm64 in the pinned container): `RemoveNearbyIndels` 58 s CPU for the port against GATK's
15 s (3.77x).

**Where the time goes.** `variants_in_traversal` (fifteen tools: `RemoveNearbyIndels`,
`UpdateVCFSequenceDictionary`, `GenotypeGVCFs`, `FilterMutectCalls`, `VariantAnnotator`, ...) and
`VariantsToTable` map each span `traverse` returns back to its record with
`spans.iter().position(|other| ptr::eq(other, span))`: a scan of the whole list per record, so
quadratic. On 5.6 million gnomAD records the old binary had not finished after ten minutes natively.

**The optimisation.** `index_in`: the span's address, in elements past the slice's start, checked
with `ptr::eq` on the element it names.

**Why it cannot move a byte.** `traverse` returns references into `spans`, so the address names the
element the scan found, and the assert proves it on every call. The records kept, their order and
everything downstream are unchanged.

**The suites that prove it.** The covering arrays of `RemoveNearbyIndels` and
`UpdateVCFSequenceDictionary` on linux/amd64, and every suite of the fifteen tools in CI.

**Result.** `RemoveNearbyIndels` on gnomAD chr20 natively: 14.1 s CPU (from more than ten minutes),
against GATK's 15 s in its container, and the inflated output is GATK's byte for byte (md5
8546ba19). Its peak RSS (11.7 GB natively, the whole VCF held) is the variant walkers' and not
this change's.

## Scale K. The locus walkers held every read (`Pileup`, `PileupSpark`, `CallableLoci`, `CollectF1R2Counts`, `ASEReadCounter`, `GetPileupSummaries`)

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

**Where the memory goes.** `read_walker::traverse` collects every read, and
`locus_walker::traverse` every alignment context over them, before the tool looks at one;
`Pileup` and `CallableLoci` also held each contig's whole reference. Natively, on 5 Mb of chr20,
main holds 3 to 27 GB. `ASEReadCounter` and `GetPileupSummaries` also scanned every variant at
every locus, which never finished on the whole contig, and `PileupSpark` ran the locus traversal
over every read once per 10 kb shard.

**The optimisation.** `locus_walker::for_each_streamed`: the reads come from `traverse_iter` and
are cut into segments of 4096 at a strictly increasing start. A read that reaches a segment's cut
is carried into the next one, the contexts at or past the cut wait for it, and those below the
previous cut were already given. `OverlapCursor` and `EmptyLociCursor` are `-L`'s overlap and the
empty loci over the same stream. It holds only without downsampling (`--max-depth-per-sample 0`,
every tool's default); with it, the whole-list path runs as before. The reference is read a
megabase at a time (`BaseWindow`), the sites are indexed by start, with each contig's longest span,
and `CallableLoci`'s writer takes a locus at a time. `PileupSpark` streams over its shards as one
interval list, and still refuses no read or a read longer than a shard through the whole list.
`GetPileupSummaries` inflates a `.vcf.gz` given to `-V`, as `ASEReadCounter` already did (`-L`'s
is #1564), and `CollectF1R2Counts` resolves each read group's sample once, where it compared the
header's twelve 40-character ids for every pileup element (40% of its samples).

**Why it cannot move a byte.** A segment's contexts are the whole traversal's at the same loci:
every read that covers a locus below the cut started before it, so it is in this segment or carried
into it, and the pileup at that locus is built from the same reads in the same order. The window's
bases are the contig query's. Any refusal of the streamed path (a read, a locus, an unsorted input,
a tool's own) drops its output and runs the whole-list path, which refuses exactly as before.

**The suites that prove it.** The locus walker's suites and the six tools' covering arrays, and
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

Every output is main's byte for byte (`CollectF1R2Counts`' archive by its inflated files, which
are also identical on the whole contig before and after the sample lookup). On the whole contig,
against GATK at scale (the GATK column of the first table):

| Tool | RSS | CPU | RSS ratio | CPU ratio |
|---|---:|---:|---:|---:|
| `Pileup` (10 Mb) | 192 MB | 24.2 s | 0.41 | 0.20 |
| `CallableLoci` | 157 MB | 85.0 s | 0.15 | 0.63 |
| `CollectF1R2Counts` | 117 MB | 214.7 s | 0.06 | 0.79 |
| `ASEReadCounter` (hapmap) | 212 MB | 88.0 s | 0.36 | 0.69 |
| `GetPileupSummaries` | 304 MB | 37.4 s | 0.08 | 1.25 |
| `PileupSpark` (10 Mb) | 144 MB | 33.3 s | 0.05 | 0.40 |

The RSS left is the reader's (about 100 MB on this base, a third of that with #1482) and, for
`ASEReadCounter` and `GetPileupSummaries`, the whole variant file decoded. The CPU left is decoding and the pileup itself, the
engine's (W12).
## Scale L. `CompareBaseQualities` held both BAMs

**Ratio.** At scale (`MarkDuplicatesSpark`'s BAM against `ApplyBQSR`'s, chr20 30x, linux/arm64,
6 GiB container): GATK 44 s CPU and 0.40 GiB; the port killed at the limit (14.9x).

**Where the memory goes.** Both files are read whole (`iter_all`) before the first pair is
compared.

**The optimisation.** `compare_base_qualities_of` takes the two files' reads as iterators, and the
runner hands it both `records_all` streams at once.

**Why it cannot move a byte.** The same reads are compared in the same pairs into the same
matrices. The whole-list path read the first file whole, then the second, then compared, so a
refusal there (an open, a read, the comparison's own, `--throw-on-diff`) is the first one of that
order. The streamed run answers only when nothing refused; on any refusal it writes nothing and
runs the whole-list path, which refuses as before.

**The suites that prove it.** `compare-base-qualities` and its covering array. Natively, old against
new, on chr20 data: two identical files, two with different qualities (with and without
`--static-quantized-quals` and `--throw-on-diff`), `--round-down-quantized` alone, a read whose
qualities are one shorter, two reads swapped, files of different lengths, a malformed record in
either file, a missing file: the same exit, message and report.

**Result.** 5 Mb of chr20 against itself: 3.26 GB to 76 MB. The whole chr20 BAM against itself:
104 MB (0.25x GATK), 67 s CPU (1.5x). The CPU is the reader's: `open_unindexed` inflates each whole
file to check it before the stream inflates it again, and two streams side by side spin waiting on
their inflating threads. That is the engine's (W12).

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

## Scale Y. `MarkDuplicatesSpark`'s grouping held a map of per-key lists and a name per read

**Ratio.** Nightly scale run (x86-64, 4 cores, chr20 NA12878): the timer was killed, so there is
no measurement. Natively on macOS arm64, GATK 4.7.0.0 (`local[4]`) takes 188 s wall, 769 s CPU
and 32.4 GB. Main (55871840, after #1642's per-read summaries) takes 10.17 GB.

**Where the memory goes.** At the peak, during the grouping:
- 17.7 M summaries, each holding its name in a `Box<str>`;
- a `HashMap<Key, KeyGroup>` with two `Vec`s for every key;
- a `String` cloned for every non-duplicate name;
- a `HashMap<String, i32>` of those names, kept through the second pass.

**The optimisation.** A compact table instead of maps:
- the names live in one arena per partition;
- the grouping uses three sorted lists: empty-fragment keys, fragments, and pairs. A key's entries
  keep the order they came in, through a stable sort or with the insertion index as the last key;
- the summaries are freed as soon as the pairs are found;
- the non-duplicate names go into a table sorted by FNV-1a hash over a name arena. The second
  pass finds a read's name there by binary search.

**Why it cannot move a byte.** `best()` and the optical finder see a key's entries in the same
order. A name given twice is refused under the name a map filled in that order would find first.

**Result.** macOS arm64, chr20, `RAYON_NUM_THREADS=4`, the nightly arguments: 83.8 s wall /
87.5 s CPU / 10.17 GB to 79.2 s / 86.0 s / 4.95 GB.
- The BAM, BAI, SBI and metrics are identical to main's.
- The records (`samtools view` md5) and metrics are identical to GATK's.
- On a 3 Mb slice, the outputs are identical to main's under `--remove-all-duplicates`,
  `--remove-sequencing-duplicates`, `--duplicate-tagging-policy All`, `OpticalOnly` with
  `--do-not-mark-unmapped-mates`, a queryname-sorted input, `-L`, `--read-name-regex null` and
  `--num-reducers 1`.
- Both rewritten refusals (more than two primaries, a name given twice) give main's stderr.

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

## Scale M. `CompareDuplicatesSpark` held both BAMs, and every read twice more in its groups

**Ratio.** Nightly scale run (x86-64, 4 cores, chr20 NA12878 against `MarkDuplicatesSpark`'s BAM):
GATK 4.2 GB peak RSS and 131 s, the port OOM-killed at 14.6 GB. Natively on macOS arm64: 48.4 GB.

**Where the memory goes.** Both traversals were collected, every read was cloned again into a
`BTreeMap` of groups, and `getDupes` cloned and sorted each group once more. Each read also looked
its contig up by name across the whole dictionary.

**The optimisation.** One 48-byte summary per read: its key and start, the fields
`ReadCoordinateComparator` reads, and an offset into a name arena. A duplicate is also kept whole,
after `removeNonReadGroupAttributes`, as its BAM record in an arena of its own. The summaries are sorted by key, then start,
stably, and the two lists are merged. A group is sorted by `compare_read_coordinate` over skeleton
records rebuilt from its summaries. For `-O/-O2`, the two BAMs are read again, and only the reads of
the differing groups go to the external sort. The contig translation is one table per BAM.

**Why it cannot move a byte.** The same groups, in the same order, are compared with the same
comparator, and a group's reads keep their traversal order. Two duplicates are compared field by
field, decoded back from the arena. That decoding is the round trip GATK's own shuffle puts every
read through (`SAMRecordSparkCodec`), so `getDupes` compares the same records.
The refusals come in the same order: the first traversal, the second, the count, the libraries,
then the read groups at stages 4 and 5, then a key the second BAM lacks.

**Result.** macOS arm64, chr20, `RAYON_NUM_THREADS=4`, `-I2` GATK's own `md.bam`: 72.5 s wall /
75.0 s CPU / 48.7 GB to 31.1 s / 37.4 s / 4.72 GB (GATK 4.7.0.0 natively: 54.0 s / 258.5 s /
28.9 GB). The summary is identical to main's, and its counts are identical to GATK's. With
`-O/-O2`: 78.9 s / 83.5 s / 46.7 GB to 40.8 s / 54.3 s / 4.90 GB, the BAMs, BAIs and SBIs
identical to main's, and the records and headers identical to GATK's. The duplicate arena costs
1.2 GB over an MD5 per duplicate. On a 3 Mb slice, against six of `MarkDuplicatesSpark`'s outputs
under different options, the summaries, the `-O/-O2` files and the refusals are main's.

## Scale Z. The VCF tools that still held their file, and the files beside it

**Ratio.** Nightly scale run (x86-64, chr20 NA12878), peak RSS over GATK's: `CheckTerminatorBlock`
3.9, `ReferenceBlockConcordance` 2.8, `EvaluateInfoFieldConcordance` 2.2, `RenameSampleInVcf` 1.7,
`CountFalsePositives` and `AnnotateVcfWithExpectedAlleleFraction` 1.4, `Concordance` 1.2,
`VariantAnnotator` 1.08.

**Where the memory goes.** Every record of the driving file, decoded, and its decompressed text;
then every record of a dbSNP, resource, comparison, `--discordance` or `--concordance` file,
whatever `-L` says.

**The optimisation.** The driving records are read as the traversal needs them (`driven`), from
where the index puts the first interval. A side file is read forward beside them
(`vcf_stream::Window`): a line before the driving record is passed over without being decoded, and
a record is dropped once the traversal is past it. `CheckTerminatorBlock` reads the last 28 bytes
and `PrintBGZFBlockInformation` one block at a time. Any refusal, any file out of the traversal's
order and any file the stream does not take runs the tool again with its files whole
(`streamed_first`), so a refusal is worded and ordered as before. `ValidateVariants`, whose answer
is its refusal, is the exception: it reads one record further, as GATK's iterator does.

**Why it cannot move a byte.** On sorted files the window holds, at each driving record, what the
scan of the whole file finds (`a_window_holds_what_a_scan_finds`), and a line it passes over is
decoded unless its shape is one the codec takes (`a_malformed_line_passed_over_is_refused`), up to
the 100,000 bases GATK's own cache reads past a query.

A traversal over `-L` goes interval by interval in the dictionary's order, and a file need not have
its contigs in that order. The first version jumped to the first interval by the `.tbi` and read on
from there: a contig that the file has earlier was lost in silence. The index lists the contigs in
the file's order, so it is asked before anything is streamed (`follows`), for the driving file and
for each file beside it.

**The suites that prove it.** The covering arrays of each tool, base against branch; the whole
outputs on chr20 against GATK 4.7.0.0; and two matrices against GATK 4.7.0.0, comparing output,
message and exit code. 166 odd VCFs by 77 command lines (malformed fields, `*`, symbolic alleles,
breakends, duplicate INFO keys, haploid to triploid calls, 300 contigs, 300 samples, non-ASCII
text, CRLF, no records): 7,629 of 12,782 the same before, 9,649 now. Three contigs in seven orders
of records, header, side file and reads by six sets of intervals: 3,213 of 4,316 before, 4,205 now.
None of those the same before is lost. `odd_vcf_records.rs` and `contig_order.rs` keep ten of them.

**Result.** macOS arm64, port before (`a814164c`) and after, chr20 inputs, median of three (one run
of the slow ones before). Other builds shared the machine, so the instructions are the steadier
column, here and in the tables below:

| Tool | CPU s | RSS MB | G instructions |
|---|---|---|---|
| `ReferenceBlockConcordance` | 15.0 → 8.3 | 1491 → 26 | 252 → 120 |
| `EvaluateInfoFieldConcordance` | 3.3 → 1.5 | 3511 → 18 | 50.1 → 21.9 |
| `Concordance` | 5.3 → 3.9 | 4494 → 39 | 72.6 → 55.4 |
| `CountFalsePositives` | 1.5 → 0.7 | 1713 → 17 | 23.2 → 10.5 |
| `AnnotateVcfWithExpectedAlleleFraction` | 3.3 → 2.5 | 2651 → 20 | 45.4 → 35.4 |
| `RenameSampleInVcf` | 3.3 → 1.7 | 1948 → 19 | 47.6 → 25.0 |
| `CheckTerminatorBlock` | 0.1 → 0.0 | 933 → 10 | 0.6 → 0.1 |
| `VariantAnnotator`, 10 Mb of reads | 47.3 → 2.5 | 1137 → 42 | 590 → 43.4 |
| `VariantAnnotator`, dbSNP, 1 Mb | 141 → 0.5 | 3472 → 46 | 613 → 7.5 |
| `CalculateGenotypePosteriors` | 7.8 → 4.7 | 2590 → 25 | 120 → 67.9 |
| `FilterVariantTranches` | 2.9 → 2.6 | 2319 → 27 | 39.4 → 35.9 |
| `SelectVariants`, two tracks, 10 Mb | 16.8 → 0.3 | 1012 → 28 | 244 → 4.1 |
| `SelectVariants`, one interval | 1.2 → 0.1 | 907 → 23 | 17.9 → 1.1 |
| `VariantFiltration`, one interval | 1.1 → 0.1 | 1073 → 35 | 18.1 → 1.0 |
| `ValidateVariants`, GVCF | 13.5 → 6.8 | 9405 → 23 | 248 → 115 |
| `ValidateVariants`, dbSNP, 3 Mb | 181 → 0.1 | 3417 → 23 | 655 → 2.1 |
| `FilterVcf` | 3.2 → 2.4 | 591 → 19 | 46.0 → 35.5 |
| `SplitVcfs` | 3.4 → 3.4 | 79 → 29 | 48.2 → 45.8 |
| `AnnotateVcfWithBamDepth` | 12.3 → 1.7 | 1062 → 40 | 145 → 21.1 |

What is left is the decompression, the split of a line into its fields and the parse of its INFO
and genotypes (htsjdk-rs, `decode_line_with` and `parse_genotypes`).

Java PR: the streaming does not apply, as GATK never held these files. Measured on the way and
drafted: `reference-block-concordance-hash-histograms.md`, `variantannotator-forward-reads.md`,
`annotatevcfwithbamdepth-forward-reads.md`, `calculatemixingfractions-forward-reads.md`.

## Scale AA. Genotypes nobody reads were parsed, and written again

**Ratio.** Under one already. The profile of every VCF walker was led by `parse_genotypes` and the
genotypes' encoding.

**Where the time goes.** GATK's `LazyGenotypesContext` parses a sample column at its first read and
its encoder copies an unread one as text. The port parsed each, and wrote each anew.

**The optimisation.** `Calls` says what a streamed walk does with the genotypes: read them, copy
them as text, or skip them. `VariantFiltration` and `SelectVariants` ask their arguments whether
one looks at a genotype, build an expression's context from the fields it names, and compile each
expression once. `LeftAlignAndTrimVariants` writes a record it does not move as it was read.
`VariantEval` lends a record to its stratifications instead of cloning it for each.

**Why it cannot move a byte.** The text copied is the one the reference copies, `05` and trailing
fields included; where GATK does read the genotypes, the encoder writes them anew. It is also
where the branch was wrong for a time: `FilterMutectCalls` copied genotypes its filters had read,
which only a FORMAT field missing in every sample shows.

**The suites that prove it.** The arrays; the two matrices of Scale Z; 3,090 runs of
`FilterMutectCalls` over 618 calls with one odd field; `variant_filtration_lazy.rs`,
`apply_vqsr_lazy.rs`.

**Result.** The same machine:

| Tool | CPU s | RSS MB | G instructions |
|---|---|---|---|
| `VariantFiltration` | 4.8 → 1.8 | 102 → 42 | 72.2 → 25.9 |
| `SelectVariants` | 2.5 → 1.7 | 21 → 22 | 38.3 → 24.6 |
| `SelectVariants`, one sample of 3 | 2.9 → 2.3 | 21 → 21 | 47.4 → 35.6 |
| `SelectVariants`, `-select` | 7.2 → 1.9 | 22 → 22 | 121 → 27.4 |
| `SelectVariants`, SNPs only | 2.7 → 1.8 | 22 → 22 | 40.7 → 24.5 |
| `SelectVariants`, 1 sample of 600 | 3.8 → 2.9 | 22 → 23 | 65.7 → 51.6 |
| `SelectVariants`, 2 of 600, unused alleles dropped | 3.6 → 2.9 | 23 → 23 | 66.0 → 53.3 |
| `VariantEval` | 14.5 → 7.0 | 32 → 32 | 221 → 111 |
| `VariantsToTable` | 1.3 → 1.1 | 15 → 17 | 22.8 → 17.3 |
| `ApplyVQSR` | 3.2 → 2.0 | 27 → 28 | 48.1 → 26.7 |
| `LeftAlignAndTrimVariants` | 4.3 → 2.2 | 145 → 146 | 69.7 → 32.6 |
| `LeftAlignAndTrimVariants`, multiallelics split | 4.1 → 2.9 | 143 → 144 | 68.0 → 45.0 |
| `VariantRecalibrator` | 4.8 → 4.2 | 203 → 207 | 74.7 → 70.3 |
| `MergeVcfs` | 2.2 → 1.8 | 24 → 24 | 31.9 → 25.5 |
| `SortVcf` | 1.7 → 1.5 | 122 → 123 | 24.5 → 19.7 |
| `SplitVcfs`, 3 samples | 1.9 → 1.5 | 90 → 31 | 26.6 → 20.6 |
| `FixVcfHeader` | 3.4 → 2.9 | 21 → 22 | 49.4 → 44.8 |
| `MakeSitesOnlyVcf` | 1.5 → 1.2 | 19 → 19 | 23.1 → 18.0 |
| `VcfFormatConverter` | 1.7 → 1.4 | 19 → 19 | 24.3 → 19.5 |
| `VcfToIntervalList` | 1.0 → 0.7 | 16 → 16 | 16.6 → 11.8 |
| `UpdateVcfSequenceDictionary` (Picard) | 1.6 → 1.4 | 16 → 18 | 22.8 → 18.0 |
| `UpdateVCFSequenceDictionary` (GATK) | 1.6 → 1.4 | 20 → 21 | 23.7 → 19.9 |
| `RemoveNearbyIndels` | 1.6 → 1.5 | 20 → 21 | 23.8 → 19.9 |

`SortVcf`'s resident set is its 128 MB run buffer.

Java PR: does not apply, GATK defers already. `LeftAlignAndTrimVariants` gives the alleles of a
trimmed record in a `HashMap`'s order and leaves AD and PL behind: `leftalign-keep-allele-order.md`.

## Scale AB. The same value, computed again (`FilterMutectCalls`, `LearnReadOrientationModel`, `ReblockGVCF`)

**Where the time goes.** `FilterMutectCalls` evaluates its clusters' likelihoods, its log-odds
corrections and the strand artifact's E step for every call at every iteration; 29,083 calls have
909 pairs of counts. A digamma below 49 is up to forty-nine divisions, one after the other, and a
learning step asks for six. `LearnReadOrientationModel` computed two beta-binomial log
probabilities for every site at every step, 81 % of the run, and they do not depend on the prior.
`ReblockGVCF` copied every record three times, compared it with every block held back since the last
variant, and sorted those blocks again.

**The optimisation.** What is a pure function of a few counts and the current parameters is kept
for the same counts. The six digammas are taken side by side. A reference record past the end of
the buffered blocks joins them at once, in its place.

**Why it cannot move a byte.** The value kept is the value computed, and it enters the same sums in
the same order. The digamma was compared with the previous one on 24,000,024 values. The buffer is
always in order, so the place found is where the stable sort put the block.

**The suites that prove it.** The arrays (92 rows of `FilterMutectCalls`, 12 of
`LearnReadOrientationModel`, 62 of `ReblockGVCF`), and the whole outputs on chr20.

**Result.**

| Tool | CPU s | RSS MB | G instructions |
|---|---|---|---|
| `FilterMutectCalls` | 9.8 → 5.5 | 251 → 90 | 146 → 95.5 |
| `FilterMutectCalls`, one interval | 2.8 → 1.5 | 158 → 38 | 38.8 → 24.4 |
| `LearnReadOrientationModel` | 1.1 → 0.2 | 21 → 22 | 15.8 → 3.1 |
| `ReblockGVCF` | 24.2 → 12.8 | 30 → 33 | 442 → 214 |

What is left in `FilterMutectCalls` is `learn_beta_binomial`, whose steps depend on one another,
and in `ReblockGVCF` the parse of the line (15 %) and of its genotypes (27 %).

Java PR: drafted, `filtermutectcalls-memoize-likelihoods.md`,
`learn-read-orientation-model-cache-likelihoods.md`, `reblock-block-buffer-skip.md`.

## Scale AC. A pileup at every locus, and a read copied to be written back

**Ratio.** CPU over GATK's on the nightly run: `ClipReads`, `ASEReadCounter`, `LeftAlignIndels` and
`SplitReads` 0.93 to 0.96, the highest of the read tools.

**Where the time goes.** The locus traversal stepped every read at every base and built a pileup at
every covered position, for tools that want a depth, or a pileup at a few sites. Each base looked
its read's group up again. An index query answers with whole blocks, so a run over many small
intervals decoded every read of the chromosome. The read tools cloned each read, decoded all its
tags to find RG, or read the reference file once a read.

**The optimisation.** `DepthOfCoverage` and `CallableLoci` add each read's aligned runs to a window
of counts and build no pileup. The other locus tools keep the reads over the locus, each with a
cursor in its CIGAR, and build a pileup only where the tool asks; `CollectF1R2Counts` counts a
locus in one pass. A read that ends before the wanted interval is stepped over from its fixed
fields. `ClipReads` and `ReadAnonymizer` take the read instead of copying it, `SplitReads` reads the
RG tag alone, and `LeftAlignIndels` slices a megabase of reference read ahead.
`PrintDistantMates` writes through the external sorter, and `CompareBaseQualities` counts the pairs
of qualities once and derives its binned matrix at the end.

**Why it cannot move a byte.** The counts are sums of integers, in any order. The pileups asked for
are compared element by element with the locus iterator's, over every CIGAR operator, two samples,
adaptors, empty loci and intervals.

**The suites that prove it.** The arrays; the whole outputs on chr20; and 7,562 runs, 199 odd BAMs
by 38 command lines (every CIGAR operator first, last and beside another; reads of one and of
2,000 bases; no sequence, no qualities, no read group or an undeclared one; every flag; mates that
overlap, are inverted, unmapped or on another contig; odd tags; 300 samples; no reads): base and
branch give the same output, message and exit code on every one.

**Result.**

| Tool | CPU s | RSS MB | G instructions |
|---|---|---|---|
| `DepthOfCoverage` | 41.5 → 3.6 | 558 → 34 | 828 → 56.0 |
| `CallableLoci` | 8.1 → 2.6 | 107 → 93 | 144 → 38.3 |
| `CollectF1R2Counts` | 23.0 → 10.6 | 44 → 42 | 412 → 176 |
| `GetPileupSummaries` | 16.1 → 8.7 | 123 → 136 | 270 → 81.7 |
| `CollectAllelicCounts` | 14.2 → 5.9 | 129 → 123 | 266 → 77.7 |
| `ASEReadCounter` | 6.6 → 2.3 | 58 → 51 | 128 → 36.4 |
| `Pileup` | 5.6 → 4.6 | 108 → 99 | 123 → 105 |
| `ClipReads` | 3.9 → 3.3 | 37 → 36 | 64.4 → 53.3 |
| `SplitReads` | 5.1 → 3.9 | 104 → 101 | 74.8 → 56.4 |
| `LeftAlignIndels` | 5.8 → 4.4 | 52 → 55 | 69.0 → 53.0 |
| `ReadAnonymizer` | 7.2 → 3.4 | 48 → 42 | 119 → 57.3 |
| `CompareBaseQualities` | 19.5 → 18.3 | 52 → 49 | 287 → 247 |
| `PrintDistantMates` | 1.5 → 1.5 | 130 → 89 | 18.3 → 18.1 |
| `PrintDistantMates`, distance 300 | 28.4 → 30.5 | 18567 → 224 | 438 → 392 |

On the nightly run's own command lines (the whole BAM, four threads), CPU seconds are 39.8 → 29.9
for `LeftAlignIndels` and 28.4 → 26.3 for `UnmarkDuplicates`, the same files byte for byte.
`UnmarkDuplicates` was at 1.31 times GATK's CPU there, so this does not bring it under one. With one
thread it takes 23.5 CPU seconds for as many instructions. Where the rest goes on x86-64 is not
measured. On arm64 the deflate and the read decoded and encoded again to clear one bit are each
about a third of the work, so copying the read's bytes is the next thing to try.

What is left is the BAM's inflate, decode, encode and deflate, and for `Pileup` the text of its
lines. `CollectReadCounts`, `CountReads`, `CountBases`, `FlagStat`, `CompareBaseQualities` and
`CalibrateDragstrModel` decode whole reads to look at a few fields: decoding those alone is the
next step.

Java PR: drafted, one per tool: `depth-of-coverage-read-group-counts.md`,
`callable-loci-per-read.md`, `collect-f1r2-counts-one-pass.md`, `get-pileup-summaries-per-read.md`,
`collect-allelic-counts-per-read.md`, `ase-read-counter-per-read.md`, `pileup-per-read.md`,
`read-anonymizer-primitive-arrays.md`, `add-original-alignment-tags-no-format.md`.

## Scale AD. The reference, asked for a base at a time

**Where the time goes.** The reference walkers asked the reference for one locus at a time, and the
FASTA makers held the genome twice, as bases and as lines. `ComposeSTRTableFile` walked each repeat
unit away one base at a time, 87 % of the run.

**The optimisation.** A walk hands out runs of up to 64 Ki bases (`for_each_run`), and the FASTA
goes to its file as it is made (`fasta_writer.rs`). `FastaAlternateReferenceMaker` keeps the change
of each site, not the records. `ComposeSTRTableFile` compares eight bases at once.

**Why it cannot move a byte.** The runs are the same bases in the same order; a period that cannot
beat the best one ends no search.

**The suites that prove it.** The arrays of the seven tools, and the whole outputs on chr20.

**Result.**

| Tool | CPU s | RSS MB | G instructions |
|---|---|---|---|
| `FastaReferenceMaker` | 4.2 → 0.1 | 139 → 11 | 96.9 → 2.3 |
| `FastaAlternateReferenceMaker` | 6.1 → 0.3 | 240 → 26 | 140 → 4.0 |
| `FastaAlternateReferenceMaker`, dbSNP mask, 0.4 Mb | 3.9 → 3.2 | 3470 → 128 | 54.6 → 47.9 |
| `CountBasesInReference` | 3.8 → 0.1 | 11 → 11 | 90.4 → 0.7 |
| `ShiftFasta` | 0.2 → 0.2 | 137 → 11 | 2.9 → 2.3 |
| `CompareReferences` | 0.2 → 0.2 | 73 → 11 | 3.2 → 1.5 |
| `PreprocessIntervals` | 0.0 → 0.0 | 144 → 24 | 0.7 → 0.6 |
| `ComposeSTRTableFile` | 2.5 → 0.7 | 88 → 88 | 31.8 → 17.9 |

What is left in `ComposeSTRTableFile` is the scan itself and the contig it holds.

Java PR: does not apply to the walkers and makers, which read ahead and write as they go.
`ComposeSTRTableFile`'s comparison is not proposed: the tool runs once for a reference.

## Scale AE. `PathSeqBuildKmers` and `FilterAlignmentArtifacts` held their input

**Where the memory goes.** `PathSeqBuildKmers` held the reference, a mask string for each window
and every k-mer in a list before it built the set. `FilterAlignmentArtifacts` held every read of the
BAM.

**The optimisation.** The FASTA is read line by line twice, once to size the set and once to fill
it, and the Hopscotch table adds in batches and scans its status bytes sixteen at a time. The reads
over a call come from the index.

**Why it cannot move a byte.** The table's layout, which is the output, does not change: a test
builds both and compares them. The reads the index gives are those GATK looks at.

**Result.**

| Tool | CPU s | RSS MB | G instructions |
|---|---|---|---|
| `PathSeqBuildKmers` | 8.1 → 5.6 | 2119 → 640 | 43.8 → 29.6 |
| `FilterAlignmentArtifacts` | 21.7 → 1.1 | 20956 → 1082 | 286 → 17.4 |

`FilterAlignmentArtifacts` still refuses a call that needs realignment, which is not ported; its
numbers are the time to that refusal.

Java PR: `pathseq-kmers-array.md`; the other does not apply.

## Scale AF. The Spark tools held the BAM, or decoded all of every read

**Ratio.** Nightly scale run (x86-64, 4 cores, chr20 NA12878): `ApplyBQSRSpark`, `BQSRPipelineSpark`
and `CollectMultipleMetricsSpark` were killed at the 14 GiB limit, and the metrics tools took up to
1.55 times GATK's wall time.

**Where the time and the memory go.** The pipelines, the sorts and `PathSeqFilterSpark` held every
read. The tools that count or measure decoded names, tags, bases and qualities they never look at.
`MarkDuplicatesSpark`, `SortSamSpark` and `RevertSamSpark` decoded each read only to encode it again.

**The optimisation.**
- Sorts spill to `--tmp-dir`, and what goes through them is the encoded record with a short key.
- A tool names the fields it looks at (`lean_record::Fields`), and a read is decoded to those; its
  bytes are kept, and are what is written where the tool changes nothing else.
- A flag, a duplicate's tags or a reverted read is written in the bytes of the record.
- `PathSeqFilterSpark` compares 64 places of a read with an adapter at once, and its DUST search
  stops where no longer suffix can score above the threshold.

**Why it cannot move a byte.** The fields, the order and the refusals are the ones the whole record
gave: a record a lean decode cannot vouch for is decoded whole. Unit tests compare each edit of the
bytes with the edit of the record. Old against new, 1,463 runs (83 command lines over sound,
unsorted, empty, truncated and damaged BAMs) give the same files, output and messages, with one
exception: `BwaSpark` and `BwaAndMarkDuplicatesPipelineSpark` now refuse an input that is not sorted
by name before they read it, so one that is damaged too gets that message. `CountVariantsSpark` now
takes a `.vcf.gz` block whose checksum is wrong, as `CountVariants` and the reference do.

**Result.** macOS arm64, chr20 (17.7 M reads), same outputs; CPU is user and system. Medians
of three, one run where marked *.

| Tool | CPU before | after | RSS before | after |
|---|---:|---:|---:|---:|
| `CountReadsSpark` | 13.8 s | 7.7 s | 0.03 GiB | 0.03 GiB |
| `CountBasesSpark` | 14.2 s | 8.0 s | 0.03 GiB | 0.03 GiB |
| `FlagStatSpark` | 14.8 s | 8.1 s | 0.03 GiB | 0.03 GiB |
| `MeanQualityByCycleSpark` | 21.8 s | 8.4 s | 0.03 GiB | 0.03 GiB |
| `QualityScoreDistributionSpark` | 25.2 s | 9.5 s | 0.03 GiB | 0.03 GiB |
| `CollectBaseDistributionByCycleSpark` | 19.9 s | 9.1 s | 0.03 GiB | 0.03 GiB |
| `CollectQualityYieldMetricsSpark` | 21.8 s | 8.7 s | 0.03 GiB | 0.03 GiB |
| `CollectInsertSizeMetricsSpark` | 18.1 s | 8.8 s | 0.03 GiB | 0.03 GiB |
| `CollectMultipleMetricsSpark` | 23.7 s | 9.4 s | 19.48 GiB | 0.03 GiB |
| `CalcMetadataSpark` | 22.2 s | 10.0 s | 3.10 GiB | 0.04 GiB |
| `CreateHadoopBamSplittingIndex` | 8.2 s | 5.7 s | 1.05 GiB | 0.01 GiB |
| `BuildBamIndex` | 10.3 s | 5.9 s | 0.92 GiB | 0.02 GiB |
| `CountVariantsSpark` (dbSNP 138) | 0.7 s | 0.6 s | 0.42 GiB | 0.01 GiB |
| `PileupSpark` (1 Mb) | 5.1 s | 0.8 s | 0.10 GiB | 0.10 GiB |
| `CollectAllelicCountsSpark` (10 Mb) | 17.6 s | 9.0 s | 0.79 GiB | 0.04 GiB |
| `ExtractOriginalAlignmentRecordsByNameSpark` | 14.0 s | 8.8 s | 0.04 GiB | 0.04 GiB |
| `PrintReadsSpark` * | 38.0 s | 30.2 s | 0.04 GiB | 0.03 GiB |
| `SortSamSpark` * | 70.5 s | 33.9 s | 2.48 GiB | 0.30 GiB |
| `SortSamSpark` by name * | 92.7 s | 48.8 s | 2.89 GiB | 0.41 GiB |
| `RevertSamSpark` * | 41.3 s | 30.4 s | 0.04 GiB | 0.03 GiB |
| `RevertSamSpark --sanitize` * | 97.0 s | 50.5 s | 23.47 GiB | 0.39 GiB |
| `RevertSamSpark --output-by-readgroup` * | 108.8 s | 43.5 s | 20.51 GiB | 0.46 GiB |
| `MarkDuplicatesSpark` * | 111.2 s | 56.5 s | 4.59 GiB | 0.32 GiB |
| `CompareDuplicatesSpark` * | 47.5 s | 30.3 s | 3.50 GiB | 0.49 GiB |
| `PathSeqFilterSpark` * | 175.5 s | 68.2 s | 31.28 GiB | 0.68 GiB |
| `BwaSpark` (2 M reads) * | 71.3 s | 70.8 s | 6.21 GiB | 5.09 GiB |
| `ApplyBQSRSpark` * | 216.4 s | 176.3 s | 25.64 GiB | 0.32 GiB |
| `BQSRPipelineSpark` * | 370.1 s | 338.4 s | 27.39 GiB | 0.40 GiB |
| `ReadsPipelineSpark` (10 Mb) * | 211.4 s | 202.0 s | 7.10 GiB | 1.76 GiB |

Second round: what still held its reads. chr20:1-16,000,000 (four threads, one run, same outputs),
except the last two, on 1.7 M and 0.3 M reads of it.

| Tool | Instructions before | after | RSS before | after |
|---|---:|---:|---:|---:|
| `RevertSamSpark --output-by-readgroup` to SAM | 80 G | 83 G | 2.77 GiB | 0.19 GiB |
| `RevertSamSpark` to CRAM | 536 G | 537 G | 3.48 GiB | 0.26 GiB |
| `PrintReadsSpark` to CRAM | 401 G | 395 G | 6.84 GiB | 0.17 GiB |
| `PrintReadsSpark --sharded-output` | | | 2.53 GiB | 0.19 GiB |
| `PathSeqFilterSpark` | 304 G | 294 G | 4.36 GiB | 0.85 GiB |
| `PathSeqBwaSpark` | 450 G | 478 G | 4.39 GiB | 1.99 GiB |
| `PathSeqScoreSpark` | 65 G | 59 G | 2.22 GiB | 0.28 GiB |
| `PathSeqPipelineSpark` | 725 G | 761 G | 7.42 GiB | 1.66 GiB |
| `BwaAndMarkDuplicatesPipelineSpark` | 740 G | 763 G | 5.44 GiB | 4.38 GiB |
| `ReadsPipelineSpark --align` | 4,876 G | 4,858 G | 3.26 GiB | 3.27 GiB |

The last one gains nothing at this size: the index and one batch of the aligner are the peak. The
tools that align (`Bwa*`, `PathSeqBwaSpark`, `PathSeqPipelineSpark`, `--align`) were measured in both
rounds over bwa-mem4, which bwa-mem3 has replaced since.

Third round: the disk of `ReadsPipelineSpark`. Its marked reads and its recalibrated ones each lay
inflated in `--tmp-dir`. Reads that come in coordinate order are now marked again as the
recalibration asks for them, and what is written is deflated at level 1. Whole chr20 at 30x, four
threads, one run each:

| `ReadsPipelineSpark` | Wall | CPU | RSS | Scratch at most |
|---|---:|---:|---:|---:|
| up to the caller, first round | 154 s | 265.5 s | 8.94 GiB | 14.76 GB |
| up to the caller, third round | 147 s | 300.0 s | 0.33 GiB | 2.31 GB |
| the whole run | 304 s | 559 s | 0.47 GiB | 2.4 GB |

Most of the memory went in the second round. Reads that are not sorted by coordinate, and those of
`--align`, still go through sort runs that lie inflated: about 7.4 GB for this input, by estimate.

The end of a string tag is found by the `memchr` crate rather than by `CStr`: `CountReadsSpark`
13.4 to 12.3 G instructions and 1.4% fewer cycles (median of 12), and as many instructions less in
every tool that walks the tags.

Tried and not kept: noodles-bgzf's `libdeflate` feature, on the instructions of `PrintReadsSpark`
(60 to 67 G, for a file 9% smaller), `SortSamSpark` (89 to 90 G) and `PrintReads` (71 G both).

`--enable-baq` (off by default) more than doubled `BaseRecalibrator`'s instructions. BAQ now keeps
two rows of its backward matrix, its forward matrix is one allocation, and its loops walk the band as
slices: on chr20:1-16M, 1,159 to 857 G instructions and 20% fewer cycles, the same table. A read
of 66,000 bases with as many cigar operators went from 83 to 40 GB, all of it the forward matrix.

**What is left.** Counting and measuring: BGZF inflate (70% of `CountReadsSpark`, 52% of
`MeanQualityByCycleSpark`) and the walk over each record's tags. Writing a BAM: deflate, about
half of `RevertSamSpark` and of `MarkDuplicatesSpark`'s second pass. `ApplyBQSRSpark`: the
recalibration itself (86%). `PathSeqFilterSpark`: DUST (60%). `BwaSpark`: bwa-mem3, which aligns a
partition as one batch. `--shuffle` (`HaplotypeCallerSpark`, `PileupSpark`, `PrintVariantsSpark`,
`CollectAllelicCountsSpark`) holds what it sorts into shards: their order is known only at the end.

**Java PR.** Branch `perf/dust-search-bound` of the GATK clone holds the last item, on top of
`perf/pathseq-filter-transformers`; not sent. The reads kept as bytes and the search for the end of
a tag are a matter of the port's memory layout and have no Java counterpart. Two failures of GATK
met on the way have a branch each, not sent either: `fix/mark-duplicates-spark-128-libraries`
(`MarkDuplicatesSpark` ends with an exception for 129 to 255 libraries) and
`fix/spark-codec-long-cigar` (and for a read of more than 65,535 cigar operators). The two rows of
BAQ are `perf/baq-two-backward-rows`: half the memory in Java too, but no less CPU time.

## Not targets yet

Superseded by entry 6 for these two, kept for the record. `HaplotypeBasedVariantRecaller` (1.30
steady) and `FlowPairHMMAlignReadsToHaplotypes` (1.05) are
at or near one, and the baseline's own noise says a single tool can move by up to half between two
runs on different runners. Neither is "slow" by a margin that survives that. Their rows take 60 to
90 ms natively, too short for a sampling profiler to attribute, so there is also no profile to
choose an optimisation from. They re-enter this list when a larger input, still covered by a
golden, gives them a run long enough to profile and a ratio that clears the noise.

## Out of scope, as S.2 says

Anything that would reorder a reduction, contract an FMA or swap a `jmath` call for the host's,
however tempting a profile makes it look. Target 1 is admissible precisely because it changes how
the correctly rounded value is found and never which value it is.
