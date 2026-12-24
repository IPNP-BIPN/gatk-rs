# BWA through bwa-mem3, in place of bwa-mem4

**Decision of 2026-12-14** (Benjamin): gatk-rs aligns with Fulcrum Genomics' bwa-mem3 through its
MIT Rust API, `bwa-mem3-rs` 0.6.3 on crates.io, instead of IPNP-BIPN/bwa-mem4. This is the same
consolidation the GATK lead asked for with fgkl. The JNI parity bwa-mem4 held ([bwa-mem4.md](bwa-mem4.md))
holds unchanged: the chr20 output below is byte-identical.

Moved to bwa-mem3:

- `BwaSpark`, `BwaAndMarkDuplicatesPipelineSpark` and `ReadsPipelineSpark --align`;
- `PathSeqBwaSpark`, `PathSeqPipelineSpark` and `PathSeqFilterSpark --filter-bwa-image`;
- gatk-native's `BwaMemIndex.createAlignments`, the JNI path Java GATK reaches through `LIBBWA_PATH`.

Still on bwa-mem4, at the same pin:

- **The index builder** (`bwa-mem4-index`), for the JNI's `createReferenceIndex` alone: bwa-mem3
  builds no index (`bwa-mem3-rs` leaves that out of scope on purpose). It writes the five files
  `bwa-mem2 index` writes, byte for byte (chr20: `.0123`, `.amb`, `.ann`, `.bwt.2bit.64`, `.pac`).
  The tools are given an image, see below. `BwaMemIndexImageCreator` never used bwa-mem4 and is
  unchanged.
- **`ContigAligner`** (FindBreakpointEvidenceSpark's contig alignment, and the JNI's
  intra-contig case). It needs the Z-dropoff GATK sets (`--z-dropoff`, default 20), and
  `bwa-mem3-rs` has no setter for it (fg-labs/bwa-mem3-rs#112). It also reproduces a GATK quirk the
  safe API cannot express: `setIntraCtgOptions` sets `b = 9` without refilling the scoring
  matrix. **Decided (Benjamin, 2026-12-16):** it stays on the pinned bwa-mem4 crates, which are no
  longer developed, until bwa-mem3-rs can express both; it is not re-baselined.

## Measurements

Apple M-series, 16 cores, macOS; release build; NA12878 chr20 (`g1k-data`), reads collated by name
and turned back into an unaligned BAM with one read group.

| What | Result |
| --- | --- |
| `bwa-mem3-rs` (default `off` target) vs `bwa mem` 0.7.19, 200,000 pairs | 400,666 records, identical on every field `applyAlignment` keeps: flag, contig, position, MAPQ, CIGAR, mate, TLEN, NM, AS, XS, MD, XA, SA |
| `BwaSpark`, whole chr20 (8,575,093 pairs), bwa-mem4 vs bwa-mem3 | Output BAMs **byte-identical** (1,593,619,839 bytes, MD5 `4de0f95770b80d37bf4b913e426561ad`) |
| HaplotypeCaller on those BAMs | Identical calls by construction: the input BAMs are the same bytes |
| `BwaSpark` wall / user / peak RSS | bwa-mem4 851 s / 2,070 s / 65.9 GB; bwa-mem3 **351 s / 831 s** / 63.6 GB |
| Thread independence, 200,000 pairs | 1, 3 and 16 threads give the same BAM (MD5 `60597c79…`), equal to bwa-mem4's; `--single-end-alignment` likewise |
| GATK 4.7.0.0 goldens | `spark_walkers` (BwaSpark, BwaAndMarkDuplicatesPipelineSpark, PathSeq), `sv_evidence` and `sv_partitions` pass |

Reads no longer go through FASTQ and SAM text: bwa-mem3-rs takes the bases and returns packed BAM
records, which `BamRecord::decode` reads directly. The speed-up was not broken down between that and
the aligner itself.

That peak RSS was gatk-rs holding the partition, which it no longer does: the bases and the packed
records go through a file each. What stays in memory is bwa-mem3's own: the index and, for pairs,
what seeding found for every read, which the one insert-size model is inferred from. The numbers are
in [speed/targets.md](speed/targets.md), Scale AF. The rows above also built the index again from the
image's bases, which the port no longer does either.

## How it is called

- **The image.** bwa-mem3 does not read bwa 0.7's `.img`, and refusing it would break GATK's command
  lines (decided with Benjamin on 2026-12-16). The image holds the FM-index bwa-mem3 loads, laid out
  otherwise, so `bwa_index_files` writes it out as the files bwa-mem3-rs 0.6.3 opens
  (`.bwt.2bit.64`, `.amb`, `.ann`, `.pac`; it never opens `.0123`), byte for byte the index
  builder's, into a temporary directory that goes once they are loaded. Nothing is built or sorted.
  A tool loads its image once, when it has a first read to align.
- **The batch is the call**, as the JNI's is. `align_batch` splits it, `kernel_batch_size()` reads
  or pairs at a time, over `RAYON_NUM_THREADS` threads for `seed_extend` and for `pair_emit`, with
  one `MemPeStat::infer_cohort` over every pair in between. Global read numbers (`IdBases`)
  throughout make the answer independent of the thread count.
- **Options.** GATK's tools call three setters on `BwaMemAligner`
  (`setMaxXAHits[Alt]Option`, `setMinSeedLengthOption`, `setOutputScoreThresholdOption`).
  `AlignerOptions` maps them to `MemOpts`. The JNI path maps `mem_opt_t` field by field through
  the setters, so a changed `a` rescales nothing, as in the JNI. Fields with no setter in 0.6.3 are
  refused with an exception when they differ from `mem_opt_init`, never ignored: `zdrop`,
  `max_mem_intv`, `min_chain_weight`, `split_factor`, `split_width`, `max_chain_gap`,
  `mask_level`, `drop_ratio`, `mask_level_redun`, `mapQ_coef_*`, `max_ins`, `max_matesw`, and the
  flags `MEM_F_ALL`, `MEM_F_NOPAIRING`, `MEM_F_NO_RESCUE` and `MEM_F_PRIMARY5`. In GATK only
  FilterAlignmentArtifacts' `RealignmentEngine` sets any of them (`-D`, `-r`, `-a`), and gatk-rs
  realigns there with bwa-mem4 (`ContigAligner::for_unitigs`), as it does the SV pipeline's contigs.
- **No compat target.** fg-labs/bwa-mem3-rs#109 asks for `--compat=bwa-mem`. The measurements
  above show gatk-rs has not needed it so far: the additive `MQ`/`HN` tags are dropped by
  `applyAlignment`'s field list, and no kept field differed. That held against real bwa 0.7.19 on
  200,000 pairs, and against GATK's goldens. The whole-chr20 run compares with bwa-mem4, so it
  cannot show a bwa-mem2-vs-bwa difference.

## C++ in the default binary

`bwa-mem3-sys` compiles bwa-mem3's C++ with `cc`. It is the one C++ dependency of the shipped
binary, and a **named, permanent exception** in the list of the `pure-rust` CI job:

- `bwa-mem3-sys`: C++ by decision (2026-12-14), no plan to remove it.
- `libsais-sys`: from `bwa-mem4-index`. It was due to leave with IPNP-BIPN/bwa-mem4#158, which is
  uncertain now that bwa-mem4 is no longer developed. Otherwise it stays until the index builder
  is replaced.
- `bzip2-sys` and `zstd-sys` leave the graph with this change. They came from bwa-mem4's CLI
  crate, which gatk-rs no longer depends on.

## Known limits

- **x86-64 needs AVX2.** bwa-mem3-sys compiles its non-kernel sources with `-mavx2 -msse4.1`
  by default (upstream's `BASELINE_ARCH`); only the SIMD kernels dispatch at run time. BWA tools
  therefore refuse an x86-64 CPU without AVX2, unlike the rest of the binary, which `release.yml`
  runs under `qemu64`.
- **The compiler.** bwa-mem3-sys's advisory floor is clang 19 / gcc 15. Below it, Debian
  bullseye's gcc 10 fails to parse `bandedSWA_compact16_256.inc`, so `gatk-native.yml` builds with
  clang 19 from apt.llvm.org on bullseye; `release.yml` builds with zig's clang 18.
- A run writes its image out as files before it loads them: 2.3 s of CPU for chr20, and about 1.6
  bytes of temporary space for each base of both strands.
- Each index load prints bwa-mem3's FMI_search banner on stderr, which `-v 0` does not silence.
  The `[PE]` insert-size lines also print, as bwa 0.7's do inside GATK's JNI.

## Upstream

- fg-labs/bwa-mem3-rs#112: **`MemOpts` has no setter for the Z-dropoff (`-d`)**. It is what keeps
  `ContigAligner` on bwa-mem4.
- broadinstitute/gatk: **`setIntraCtgOptions` sets `b` without refilling the scoring matrix**, so
  the contig alignments differ from `bwa mem -x intractg`. Drafted, not filed. It would change
  GATK's SV output, so it is the maintainers' call.
- Not drafted: an index-building API. The bwa-mem4-index bridge covers the need, and upstream has
  ruled it out of scope.

Java PR: not applicable. This changes gatk-rs's dependency, not GATK's behaviour. The one GATK
behaviour found here is the intra-contig matrix above, drafted as an issue.
