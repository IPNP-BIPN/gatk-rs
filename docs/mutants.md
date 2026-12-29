# Mutants: where the goldens do not look

The goldens and the covering arrays say the port matches the reference where they look.
[cargo-mutants](https://github.com/sourcefrog/cargo-mutants) says where they do not look: it puts
one bug into the port, runs the tests, and reports each bug no test caught (#1392). It never ships
in the binary, so it puts no byte at risk.

```bash
cargo install --locked cargo-mutants
cargo mutants -p gatk-readfilter -j 4
cargo mutants -p gatk-barclay -j 4
```

`.cargo/mutants.toml` holds the exclusions, each with its reason. A surviving mutant has two
possible fates: a real gap gets a record or a case from the oracle, and a mutant no input can
tell apart from the port gets an exclusion. Nothing else goes in that file.

## Survivors per crate

| crate | mutants | caught | missed | unviable | timeouts | wall time |
|---|---:|---:|---:|---:|---:|---:|
| gatk-readfilter, before | 518 | 438 | **63** | 15 | 2 | 7 min |
| gatk-readfilter, now | 484 | 469 | **0** | 13 | 2 | 5 min |
| gatk-barclay, before | 382 | 226 | **132** | 19 | 5 | 3 min |
| gatk-barclay, now | 367 | 342 | **0** | 18 | 7 | 3 min |
| gatk-readfilter, re-measured at `9d02c826` | 484 | 469 | **0** | 13 | 2 | 3 min |
| gatk-engine, PairHMM and BQSR files, at `9d02c826` | 1,234 | 988 | **85** | 46 | 115 | 2 h 46 min |
| the 28 of those 85 that the new tests target, re-run | 39 | 26 | **13** | 0 | 0 | 4 min |
| the functions of #1836, every changed line | 1,262 | 1,056 | **101** | 88 | 17 | |
| those but NVScoreVariants', and the lines changed since, re-run | 282 | 235 | **23** | 11 | 13 | |
| NVScoreVariants after its header was rewritten | 429 | 408 | **12** | 7 | 2 | |
| those of the 12 that a new test targets, and their neighbours, re-run | 12 | 12 | **0** | 0 | 0 | 6 min |

Measured on cargo-mutants 27.1.0, Homebrew cargo 1.99.1, `-j 4` on a shared 16-core Apple-silicon
machine. A timeout is a mutant that turns a loop infinite (`offset += length` into `*=` from 0):
the test hangs instead of passing, so it counts as caught.

The gatk-engine row covers nine files: `pair_hmm.rs`, `pair_hmm_likelihood_engine.rs`,
`covariates.rs`, `base_recalibration_engine.rs`, `bqsr_transformer.rs`, `recal_datum.rs`,
`recal_utils.rs`, `recalibration_tables.rs` and `qual_quantizer.rs`. Only the engine's own tests on
them ran (`-- --lib --test ...`, eleven test files), on an arm64 machine that four other sessions
were loading with Gradle and emulated x86 builds. The timeouts were measured under that load, and
some of them may be slow tests, not infinite loops. The rest of gatk-engine has not been run.

The other crates have not been run. Their sizes say how: `gatk-corpus` 53 mutants,
`gatk-annotation` 2,259, `gatk-fermilite` 3,236, `gatk-cli` 5,740, `gatk-engine` 15,001,
`gatk-tools` 44,064.

## How the 63 of gatk-readfilter were sorted

**35 were real gaps**, and the oracle now closes each one. `ReadFilterDump` gained 18 records,
three filter instances and, in `CountingFilterDump`, one composition:

- Cigars (18 mutants of `is_valid`, `is_real`, `is_padding`, `starts_or_ends_with_deletion`):
  the corpus had no P at all, no plain internal deletion (`5M1D5M`), no `2S2S6M`, no same indel
  twice with an M or a P between, and no zero-length element. A port that lost the whole
  padding rule passed.
- `MateOnSameContigOrNoMappedMate`, `NonZeroReferenceLengthAlignment`, `SeqIsStored` (4): no
  unmapped mate placed on another contig, no `0M10I`, no read without a sequence.
- `ReadTagValueFilter` (5): no instance used `GREATER` or `LESS_OR_EQUAL`, so deleting either
  parse arm changed nothing. `AmbiguousBaseReadFilter` (1): no limit equal to a read's count.
- Flow filters (5): no asymmetry in the last hmer, no trailing hard clip, no `tp` on either
  bound of `[0, maxHmer]`, no `tp` stored as text.
- `PlatformUnitReadFilter` (1): no read carrying its own PU.
- The counting summary (1): no nested tree whose left child rejects nothing.

The corpus is shared, so the records also reach `ReadCoordinateDump` (1,074 lines to 1,401),
`ReadClipperDump` (3,211 to 4,189), `AssemblyRegionDump` (4,058 to 6,650) and `CovariatesDump`
(2,903 to 3,632). The port agreed with the oracle on every new line the first time, in all six
goldens: these were gaps in the evidence, not bugs. The one test that needed a change was the
covariates one, which read the dump's `empty` marker for a read with no bases as an exception.

**16 were dead code**, removed rather than tested. `with_header::header_declares_read_group` had
no caller. The JEXL filter's read path (`attribute_as_string`, `format_java_float`,
`context_for`, `compile`, `test`) had none either: no runner builds that filter, and the
conformance test calls `test_context` with the context the reference built. That path also held
a known divergence on array tags, recorded in `transfer_read_tags.rs`, now gone with it.

**10 are equivalent** and excluded: `ValidAlignmentStartReadFilter` and
`ValidAlignmentEndReadFilter` cannot answer false on a read the adapter presents (5), "is
padding" answering true takes no branch the others do not (1), and four `is_valid` mutants
differ only on cigars with two indels in a row, which `is_good` rejects before it matters (4).
Four of those are pinned by line, so moving the code brings them back as survivors.

**2 are caught downstream**: `Counting::filtered_count` returning 0 or 1 makes
`gatk-tools/tests/multi_pass.rs` fail. A run scoped to the crate does not build that test, so
they are excluded with that reason.

## How the 132 of gatk-barclay were sorted

**51 were caught by a test in the wrong crate.** `value_classes.rs` exercises nothing but
`gatk_barclay` (`Float.valueOf` and `Long.valueOf`'s grammars against the
`tool-argument-value-classes` golden) and sat in `gatk-cli`, which a run scoped to the crate does
not build. It moved to `gatk-barclay/tests`, unchanged.

**54 were real gaps**, closed with oracle rows in four dumps. The port agreed with the oracle on
every new row the first time, except where it says otherwise below.

- The order values are set in (22, `propagation_order` and the `HashMap` it transcribes): no
  case had two fields failing at once, so a port that set them in any order passed. Now every
  pair of the value model's failing fields is a case, and two more targets sit on a resize
  threshold: eleven names, which with `[arguments]` make twelve and size `toJavaUtilMap()`'s copy
  at thirty-two buckets rather than sixteen, and twelve specs with `CallableLoci`'s
  `{mlmq, max-low-mapq}` pair, which `arrangeOptions` sorts long name first.
- Positional arguments (10): no tool in the crate declared any, and no case gave two positional
  values to one that did not (`,a{b}`). A lone `-` as a positional value or as a tagged value (2).
- A bounded `Long` (1), which `--splitting-index-granularity` is on every Spark tool.
- `Long.valueOf` below zero, at and past `Long.MIN_VALUE`, and forty digits (5); `Float.valueOf`
  on `+Infinity` and on hexadecimal with several digits or a fraction (10).
- Plugin selection (4): the `allowed` rows of `plugin-argument-ownership` are replayed through
  `plugin_is_selected`, and three annotation rows were added, a tool-default group and a group
  named on the command line.

**1 was a divergence.** `is_number` left out `Byte`, so barclay never range-checked
`DepthOfCoverage`'s `--min-base-quality`, and the runner did it itself after parsing, which
reports a missing required argument before an out-of-range quality where the reference reports
the quality. A bounded `byte` is now in the value model, and barclay refuses `-1` with
`allowed range [0.0, 127.0].` as the reference does (bounds as doubles: a `Byte` is not an
`Integer`). Once `Byte` was in, the "only numeric types" guard decided nothing, since only numeric
types can have bounds, and it went too.

**14 are port-side and got unit tests**: `Math.rint`'s half-to-even (7), `hasRecommendedRange`
on one bound (4), `Filesystem::read` (2), `override_value` (1).

**11 were dead code**, removed: `ValueClass::simple_name` and `long_names` had no caller, every
caller dropped the list `set_mode_values` returned, GATK never sets `APPEND_TO_COLLECTIONS`, a
float suffix guard tested for `infinity` on a string that ends in a suffix letter, and the flag's
"does not look like an option" test can never decide, since no boolean spelling starts with a
dash.

**1 is equivalent** and excluded: `java_long` stopping its digit loop at `u64::MAX` rather than
past it refuses the same strings. Pinned by line.

## What it costs, and where it runs

Scoped to its own crate, a mutant of `gatk-readfilter` costs about a second of build and a
second of test after a 15-second baseline. Adding the downstream tests (`gatk-tools`, `gatk-cli`,
debug profile) costs about ten minutes a mutant, so a whole crate cannot be run that way; only
named survivors are checked downstream, by hand.

Decision for now: not in CI on every push. It runs by hand for a crate whose code or corpus
changes, and for a validation report (#87). `gatk-barclay` costs three minutes scoped to itself,
and only `gatk-cli` depends on it, so a named survivor can be checked downstream in seconds
(`cargo test -p gatk-cli --test plugin_ownership ...`). The next candidate is `gatk-corpus`, then `gatk-engine` split with `--shard k/n` across a scheduled
job, once a first shard says what its tests cost.

## How the 85 of PairHMM and BQSR were sorted

PairHMM held: `pair_hmm.rs` and `pair_hmm_likelihood_engine.rs` gave 304 caught and **2** missed,
both in `fast_round`'s negative branch, which PairHMM never takes. The flow likelihood engine and
HaplotypeBasedVariantRecaller do take it, and `pair_hmm_port.rs` now pins it with
`MathUtils.fastRound`'s own definition. No mutant here is x86-only: the AVX kernels' bodies are the
generic `lanes` and `sweep`, which the portable eight-lane kernel also runs on arm64.

**15 were real gaps, now closed** by tests whose expected values are GATK 4.7.0.0's:

- `calculateKnownSites` (7): no site ended on the read's soft start, started on its soft end,
  started inside a deletion or lay just past the read. `tools/mutants/KnownSitesProbe.java` calls
  the private method by reflection in the pinned oracle; its twelve answers are the test's rows.
- `calculateIsSNPOrIndel` (1): the corpus's reference repeats `ACGT`, so an `N` that moved the
  reference cursor four bases the wrong way read the same letters.
- `updatePlatformForRead` (2): the corpus's one read group has a platform, so the refusal never ran.
- `excludeReadFromBAQ` (3, one of them in `process_read`): the BAQ run held no duplicate or
  vendor-failed read.
- `fastRound` (2), above.

**2 are equivalent** and excluded in `.cargo/mutants.toml`: `cycle_key` multiplies by factors that
are always 1 or -1.

**1 is caught downstream, checked by hand**: `output_recalibration_report` returning nothing fails
gatk-tools' BaseRecalibrator tests. cargo-mutants 27.1.0's `--test-package` still ran only the
mutated package's tests, so the downstream check cannot be automated with it yet.

**9 are real gaps that need an oracle row**, which needs an x86 golden from CI:

- `--use-original-qualities` (9: `read_original_qualities` and `clear_tag` in `bqsr_transformer.rs`).
  Neither gatk-engine's tests nor gatk-tools' ApplyBQSR, BaseRecalibrator and record-transform tests
  catch them (checked by hand): no case recalibrates a read carrying an `OQ` tag with the option
  set. The next ApplyBQSR dump row.

**58 are not sorted yet**, listed here so they are not mistaken for sorted:

- `base_recalibration_engine.rs` (11): a BAQ window ending exactly at the contig's end (2), a known
  site starting past the read's length (2), `transform`'s default base qualities (5),
  `is_finalized` (2).
- `increment_datum`'s three- and four-key arms (2). They are fast paths to the same leaf as `get`,
  except that `get` does not test the last key against its dimension. They are equivalent on every
  key the engine builds, but that has not been proven, so they are not excluded.
- `recal_utils.rs` (15 more): the report tables' row counters and covariate arms. They are most
  likely caught downstream like `output_recalibration_report`, but that has not been checked.
- `qual_quantizer.rs` (9): `qual_to_prob_log10`, whose callers are in gatk-tools'
  HaplotypeCaller (8), and one merge step (1).
- `recal_datum.rs` (6), `recalibration_tables.rs` (9), and `java_class`, `index_by_class` and the
  static quantized mapping in `bqsr_transformer.rs` and `covariates.rs` (6).

These tests check GATK's behaviour as it stands: no GATK bug was found, so there is no Java fix
to send upstream. The known-site cases would also strengthen GATK's own `BaseRecalibrationEngine`
tests, which have none at these edges. That is a candidate Java test PR, not prepared here.

## How the 101 of the remaining functions were sorted

#1836 ports what gatk-rs still refused of FlowPairHMMAlignReadsToHaplotypes, FlowFeatureMapper,
PDPairHMM, GenomicsDBImport, NVScoreVariants, PathSeqBuildKmers and JEXL. Its changed lines were
mutated with the unit tests of gatk-engine, gatk-tools and gatk-cli and the end-to-end test of each
function.

**The port was wrong in three places**, found while looking for a test that kills a survivor:

- NVScoreVariants went on over a blank line among the records, where GATK's Python ends.
- Its header reader kept lines htslib drops, and two lines of one key and one `ID` where htslib keeps
  the first. It is now written after `bcf_hdr_parse`, and header cases of the fixture hold each rule.
- GenomicsDBImport kept an integer outside BCF's range, which makes the library leave the field out.

**The other gaps have a run of GATK or a unit test now**: PDPairHMM's AVX-512 arm and its subnormal
results, samples without reads, a stored deflate block, contigs merged into partitions but one, a
query over an array of three ranks, JEXL's methods of a genotype.

**21 survive outside NVScoreVariants**, and no output tells them from the port:

- `|` to `^` between bits that do not overlap (4): igzip's bit reader, a BGZF virtual offset, and two
  numbers of `genomicsdb.rs`.
- A bound moved by one where both sides give the same (6): PDPairHMM's first refused batch, the
  subnormal test of `log10` and that of the PairHMM answers, the loop that fills a buffer, the search
  for a damaged BGZF block, and the capacity of a multi-dimensional field.
- The mask of a virtual offset in that search (2): it may look at more blocks, and the first damaged
  one is still the first.
- The guard that chooses between two errors of a run that stops either way (2), in
  `pair_hmm_likelihood_engine.rs`.
- The end of file that `ReferenceSequences::read_indexed` reports (2): `whole_sequence` stops there.
- The kernel chosen by the CPU's features (1): the kernels give the same bits.
- How many compressed tiles wait at once under `--consolidate` (2): memory and speed alone.
- The size past which the port refuses a `.gzi` (2), its own limit and not GATK's.

**5 survive in NVScoreVariants**, all `|` to `^` between bits that do not overlap: a BCF value's size
and type (2), a record's allele and INFO counts, its FORMAT and sample counts, and a genotype's allele
and phase bit. Of the 7 others, 2 were in a line that changed nothing, which is gone, and 5 are caught by
`a_header_line_is_read_and_printed_as_htslib_does`, whose answers are those of pysam in GATK's image.

They stay in the count: `.cargo/mutants.toml` has no new exclusion.
