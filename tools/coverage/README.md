# Covering arrays

Generates t-wise covering arrays over a tool's arguments, from
`tools/inventory/generated/inventory.json`. See
[docs/what-pairwise-coverage-costs.md](../../docs/what-pairwise-coverage-costs.md) for the measured
sizing of the whole programme and for why the two value policies exist.

```sh
python3 tools/coverage/covering.py --tool HaplotypeCaller --t 2 --verify
python3 tools/coverage/covering.py --tool HaplotypeCaller --t 3 --json hc-t3.json
python3 tools/coverage/covering.py --all --t 2
```

| file | what it does |
|---|---|
| `covering.py` | IPOG generation, exhaustive verification, per-tool and whole-inventory reports |
| `domains.py` | turns an argument's declared schema into its value domain, or excludes it with a reason |

The bundled Picard tools' arrays live in `arrays/picard/`: Picard's `UpdateVcfSequenceDictionary` and
GATK's `UpdateVCFSequenceDictionary` differ only by case, which one folder cannot hold on a
case-insensitive checkout. `run_array.py` matches the file name exactly in either folder.

## Fixtures

Path-typed arguments (`--INPUT`, `--REFERENCE_SEQUENCE`, ...) have no domain a generator can
invent: the value must be a file that exists and holds content the tool accepts. Supply them with

```sh
python3 tools/coverage/covering.py --tool CollectQualityYieldMetrics --t 2 \
  --fixtures picard-rs/tools/coverage/fixtures.json
```

where the file maps an argument name to the values that repository is willing to pass:

```json
{
  "--INPUT": ["tests/data/small.bam", "tests/data/unmapped.bam"],
  "--OUTPUT": ["/tmp/out.txt"]
}
```

Fixtures belong to the repository that runs the array, not to the inventory: `gatk-rs` cannot know
which BAMs `picard-rs` keeps. Every argument left without one is reported by name, so the gap is
visible rather than silent.

`--INPUT` is one argument name over tools that do not read the same kind of file, so a single
shared list is wrong for some of them: giving `BedToIntervalList` a BAM produces an array whose
every row the reference refuses for the same reason, which measures the fixture and not the tool.
A tool may therefore declare its own values, which **replace** the shared ones for that tool only:

```json
{
  "values": { "--INPUT": ["/work/fixtures/small.bam"] },
  "per_tool": {
    "BedToIntervalList": { "--INPUT": ["/work/fixtures/targets.bed"] }
  }
}
```

The override is per tool rather than per type because a type is not enough either: two tools
taking a `File` can want a BED and an interval list. It replaces the list rather than extending it,
because the reason to declare one is that the shared value is wrong here, not that it is
incomplete.

An **empty** list in `per_tool` says something stronger: this tool must not be given this argument
at all.

```json
{
  "per_tool": {
    "MarkDuplicatesWithMateCigar": { "--ASSUME_SORTED": [] }
  }
}
```

It exists because a row carries every argument the domain holds, and some tools refuse an argument
because of what another argument says. `MarkDuplicatesWithMateCigar` refuses `ASSUME_SORTED`
whenever `ASSUME_SORT_ORDER` is given, and Barclay refuses both together before the tool runs, so
an array holding the pair has every one of its rows rejected for the same reason -- nineteen rows
measuring the argument parser. `FilterSamReads` is the same shape with eight filters and eight
mutually exclusive arguments. The empty list drops the argument from the rows and records why in
the exclusion list, which is the same bargain `exclude` makes for `--help` and `--version`: a
narrower claim, stated rather than implied.

## Tagged inputs

Some tools tell their inputs apart by TAG rather than by argument: `VCFComparator` reads two
`--variant`s and compares the one tagged `expected` with the one tagged `actual`. A tag is written
on the argument name (`--variant:expected file.vcf`), so no value the array assigns can carry it.
A tool lists such arguments under `$tagged`, and each of their values is then a whole set of
tagged inputs, written as `tag:path` words that `run_array.py` expands:

```json
{
  "per_tool": {
    "VCFComparator": {
      "$tagged": ["--variant"],
      "--variant": ["expected:/work/fixtures/a.vcf actual:/work/fixtures/b.vcf"]
    }
  }
}
```

The set is covered as one value, like any other: a pair, the pair reversed, one input alone.

## Whole lists

A repeated argument is one `List` to Barclay, and some tools read that list as a unit rather than
as a sample: `VariantRecalibrator` builds one model over every `--use-annotation` it is given, so
two annotations are a two-dimensional model and not two runs of a one-dimensional one. A tool lists
such arguments under `$lists`, and each of their values is the whole list, its elements separated
by spaces; `run_array.py` writes each element as its own `--name element`:

```json
{
  "per_tool": {
    "VariantRecalibrator": {
      "$lists": ["--use-annotation"],
      "--use-annotation": ["QD MQ FS SOR", "MQ SOR"]
    }
  }
}
```

## Inputs the tool wants writable

The corpus is mounted read-only on both sides, and `AddCommentsToBam` asserts its `--INPUT` is
writable before it reads it. A tool lists such arguments under `$writable`, and each row gets a
private copy of the file in the container's own `/work/tmp`, which is not an output:

```json
{
  "per_tool": {
    "AddCommentsToBam": { "$writable": ["--INPUT"] }
  }
}
```

## An answer printed on stderr

A row's answer is its output files and its stdout; the log on stderr is not compared.
`CheckTerminatorBlock` writes no file and prints the termination's name to stderr, so every
accepted row looked alike. A tool names the lines of stderr that ARE its answer with a regex under
`$stderr_answer`, matched against whole lines; those lines are appended to stdout and nothing else
of the log is compared:

```json
{
  "per_tool": {
    "CheckTerminatorBlock": { "$stderr_answer": "HAS_TERMINATOR_BLOCK|HAS_HEALTHY_LAST_BLOCK|DEFECTIVE" }
  }
}
```

## An environment both sides source

The gCNV tools' bytes depend on the CPU under GATK's own configuration, so both sides of their rows
run under `tools/python-tools/gcnv_frozen_env.sh` (docs/gcnv-reproducible-oracle.md). A tool names
the script under `$environment`; `run_array.py` mounts it, sources it before the command, and points
pytensor at one compile directory beside the corpus, shared by both sides and every row:

```json
{
  "per_tool": {
    "GermlineCNVCaller": { "$environment": "tools/python-tools/gcnv_frozen_env.sh" }
  }
}
```

Their corpus is built once before the rows, like the scorers: `build_gcnv` writes the read counts
with `make_gcnv_fixture.py` and has the reference make a ploidy model and calls (`gcnv/p-*`) and a
denoising model and calls (`gcnv/g-*`) under that script, for any tool whose fixtures name
`/work/fixtures/gcnv/`.

## A refusal that comes after the answer

A refused row is compared on its exit status and its error line, because for most tools a failed
run leaves nothing else worth reading. `AlleleFrequencyQC` is the exception: it writes its metrics,
then runs an R script the image cannot, so every row it accepts ends on a user error. A tool listed
with `"$output_on_failure": true` has the files a failed row left compared with the refusal, and
counted among the distinct outputs, rather than thrown away with it:

```json
{
  "per_tool": {
    "AlleleFrequencyQC": { "$output_on_failure": true }
  }
}
```

## HDF5 outputs

The HDF5 library stamps every object header with the time it was made, so two runs of the
reference over one input already write different bytes, and a digest of the file would differ on
every row. `run_array.py` reads an `.hdf5` output back with `h5py` and compares its tree: every
group, and every dataset's type, shape and values, a string dataset as its text whatever width the
file stores it at. CI installs `python3-h5py` for that; without it the file falls back to a digest.

## One value is not a domain

An argument with a single fixture value is *held* at it: every row carries it, no row varies it,
and no row can notice whether it matters. The generator says so in the exclusion list ("only one
value available"), and the honest reading of that line is that the argument is present rather than
covered. Two values is the minimum for a claim, including for an argument expected to be inert.

`distinct_outputs` in `measured.json` is the other half of the same question. An array whose
accepted rows all produce one answer covers its arguments without testing them, and the fix is
usually the corpus rather than the array: `CountReads` answered 0 or 1 on every accepted row until
its interval fixture spanned more than two reads, so twenty rows observed two outputs.

## The rule this code exists to enforce

A covering array over invented values proves nothing, and fails silently, because the array still
looks covered. So a value is used only when it traces to the inventory (`enum_members`, `min`,
`max`, `default`) or to a declared fixture, and everything else is **excluded by name with a
reason**. The exclusion list is part of the coverage claim: a tool at "t=2 covered" with half its
arguments excluded is covered over half a tool.

## t=3 on the critical path

The best-practices chain (MarkDuplicatesSpark, BaseRecalibrator, ApplyBQSR, HaplotypeCaller,
GenotypeGVCFs, Mutect2, FilterMutectCalls, SelectVariants, VariantFiltration, VariantRecalibrator,
ApplyVQSR) also has a `<Tool>.t3.json`. CI's `argument-coverage-t3` job runs one tool per shard and
writes a fragment (`measure.py --t 3 --fragment`). `argument-coverage-t3-merge` folds the fragments
into `measured.json`'s `t3` section (`measure.py --merge`), which the t=2 job leaves alone.
`docs/VALIDATION.md` then shows both measurements, and its `t` column shows the strongest level measured.
A t=3 array is regenerated whenever its tool's fixtures change:

```sh
python3 tools/coverage/covering.py --tool HaplotypeCaller --t 3 \
  --fixtures tools/coverage/fixtures.json --verify --json tools/coverage/arrays/HaplotypeCaller.t3.json
```

## The reference's own integration tests

Criterion (1) of a bit-identical tool is every applicable input under the pinned clone's
`src/test/resources`. The inputs that apply to a tool, with the arguments that go with them, are
the ones its `*IntegrationTest.java`, or a unit test that runs the tool, hands it, so
`test_resources.py` reads those invocations out of the test sources and replays each on both sides,
compared like an array row (`run_array.py`'s runners and masks):

```sh
pip install tree-sitter==0.26.1 tree-sitter-java==0.23.5     # extract only
tools/coverage/test_resources/record.sh ../gatk-4.7.0.0 gatk-package-4.7.0.0-local.jar /tmp/recording
python3 tools/coverage/test_resources.py record --gatk gatk-src /tmp/recording
python3 tools/coverage/test_resources.py extract --gatk ../gatk-4.7.0.0 \
  --constants ../htsjdk-5.0.0/src/main/java --constants ../picard-3.5.0/src/main/java
python3 tools/coverage/test_resources.py run --gatk ../gatk-4.7.0.0 --port target/release/gatk-rs --tool CountReads
python3 tools/coverage/test_resources.py merge test-resources-shard-*.json
python3 tools/coverage/test_resources.py compare committed.json tools/coverage/test_resources/measured.json shard-*.json
python3 tools/coverage/test_resources.py check     # no oracle: the committed counts are the sources'
```

CI replays on the nightly run, on a dispatch, and on a pull request labelled `full-ci` or
`test-resources` (the replay alone). Its fold job re-derives `measured.json` and fails when a tool
matches fewer invocations than the committed file says, as the covering array's does; every pull
request runs `check`. Only an invocation the reference itself gives no answer to on the runner is
excluded; one the port refuses is replayed and counts as a divergence. A test class that names no
ported tool (a framework test over a test-only walker) is listed under `unattributed`.

A replay is a match when both sides ran and gave the same, or when both refused in the same words
(`refusals`) and the test expects the refusal. Where the reference refuses and its own test expects
an answer, the replay lacks something the test has: it is listed under `refused`, and is no match
whatever the port did. A replay whose set-up fails is measured as nothing and fails the run; a file
git-lfs has not fetched stops it.

| file | what it holds |
|---|---|
| `test_resources/gatk.json` | every invocation, generated from the pinned sources and committed like the inventory; `unextracted` lists each test the evaluator could not read, with why |
| `test_resources/record.txt` | the tests that write what their commands read, or read what they wrote: `record.sh` runs them once in the oracle's image and writes down their commands and inputs; hand-written |
| `test_resources/recorded.json`, `inputs/` | those commands, taken by `extract` in place of what the sources say, and the inputs by the SHA-1 of their content; generated by `record` |
| `test_resources/exclusions.json` | invocations not replayed, each with a written reason; hand-written |
| `test_resources/inapplicable.json` | unextracted tests that make no command a port could be given, each with a written reason; hand-written |
| `test_resources/measured.json` | per tool: matched / refusals / replayed / excluded / unextracted, and the diverging and the refused ids; frozen from CI's `candidate-test-resources` |

Extraction is static: the classes are parsed with tree-sitter and each `@Test` method (inherited
ones and `@DataProvider` rows included) is partially evaluated -- constants through the main and
test trees and their static imports, `ArgumentsBuilder`, `IntegrationTestSpec` and its `%s`
outputs, String arrays, helper methods, loops and branches whose condition is known. A statement it
cannot follow makes what it touches unknown, and a test in which a call that runs the tool was
neither made nor on a path not taken is unextracted, never cut short. The framework
is modelled where its behaviour is fixed: `runCommandLine` appends `--verbosity ERROR` as
`CommandLineProgramTester` does, `createTempFile`/`createTempDir` become files and directories
under `/work/out` created before the run, and the checkout is `user.dir`, mounted read-only at
`/work/fixtures`. Tests in a bucket group (`cloud`, `bucket`) and `enabled = false` ones are listed
as unextracted rather than run. Only tools whose port lives here are replayed; the large files
come from the checkout's LFS, pulled per shard (`lfs-include`).

### Reusing it in picard-rs

Picard's tests have the same shape and need four things changed, all at the top of the file or
in `Interpreter.runner`/`native`: the files are `src/test/java/**/*Test.java` (Picard has almost no
`*IntegrationTest`); the runner is `runPicardCommandLine(args)` or `(programName, args)`, and many
tests call `new SortSam().instanceMain(args)` directly, so `instanceMain` on a tool instance
records `ClassName` as the tool; the tool name comes from the class's
`getCommandLineProgramName()` override, which the evaluator already runs; and the inputs are
relative to `testdata/picard/` rather than `src/test/resources/`, with `getTempOutputFile` as the
temp-file helper and no `--verbosity` injected. The replay side is unchanged apart from
`run_array.IMAGE` (picard-rs's oracle) and the port binary. The bundled Picard tools gatk-rs ports
(`FilterVcf`, `GatherVcfs`, ...) are measured there, not here.
