# Which numeric functions a ported call site reaches, and what each one is worth

htsjdk-rs decision 0023 replaced "the jmath corpus reaches 100%" — unreachable by construction,
because its columns are `java.lang.Math` and the remaining divergent functions can only be made
exact by transcribing GPL2 source — with a rule:

> every function a ported call site reaches is exact, and every one that cannot be is named at the
> call site.

The rule was written down and the list was not. This is the list, produced by walking the call
sites rather than the library: what a ported path actually reaches, and what is known about each.

## The rule since 2026-11-30: `Math.*` is fdlibm on every target

The project's decision (htsjdk-rs decision 0052): every Java `Math.log`, `log10`, `exp`, `pow`,
`log1p` and `expm1` a ported call site reaches is computed with fdlibm, i.e. `StrictMath`, on
every target, with no `cfg`. On aarch64 Java 17 these six `Math` functions are `StrictMath` bit for
bit (0 of 1,000,000 random inputs per function, and every jmath corpus point); on x86-64 HotSpot's
`log`/`log10` (correctly rounded) and `exp`/`pow` (`dexp`/`dpow`) are not. So the port's output is
hardware-independent and equal to arm64 GATK's, and may differ from x86-64 GATK's in the last
digits. Goldens frozen from x86-64 Java that move because of it compare against an arm64 Java
reference kept beside them (`tests/data/*.aarch64.*`), and the x86-64 golden stays unchanged.

| Java | port | notes |
|---|---|---|
| `Math.log`, `Math.log10` | `natural_log_utils::java_math_log`, `java_math_log10` = `jmath::strict_math::log`, `log10` | fdlibm. The htsjdk-rs pin `e8001d7` carries decision 0052 (htsjdk-rs #331), so `jmath::math::log` and `log10` are these same functions; before it they were correctly rounded |
| `Math.log10` in the k-best scores and the PairHMM | `natural_log_utils::strict_math_log10` = `jmath::strict_math::log10` | fdlibm `e_log10.c`; gatk-rs's own transcription of it, the same operations in the same order, gave way to jmath's when the pin carried it |
| `Math.exp` | `natural_log_utils::java_math_exp` = `jmath::strict_math::exp` | every former host-`exp` site (beta-binomial, `log10OneMinusPow10`, the FilterMutectCalls posteriors and clustering EM, LROM's E-step) goes through it or through `NaturalLogUtils`, which uses the same function |
| `Math.pow` | `math_utils::java_math_pow` = `jmath::strict_math::pow`, and `pow10` | every `powi` that stood for a `Math.pow` (AlleleFrequencyQC, SeriesStats, CallCopyRatioSegments, FamilyLikelihoods, MannWhitneyU, VariantEval) goes through it too |
| `Math.log1p`, `Math.expm1` | `jmath::math::log1p`, `expm1` | fdlibm on every JVM already (decision 0051) |
| `Math.sqrt` | `f64::sqrt` | correctly rounded by IEEE 754 |

Host transcendentals that remain in `crates/*/src`, none of them a `Math` call: `2f64.powi(1020)`
(`LoglessPairHMM.INITIAL_CONDITION`, a power of two, exact; fdlibm's `pow(2, k)` is the same double
for every `k` in -1023..=1023), `2f64.powi(971)` (`Math.ulp(Double.MAX_VALUE)`), gatk-barclay's
hex-float parse, a unit test in `allele_pseudo_depth.rs`, and `glibc_libm` / NVScoreVariants,
whose references are Python, not Java.

The measurements below were made under the earlier rule, against x86-64 goldens, and are kept as
the record of why the host libm was chosen then. They no longer decide anything.

### The activity profile's `exp`, measured (2026-08-19)

The row said the choice was worth revisiting once the call site had a byte claim. It has one:
`MathUtils.normalDistribution` is the only `exp` a band-pass profile reaches, and the
`activityprofile` suite pins **twenty kernels, 266 values, as raw bits** against the oracle.

So the question is answerable rather than arguable, and the answer is that the current choice is
correct:

| what the kernel is built with | values matching the oracle bit-for-bit |
|---|---|
| the host `exp` (what the port calls) | **266 of 266** |
| `jmath::strict_math::exp` | 256 of 266 — ten wrong, by one ulp, in two of the twenty kernels |

The Java is `Math.exp`, not `StrictMath.exp` (`MathUtils.normalDistribution`, line 949), which is
why the exact-against-`StrictMath` function is the *worse* choice here: it is faithful to a
different reference. `Math.exp` is the HotSpot intrinsic, decision 0014 withdrew its transcription,
and on this call site's inputs the host libm happens to agree with it everywhere.

This is the same shape as the three `powf` rows, and it makes the shape a rule rather than a
coincidence: **where the reference is `Math.*`, a bounded `StrictMath.*` port is not an improvement
unless it is measured to be one.** All three measurements so far went the other way.

The claim is not that the host `exp` equals `Math.exp` everywhere -- it does not, 99.9711% is the
rate. It is that on the points this call site reaches it does, and the suite is what holds that: a
future swap moves kernel bits and turns the suite red, which is the guard this row wanted.

### The read orientation model's `exp`, measured (2026-10-01)

`LearnReadOrientationModelEngine.computeResponsibilities` normalises twelve log posteriors with
`NaturalLogUtils.normalizeFromLogToLinearSpace`, so every E-step of every context goes through
`Math.exp` once per non-impossible state and once more per term of the log-sum. Its covering array
pins whole prior tables as text.

| what the E-step is built with | covering-array rows matching the oracle |
|---|---|
| `jmath::strict_math::exp` (what `NaturalLogUtils` calls) | 6 of 8 (two rows, one prior each, one ulp out) |
| the host `exp` | **8 of 8**, and 12 of 12 on the widened array |

The reference was then run on the two failing rows with `-XX:+UnlockDiagnosticVMOptions
-XX:-UseLibmIntrinsic`, which sends `Math.exp` to the shared runtime rather than the intrinsic: its
priors equal the fdlibm build's byte for byte. So nothing else in the EM differs, and the choice
between the two stand-ins is the whole question. As for the activity profile, the host `exp` is
the closer one on the points this call site reaches. Every other caller of
`normalize_from_log_to_linear_space` keeps fdlibm, because none of them has been measured.

### FilterMutectCalls' `exp`, measured (2026-11-19)

FilterMutectCalls learns two passes of state (the strand artifact EM, `SomaticClusteringModel`) and
prints the learned priors in its filtering stats to the last digit, so an ulp in pass 0 is still
visible at the end. A harness in the filters' package (reflection on `Mutect2FilteringEngine`, every
filter's answer and every learned value as raw bits, per pass) was compared against a traced port
on `mutect.vcf`, at contamination 0.1 with the orientation priors, and at 0.0 without them:

| what the port is built with | trace lines matching the oracle bit-for-bit (0.1 + priors / 0.0) |
|---|---|
| fdlibm in `posterior_probability_of_error` and in the clustering EM (and the strand fix below not yet in) | not counted, from pass 0 on / 10 of 314 differ |
| host `exp` in `posterior_probability_of_error`, fdlibm in the EM, strand fix in | 66 of 350 differ / 0 of 314: pass 0's answers all match, the EM's clusters and weights still differ from pass 0's learning on |
| host `exp` in both | **350 of 350 / 314 of 314** |

(The 0.0 column also needed a separate fix that is not a stand-in: the port computed the strand
filter's accumulated E-steps with the initial prior and shape instead of the learned ones.) With
both, the FilterMutectCalls t=2 covering array goes from 24/25 to 25/25: row 16's `Ln prior of SNV`
was the one row that printed the drift. As before, this is a claim about the points these call
sites reach, not that the host `exp` equals `Math.exp`.

## What this changes

**The gap is a closed list, and every entry is named at its site.** Every ported call site that
reaches `Math.exp` or `Math.pow` goes through `java_math_exp` or `java_math_pow`, one of the two
host `exp` sites above, or one of the four `StrictMath` stand-ins, and each says which and why.
Everything else is exact: `log`, `log10`, `log1p`, `expm1` and `sqrt` on every host, the `powi`
sites by measurement, the commons-math and saddle-point ports by their oracle suites.

The list holds for the tree it was walked on (`main` at `b0e4552e` plus #1499). A later change
that adds a `.ln()` or `.powf()` is caught by `tools/audit/arithmetic.py`, but one that adds a
`strict_math::exp` for a `Math.exp` is not: grep `strict_math::` when reviewing.

**`BinomialDistribution` and SVD, the other two names H.5 used to carry, are ports rather than
libm calls.** SVD is commons-math3 3.5's `SingularValueDecomposition`
(`gatk-engine/src/singular_value_decomposition.rs`, reached through `KernelSegmenter`) and the
binomial is `jmath::binomial`; whatever they reach of `Math` is in the tables above.
