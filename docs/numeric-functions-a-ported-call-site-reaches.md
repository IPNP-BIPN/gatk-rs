# Which numeric functions a ported call site reaches, and what each one is worth

htsjdk-rs decision 0023 replaced "the jmath corpus reaches 100%" — unreachable by construction,
because its columns are `java.lang.Math` and the remaining divergent functions can only be made
exact by transcribing GPL2 source — with a rule:

> every function a ported call site reaches is exact, and every one that cannot be is named at the
> call site.

The rule was written down and the list was not. This is the list, produced by walking the call
sites rather than the library: what a ported path actually reaches, and what is known about each.

## Reached through `jmath`

| function | call sites | status |
|---|---|---|
| `math::log`, `math::log10` | many | **exact** against x86-64 `Math.log`/`log10`, which are correctly rounded (decision 0006; 0 of 400,000 oracle vectors differ). `java_math_log` and `java_math_log10` are these functions |
| `math::sqrt` | 2 | **exact**. IEEE 754 mandates the rounding, so every implementation already agrees |
| `math::round`, `fast_math::round` | 4 | **exact**, oracle-backed |
| `strict_math::exp`, `strict_math::log`, `strict_math::pow`, `natural_log_utils::strict_math_log10` | `StrictMath.*` call sites only | **exact**, fdlibm |
| `gamma::*` | 1 | **exact**, oracle-backed (`gamma-erf-normal`) |
| `normal::*` | 1 | **exact**, oracle-backed |
| `percentile::*` | 1 | **exact**, oracle-backed |
| `saddle_point::hypergeometric_log_probability` | 1 | **exact**, oracle-backed |

## `Math.exp` and `Math.pow`: correctly rounded, x86-64 Java's (2026-12-08)

Every call site whose reference is `Math.exp`, `Math.log`, `Math.log10` or `Math.pow` goes through
`natural_log_utils::java_math_exp`, `java_math_log`, `java_math_log10` or
`math_utils::java_math_pow` (or `jmath::math::log`/`log10`, the same functions), on every target and
with no `cfg`. They are correctly rounded (`gatk_engine::correctly_rounded`), which is x86-64
HotSpot's `Math.log` and `log10` exactly and its `dexp` and `dpow` stubs except on 949 and 138 of
400,000 oracle vectors. The decision, the measurements and what moved are in
[math-is-x86-64-hotspot-by-correct-rounding.md](math-is-x86-64-hotspot-by-correct-rounding.md); it
supersedes the per-target choice this section used to describe (fdlibm on aarch64, the host libm on
x86-64) and the host `powf` that `pow10` used to be.

## Reached through the host libm, bypassing `jmath`

These are the ones the rule exists for. Each is a place where a ported output depends on whatever
libm the machine ships.

| call site | function | status |
|---|---|---|
| `natural_log_utils::log1mexp`, `pair_hmm::match_to_match_prob`, `somatic_clustering_model`, `calibrate_dragstr_model::log1mexp` | `ln_1p`, `exp_m1` | **not exact**. Java's `Math.log1p` and `Math.expm1` are `StrictMath`'s, fdlibm, which the pinned jmath (1e712839) does not carry; `sv_breakpoints` has its own `strict_log1p` |
| integer powers of two (`pair_hmm`, `sv_contig_alignments`, `gatk-barclay`) | `powi` | **exact**: a power of two is exact however it is computed |

### Measurements before the change (2026-08-19 to 2026-11-23)

The sections below chose between fdlibm and the host libm per call site, against x86-64 goldens.
They are kept as the record of why `Math.exp` needed a better answer than either: on each of them
the correctly rounded `exp` matches the x86-64 oracle on every row the host libm matched.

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

**The gap is `log1p` and `expm1`, and the `exp`/`pow` residual, not "the corpus".** Every one is
named above, so a future byte claim over any of them knows what it is standing on.

**`BinomialDistribution` and SVD, the other two names in H.5, are not reached by anything ported.**
Both are Mutect2-family — read orientation, panel of normals, the somatic filters — which is
Milestone G3. Porting them now would be work ahead of its consumer, and the honest entry for them
is "waits for G3" rather than "remaining".
