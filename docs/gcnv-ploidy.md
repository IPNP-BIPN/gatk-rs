# DetermineGermlineContigPloidy against the frozen reference

Part of #549 and #806. The target is GATK 4.7.0.0 in `broadinstitute/gatk:4.7.0.0`
**under `tools/python-tools/gcnv_frozen_env.sh`** ([gcnv-reproducible-oracle.md](gcnv-reproducible-oracle.md)),
as for [PostprocessGermlineCNVCalls](gcnv-postprocess.md). The tool runs without Python; why, and
how the result is judged, is in [gcnv-native.md](gcnv-native.md).

## What runs where

| Step | Reference | Port |
| --- | --- | --- |
| `doWork`: validation, intervals, counts summed per contig, the script's arguments | Java | `runners_gcnv.rs` |
| `cohort_determine_ploidy_and_depth.py` / `case_determine_ploidy_and_depth.py`: the model, ADVI, convergence tracker, sampler, caller, writers | gcnvkernel 0.9, pymc 5.10.1, pytensor 2.18 | `gatk_tools::gcnv_ploidy::run_script`, on the argument list the Java composes |

`onStartup`'s import of gcnvkernel is gone with the interpreter: where the reference stops because
Python or the package is missing, the port goes on, as GATK does where they are installed. The
`interpreter-tools` replay lists its three rows as divergences.

## What the numbers are

Six compiled pytensor functions: two initial-point functions, the ADVI step, the log-emission
sampler (a `Scan` over the draws), the caller, and `softplus(rho)` for the writers. The port is the
C pytensor generated for each, op for op, read from the graph dump of
`tools/python-tools/ploidy_trace.sh` and `ploidy_paths.sh` (which also record every call's inputs
and outputs):

* constants as pytensor folded them: Exponential scales kept in float32 (`1/f32(1e-4)` is
  `10000.000252621256`), `log(0.25) - log(0.75)` for the caller's admixing, `1/f32(√2)` in the
  Hellinger distance, `1 - 0.9 = 0.09999999999999998` in Adamax;
* the mean bias's truncated normal for any `--mean-bias-standard-deviation` *sd*: `1/sd` in the
  log density, `-(1/sd)²` in its gradient, and the normalizing constant
  `(0.9189385332046727 + log sd) + log1p(-erfc((1/sd) / f32(√2)) / 2)`, where `√2` is pytensor's
  float32 autocast and `erfc` is glibc's (`glibc_libm::erfc`, 600,000 points identical to the
  image's); checked against gcnvkernel's folded graph for deviations 1 and 0.5, and against a
  standalone pymc model of the same truncated normal for eight more (0.1 to 3);
* `CAReduce` sums in index order from zero; the contig exclusion `dot` with its inner index
  ascending (run e of `ploidy_paths.sh`, 24 contigs, is where an order would show);
* glibc 2.35's SSE2 `exp`, `log`, `log1p`, `expm1` (`glibc_libm`) and its fdlibm `lgamma`
  (positive arguments only, checked bit for bit against the image), pytensor's own `_psi`;
* the RNGs: `RandomState(1984)` hands out three seeds; the step draws its noise from
  `SeedSequence(seed).spawn(1)[0]`, the sampler from `spawn(4)[0]`, both PCG64 with numpy 1.26's
  ziggurat normal (`numpy_random`, `numpy_ziggurat`);
* the numpy driver around them: `engage`'s epochs and its convergence exit, the ELBO convergence
  tracker (`utils/rls.py`: weights `λ^k`, numpy's pairwise sums, a 2×2 inverse), the running mean
  of the log emission, `np.median` of the relative updates, `np.mean` (pairwise) of the caller's
  Hellinger distances;
* case mode: the model's `mu_*`/`std_*` read by pandas' `precise_xstrtod`, `rho = log(exp(std) - 1)`,
  and Adamax on the samples' coordinates only (`inc_subtensor` of `-step`, which is `mu - step`),
  where pytensor writes the step `(lr * m) / ((1 - beta1^t) * (1e-8 + u))` and not
  `(lr / (1 - beta1^t) * m) / (1e-8 + u)`: a last bit apart, which only the trace shows;
* a run on one sample: pytensor folds the sum over the samples away, so the sample's two terms join
  the prior before the emission does;
* Python's `repr` of floats, `write_ndarray_to_tsv`, `json.dump(indent=1)`.

The tracker's `λ^k` is numpy's scalar `pow`, glibc's, which is not correctly rounded; the port is
glibc 2.35's non-FMA `pow` (`glibc_libm::pow`, its table read from the image's `libm`), identical to
numpy on 309,669 image cases. `np.linalg.inv` stays on MKL's LAPACK in the frozen environment; the
port follows reference LAPACK's `dgesv`, which gave MKL's bits on the 43 windows measured. With
both, gcnvkernel's tracker and the port's give the same SNR bits on a synthetic loss sequence
(`gcnv_ploidy`'s unit test). On `ploidy_paths.sh`'s runs the reference stops at 43, 27, 5 and 17
steps (cohort), 50, 21, 17 and 5 (case) and 33, 30 and 14 (case, one sample), and the port at the
same ones, each step's loss, `mu` and `rho` the same bits as the trace's.

## What is refused

What gcnvkernel refuses, with GATK's exit status (3, `PythonScriptExecutorException`) and the port's
own message. The Java checks none of the inference arguments
(`HybridADVIArgumentCollection.validate` says so), so the port has the script's checks:

* `HybridInferenceParameters._assert_params`: every rate, count, threshold and window positive, the
  median error in `]0, 1[`, an initial temperature of 1 or more, as many training epochs as the
  minimum, and no more thermal iterations than the epochs hold (`first + (epochs - 1) * next`): the
  default 5000 is too many for a run shortened by its other arguments. The convergence tracker adds a
  window over 10;
* the inputs: two samples of one name, a sample with no read, a contig without priors, a negative or
  absent prior, fewer than two ploidy states, a priors row longer than the header;
* the model of a case run: no `gcnvkernel_version.json` (another version is only a warning), a vector
  of another length than the contigs.

And taken as gcnvkernel takes them: a contig listed twice in the priors keeps its last row, priors that
do not sum to 1 are scaled, comments are the `@` lines above the header, and a contig's count is a
`uint32`. `--disable-caller` and `--disable-sampler` change nothing, as in gcnvkernel's ploidy task;
`--disable-annealing` keeps the initial temperature.

Not followed: pandas reads a sample named `NA`, `null` or the like as a missing value, on which the
script fails, and the port takes the name as it is; and where the script had written part of its
files before failing, the port leaves none.

## What is proven, and where

* `crates/gatk-cli/tests/gcnv_ploidy_end_to_end.rs` makes the fixture (`make_gcnv_fixture.py`),
  runs the CLI with nothing on `PATH`, and compares:
  * all 38 `ploidy/` files of the `gcnv-frozen` golden, byte for byte (`measure_gcnv.sh`'s command
    line: GATK's defaults but the iteration counts, so the tracker never reaches its window);
  * the 167 files of the `gcnv-ploidy-paths` golden (`ploidy_paths.sh`: a window of 20 so that the
    tracker stops ADVI, a deviation of 0.5 and of 1, case mode on the first run's model, a fixture of
    24 contigs, case mode with one sample on its model, and GATK's defaults throughout);
  * its 48 edges (`make_ploidy_edges.py`), one run on each side of a bound above: 31 refusals and the
    files of 17 runs.
* `crates/gatk-tools/tests/gcnv_ploidy_trace.rs` replays a cohort trace of the reference
  (`GCNV_PLOIDY_TRACE=<ploidy_trace.sh output>/trace`, `<ploidy_paths.sh output>/trace/<run>`)
  call by call: every step's loss, `mu` and `rho`, every draw, every caller update. It is a
  debugging aid and skips without the variable.
* The covering array (`tools/coverage`) runs both sides in the Broad image under the frozen
  environment, case mode and short convergence windows included.

The `gcnv-ploidy-paths` golden was made under amd64 emulation, and its suite compares it with what a
real x86-64 runner computes.

Not shown: other fixtures than these two.
