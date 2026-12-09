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
  and Adamax on the samples' coordinates only (`inc_subtensor` of `-step`, which is `mu - step`);
* Python's `repr` of floats, `write_ndarray_to_tsv`, `json.dump(indent=1)`.

The tracker's `λ^k` is numpy's scalar `pow`, glibc's, which is not correctly rounded; the port is
glibc 2.35's non-FMA `pow` (`glibc_libm::pow`, its table read from the image's `libm`), identical to
numpy on 309,669 image cases. `np.linalg.inv` stays on MKL's LAPACK in the frozen environment; the
port follows reference LAPACK's `dgesv`, which gave MKL's bits on the 43 windows measured. With
both, gcnvkernel's tracker and the port's give the same SNR bits on a synthetic loss sequence
(`gcnv_ploidy`'s unit test). On `ploidy_paths.sh`'s runs the reference stops at 43, 27, 5 and 17
steps (cohort) and 50, 21, 17 and 5 (case), and the golden below checks that the port's files,
which depend on every step, are the same.

## Out of the library's reach

No argument is refused that the reference accepts; whether every one gives the reference's bytes
waits for the covering array to pass on CI. `--disable-caller` and `--disable-sampler` are accepted
and, as in gcnvkernel's ploidy task, change nothing; `--disable-annealing` keeps the initial
temperature.

## What is proven, and where

* `crates/gatk-cli/tests/gcnv_ploidy_end_to_end.rs` makes the fixture (`make_gcnv_fixture.py`),
  runs the CLI with nothing on `PATH`, and compares:
  * all 38 `ploidy/` files of the `gcnv-frozen` golden, byte for byte (`measure_gcnv.sh`'s command
    line: GATK's defaults but the iteration counts, so the tracker never reaches its window);
  * the 162 files of `gcnv_ploidy_paths.txt` (`ploidy_paths.sh`: a window of 20 so that the tracker
    stops ADVI, a deviation of 0.5 and of 1, case mode on the first run's model, a fixture of 24
    contigs, and GATK's defaults throughout, where the window of 5000 decides).
* `crates/gatk-tools/tests/gcnv_ploidy_trace.rs` replays a cohort trace of the reference
  (`GCNV_PLOIDY_TRACE=<ploidy_trace.sh or ploidy_paths.sh output>/trace`) call by call: every
  step's loss, `mu` and `rho`, every draw, every caller update. It is a debugging aid and skips
  without the variable.
* The covering array (`tools/coverage`) runs both sides in the Broad image under the frozen
  environment, case mode and short convergence windows included.

`gcnv_ploidy_paths.txt` was made under amd64 emulation, like the first `gcnv-frozen` measurement;
the frozen environment gave the same bytes there and on two x86-64 CPU families
([gcnv-reproducible-oracle.md](gcnv-reproducible-oracle.md)), and its runs are to join the
`gcnv-frozen` suite so that CI confirms them.

Not shown: more than three contigs (where the `dot`'s order starts to matter), other fixtures, or
GATK's default iteration counts.
