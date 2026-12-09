# gCNV without Python: design

Part of #806 (X.5) and of the pure-Rust track of decision 0056. Reference: GATK 4.7.0.0 in
`broadinstitute/gatk:4.7.0.0` under `tools/python-tools/gcnv_frozen_env.sh`
([gcnv-reproducible-oracle.md](gcnv-reproducible-oracle.md)).

The three gCNV tools run their arithmetic in gcnvkernel 0.9 (pymc 5.10.1, pytensor 2.18.3, numpy
1.26.2). Before this work the CLI wrote GATK's five scripts from `crates/gatk-cli/src/python/` to
the temporary directory and ran them with `python` (#1466); the ploidy PR removes two of them. This note says how the three tools stop doing that:
what the model is, how inference runs, which numbers have to be reproduced and how, and how the
result is judged. It replaces the earlier choice to run the scripts "as GATK does", which was made
before decision 0056 and before any tool had a native path the CLI could call.

## Where each tool stands

| Tool | Compiled functions (nodes) | Native today | What is left |
| --- | --- | --- | --- |
| `DetermineGermlineContigPloidy` | 11 (326) | `gatk_tools::gcnv_ploidy::run_script`, called by the CLI, no Python; cohort and case mode, the convergence tracker, any `--mean-bias-standard-deviation` | CI's first run of the port against the goldens (see "The ploidy PR") |
| `GermlineCNVCaller` | 24 (1124) | nothing | everything: the denoising model, its sampler, the HHMM caller, the writers |
| `PostprocessGermlineCNVCalls` | 11 (390) | `gatk_tools::gcnv_segments`, byte-identical on the golden; not called by the CLI | the CLI switch |

One pull request per tool, in the order of the table. The ploidy PR comes first because its
library is nearly whole and because it builds the driver (ADVI epochs, convergence, sampling,
calling) that the caller reuses. Postprocess is a wiring change and can go at any time. The caller
is several pull requests: it is about two thirds of the compiled graph and has no native code yet.

## The models

**Contig ploidy** (`models/model_ploidy.py`). For sample *s*, contig *j*, ploidy state *k*: a
contig-level mean bias `mean_bias_j ~ TruncatedNormal(1, mean_bias_sd, lower=0)`, unexplained
variance `psi_j ~ Exponential(1/psi_j_scale)` and `psi_s ~ Exponential(1/psi_s_scale)`, and read
counts per contig `n_sj ~ NegativeBinomial(mu_sjk, alpha_sj)` mixed over the discrete ploidy
posterior `q(k | s, j)`, with `alpha_sj = 1/expm1(psi_j + psi_s)` and `mu_sjk` the share of the
sample's reads a contig of ploidy *k* takes against the others' mean ploidy (the contig exclusion
mask), plus a mapping-error floor. Continuous variables are fitted by mean-field ADVI in the
transformed space (`log` for the exponentials, the interval transform for the bias); the ploidy
posterior by a separate caller.

**Denoising and calling** (`models/model_denoising_calling.py`). Per sample and interval, counts are
a negative binomial around `read_depth_s · bias_st · copy_number`, where the bias is a mean bias
per interval, an optional GC curve per sample, and a low-rank bias `W_tu z_su` with ARD priors on
the factors. Copy number per interval is a hidden Markov chain (coherence length
`cnv_coherence_length`), nested under a second chain of CNV-active / silent classes (the HHMM,
`class_coherence_length`). ADVI fits the continuous part; forward-backward over the chains is the
caller; a sampler estimates the copy-number log emissions the caller needs.

**Segmentation** (`postprocess/viterbi_segmentation.py`). Given one sample's shards, the copy-number
chain's Viterbi path is cut into constant segments and each segment gets the qualities of
`segment_quality_utils.py` from forward-backward. No inference, no random draws.

## The inference algorithm

gcnvkernel's `HybridInferenceTask.engage` (`tasks/inference_task_base.py`), shared by ploidy and
caller:

```
for epoch in 1 ..= max_training_epochs:
    ADVI: up to max_advi_iter (first or subsequent epoch) Adamax steps on the reparameterised ELBO,
          temperature annealed linearly from initial_temperature to 1 over num_thermal_advi_iters;
          stop early when the convergence tracker fires and convergence is not premature
    sampler (epoch 1 resets it): rounds of draws of the log emission from q, a running mean,
          stop when the median relative update falls below the threshold
    caller: up to max_calling_iters updates of the discrete posterior, admixed, stop when the
          mean Hellinger distance falls below the threshold
    stop when all three converged and convergence is not premature
```

* **Adamax** is gcnvkernel's `FancyAdamax`: bias correction on the first moment only, `epsilon =
  1e-8`; in case mode only the sample-specific coordinates move (`inc_subtensor` on their
  indices), the global ones are read from the model and kept.
* **The convergence tracker** (`NoisyELBOConvergenceTracker`) fits a weighted line to the last
  `window` normalised losses (`utils/rls.py`: weights `λ^(n-i)`, `λ = exp(-ln 2 / min(n, window))`,
  a 2×2 normal-equation inverse), and counts iterations whose signal-to-noise ratio
  `|slope|·window / sqrt(2·variance)` stays under the threshold once `i_advi > window`; a countdown
  of `stop_countdown_window` fires it. It runs across epochs; only its counter is reset.
* **Premature convergence**: fewer epochs than `min_training_epochs`, or a temperature still more
  than 1e-6 above 1 while annealing.
* **Random numbers**: `approx.rng = RandomState(1984)` hands out three seeds (initial point, step,
  sampler); pymc's `reseed_rngs` turns each into `SeedSequence(seed).spawn(n)` and a PCG64
  `Generator`; the draws are numpy's ziggurat normal. The caller tool adds `--random_seed` (Java's
  restart on exit 239 changes it).

## The numerics

**Target.** The frozen reference, bit for bit, as the two native libraries already do: pytensor's
final graphs after `fast_run` (read from the trace harness's graph dump, never from the model
source), each fused composite in the order of its generated C, reductions in index order from zero,
BLAS as the reference BLAS (left-to-right sums), glibc 2.35's SSE2 `exp`, `log`, `log1p`, `expm1`
(`gatk_tools::glibc_libm`) and fdlibm's `lgamma`, numpy 1.26's pairwise sum, median and ziggurat,
pandas' `precise_xstrtod` where a file is read back, Python's `repr` where one is written. The
reasons are in [gcnv-reproducible-oracle.md](gcnv-reproducible-oracle.md): one changed last bit
moves every later ADVI iteration, so there is no partial credit inside a tool, and GATK as shipped
has no CPU-independent output to aim at instead.

**What moving off Python changes for users.** The CLI's gCNV output stops depending on the host:
it is the frozen reference's output on every machine. GATK run as shipped on a given machine can
differ from it in the last digits of every posterior (81 of the 132 trio files differ between GATK's
flags and the frozen ones on one CPU). That is a divergence from "what GATK computes in the same
environment", the #806 promise, and it is listed in each PR under decision 0056.

**What is not bit-for-bit, and why it is allowed.** Pieces that run outside pytensor's compiled
graphs in numpy code paths whose library is not pinned by the frozen environment:

* `np.linalg.inv` of the tracker's 2×2 matrix goes to LAPACK, which `gcnv_frozen_env.sh` leaves on
  MKL (only `libblas` is preloaded). The port solves it with the partial-pivoting LU of reference
  LAPACK's `dgesv`; in the image that gave MKL's bits for all 43 windows measured (2 to 40, 100,
  500, 1000, 5000). A different LAPACK could order it otherwise.
* `lam ** (n - i)` is numpy's scalar `pow`, glibc's, which is not correctly rounded (9 of the
  tracker's weights between windows 2 and 5000 differ from the correctly rounded power). The port
  is glibc 2.35's non-FMA `pow` (`glibc_libm::pow`, its table read from the image's `libm`), which
  gave numpy's bits on 309,669 of 309,669 image cases.

Each such piece is named in the PR that ports it, with the measurement that shows whether it
reaches the output. With both measured, gcnvkernel's tracker and the port's agree bit for bit on
the SNR in `gcnv_ploidy`'s unit test.

## Validation, and the declared tolerance

Three layers, strongest first.

1. **Byte identity on the frozen golden** (tolerance 0). `gcnv-frozen` holds the trio on a fixture
   of 6 samples, 3 contigs, 180 intervals. Each native tool reproduces its files byte for byte
   (`gcnv_ploidy_end_to_end.rs`, `gcnv_postprocess_end_to_end.rs`, and one for the caller). This is
   what "identical" means wherever a golden exists.
2. **The covering arrays, past the interpreter.** Each tool's array (`tools/coverage`) compares the
   port with the reference, row by row, under `$environment: gcnv_frozen_env.sh`. With the CLI
   native the reference side still runs gcnvkernel, so the arrays become the native port's
   coverage of modes and arguments (case mode, `--mean-bias-standard-deviation`, a short
   convergence window). A row that differs is a divergence to list and decide, not a tolerance.
3. **Declared tolerance, for inputs no golden covers.** Bit identity is claimed only where it is
   measured. Elsewhere — other cohorts, GATK's default iteration counts, and any comparison with
   GATK run under its own flags — the port is judged as follows:

   | Output | Tolerance |
   | --- | --- |
   | Ploidy calls (`PLOIDY`), copy-number calls (`baseline_copy_number`, the VCFs' `CN` and genotypes), segments' bounds | identical |
   | The Postprocess VCFs' qualities (`QA`, `QS`, `QSE`, `QSS`, `NP`), rounded by the tool | identical |
   | Every other number: `PLOIDY_GQ`, `mu_*`, `std_*`, global read depth, denoised copy ratios, `log_q_*`, log emissions | `|a − b| ≤ 1e-11`, or `|a − b| ≤ 1e-9 · max(|a|, |b|)` |
   | ELBO and SNR histories | not compared: they record the path, not the result |

   The bound is the reference's own response to a last-bit perturbation, measured: the whole trio
   (`measure_gcnv.sh`, 6 samples, 180 intervals, 200/50 iterations, 3 epochs) under GATK's flags
   and under `gcnv_frozen_env.sh`, same emulated CPU, same image:

   | Files | Differ | Largest relative difference | Largest absolute |
   | --- | --- | --- | --- |
   | `contig_ploidy.tsv` (6) | 6 (`PLOIDY_GQ` only) | 1.2e-14 | 2.2e-13 |
   | `mu_*`, `std_*` (72) | 59 | 1.7e-10 (on `W_tu` ≈ 1e-5) | 1.5e-13 |
   | `log_q_*`, `log_c_emission_tc` (13) | 13 | 4.5e-12 | 3.4e-12 |
   | denoised copy ratios (1) | 1 | 1.1e-14 | 3.1e-14 |
   | `baseline_copy_number_t` (6), the two Postprocess VCFs, configs, depths, names | 0 | 0 | 0 |

   The declared bound is about six times that envelope. It holds for runs of this length; longer
   runs carry a perturbation through more iterations, and the bound is to be measured again on
   GATK's default iteration counts before the caller PR relies on it. If ADVI stops at a different
   iteration, the run is outside this table and is reported as a divergence.

## The ploidy PR

1. The convergence tracker and `engage`'s exit (`_premature_convergence` included) in
   `gcnv_ploidy::run_watched`; the iteration-count refusal is gone.
2. Case mode: `mu_/std_*.tsv` read with `precise_xstrtod`, `rho = log(exp(std) - 1)`, the priors and
   intervals from the model directory; Adamax on the sample coordinates only.
3. Any `--mean-bias-standard-deviation`, from the dumped graph (`glibc_libm::erfc` for the folded
   constant); `--disable-annealing`; `--disable-caller` and `--disable-sampler`, which the ploidy
   task ignores.
4. The CLI calls `gcnv_ploidy::run_script` with the argument list Java composes; the two ploidy
   scripts leave `crates/gatk-cli/src/python/`; the import check goes, and the three
   `interpreter-tools` rows where the reference stops at the missing python are listed divergences.
5. Proof: `gcnv_ploidy_end_to_end.rs` drives the CLI with nothing on `PATH` against the 38
   `gcnv-frozen` files and the 162 of `gcnv_ploidy_paths.txt` (`ploidy_paths.sh`: the tracker
   stopping ADVI, a deviation of 0.5, case mode, 24 contigs, GATK's defaults throughout); the
   covering array runs past the interpreter on CI. None of this has run before CI: locally only
   `cargo check` and the libm and tracker vectors in a scratch build.

Left for later: `gcnv_ploidy_paths.txt`'s runs added to the `gcnv-frozen` suite so that CI, not one
emulated run, stands behind them (the file is plain text, so `audit_goldens.py`, which audits the
gzipped goldens, does not see it).

## Upstream

No Java change follows from this work: the port reproduces gcnvkernel's Python, which ships inside
GATK. One gcnvkernel quirk the segmenter port keeps on purpose — the end quality reads
`beta[end + 1]` ([gcnv-postprocess.md](gcnv-postprocess.md)) — is a candidate upstream issue for
broadinstitute/gatk, to be raised only with Benjamin's go-ahead.
