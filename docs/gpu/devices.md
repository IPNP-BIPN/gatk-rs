# The devices the bytes were observed on

Milestone GPU, GPU.1's determinism gate (#76). One row per device on which
`crates/gatk-engine/tests/gpu.rs` and the whole workspace were run on the device path, with what
`tools/provenance/record.py` records for it. GPU.1 asks for two different architectures before the
gate is closed; a row is added from a run, never from a datasheet.

| Device | Architecture | Driver (OS build) | Bindings | Kernel tests | Workspace on the device path | Date |
|---|---|---|---|---|---|---|
| Apple M4 Max, 40 cores | Apple GPU, Metal 4 | macOS 27.2 (26B123) | `metal` 0.33.0 | 800,648 operations and 732 pairs bit-identical | 391 test binaries; 2,085 pass and the same 3 host-bound ones fail as on the CPU path | 2026-11-05 |

The second row is meant to come from the `gpu` job of `.github/workflows/ci.yml` on GitHub's
macOS runner. That runner is a virtual machine on Apple silicon whose GPU is paravirtualised, so
even when it runs, it is a second driver stack rather than a second architecture: the gate stays
open until a device of another family (AMD or Intel on an Intel Mac, or a non-Apple GPU behind a
second backend) has a row.

## The second architecture: an NVIDIA T4, through CUDA

`crates/gatk-engine/src/gpu/cuda.rs` is the Linux backend. Its kernels are not a second
implementation: `tools/gpu/metal_to_cuda.py` derives `kernels.cu` from `kernels.metal` by rewriting
only the address-space qualifiers, the parameter attributes and `clz`, so the arithmetic is the
Metal file's line for line, and the `guard` job refuses a `kernels.cu` that has drifted from it.
NVRTC compiles it at run time with `--fmad=false` and no fast math; the driver and NVRTC are
loaded with `dlopen`, so a host without them runs the CPU path. The kernels are integer only
(the PTX for sm_75 holds no floating-point instruction, only integer `mad.lo.s32`), so they
need nothing newer than Turing: a T4 (sm_75) is enough. sm_80 was cuda-oxide's floor, not theirs.

`.github/workflows/gpu-gate.yml` runs `gpu_speed`, then every suite on the CPU and the CUDA path
on the organisation's T4 runner, as the `gpu` job does on macOS. It runs when a kernel, its host or
the workflow changes, and by hand, because that runner is billed per minute. Setting it up is an
organisation setting with billing, so it is done by an owner:

1. The organisation needs GitHub Team or Enterprise Cloud: larger runners are not on the Free plan.
2. Organisation settings, Actions, Runners, New runner, New GitHub-hosted runner:
   - name `gpu-t4` (the workflow's `runs-on` label is the runner's name);
   - platform Linux x64, image: Partner tab, "NVIDIA GPU-Optimized Image for AI and HPC" (it
     carries the driver, and the GPU sizes appear only once it is chosen);
   - size GPU-powered, 4 cores, 28 GB, one Tesla T4;
   - maximum concurrency 1, which caps the spend at one job at a time;
   - runner group Default, with "Allow public repositories" ticked, since gatk-rs is public.
3. Run the workflow once by hand (Actions, GPU gate, Run workflow) and add its row here.

It costs $0.07 a minute, always billed, included minutes do not apply. The macOS `gpu` job takes
26 minutes on three cores; on four, with the cache warm, a run should take 30 to 45 minutes, so
about $2 to $3, and up to about $4 for the first, cold one.

## GATK's native PairHMM on the T4: the GKL kernel (2026-12-08)

`kernels_gkl.cu` is GKL 0.9.1's VectorLoglessPairHMM on a CUDA card: binary32 first, the f64 redo
for pairs under GKL's threshold, GKL's constants and operation order, fused multiply-adds only
where GKL's AVX-512 build fuses (4 `fma.rn` per cell in the PTX of the two AVX-512 kernels, 0 in the
AVX2 ones, no `.ftz`). Each thread holds a strip of 8 read rows (4 in f64) in registers and sweeps
the haplotype, so only the strip's top row goes through global memory. The cells and their
operations are unchanged; only the order the independent cells are visited in changes.

Measured on a free Colab T4 (driver 580.82.07, CUDA 13.0 NVRTC; host Intel Xeon @ 2.00GHz, 2
vCPUs), against the port's GKL path on one CPU core of that host. `tests/gpu.rs` passes (both
variants, f32 then redo, and all-f64), and every pair below has the CPU port's bits. "One window" is
HaplotypeCaller's case: haplotypes that differ by a few SNVs, reads drawn from them with 1%
substitutions, so no pair needs the f64 redo. "Random reads" sends every pair to the redo, the
worst case.

| Workload (haplotypes x length, reads x 150) | Variant | CPU, 1 core | T4 | x |
|---|---|---|---|---|
| one window, 4 x 300, 100 reads | AVX-512 / AVX2 | 0.052 / 0.057 s | 0.006 / 0.005 s | 9.1 / 11.7 |
| one window, 16 x 400, 500 reads | AVX-512 / AVX2 | 1.296 / 1.322 s | 0.012 / 0.012 s | 104 / 108 |
| one window, 32 x 500, 2,000 reads | AVX-512 / AVX2 | 11.18 / 11.06 s | 0.152 / 0.152 s | 73 / 73 |
| random reads, 32 x 500, 2,000 reads (all redone in f64) | AVX-512 / AVX2 | 15.27 / 16.46 s | 1.086 / 1.258 s | 14 / 13 |

About 32-40 billion cells a second in binary32. The comparison is one core: a 32-core server
divides the ratio by about 32. PairHMM is about 3% of HaplotypeCaller's time (#1626), so this is a
kernel figure, not a tool one; the workspace has not run on this path.

The CPU column is the port's transcription of GKL (`pairhmm_gkl`), not GKL's own library: GKL
itself was **not timed** on the T4's host. The port is held to GKL's bits, not to its speed, and
GKL's hand-tuned intrinsics may well be faster, so the ratio against GKL itself is unknown and
probably lower than the table's. The run that would settle it is ready: `gpu_speed` with
`GKL_VECTORS_DIR` writes each workload and the device's answers, and `tools/gkl-pairhmm/harness.c`
with `GKL_TIME=1` times `computeLikelihoodsNative` from GATK 4.7.0.0's `libgkl_pairhmm` on them and
prints its answers for `cmp`. Colab answered HTTP 503 to twelve T4 requests on 2026-12-08, so it
has not run.

Expected on other cards, **not measured** (scaled from the T4 by FP32 throughput for the binary32
pass and by FP64 throughput for the redo; TFLOPS are approximate, from the vendors' datasheets,
not checked here; A100 and H100 are only on paid Colab):

| Card | FP32 TFLOPS | FP64 TFLOPS | binary32 pass vs T4 | f64 redo vs T4 |
|---|---|---|---|---|
| T4 (measured) | 8.1 | 0.25 | 1x | 1x |
| L4 | 30 | 0.5 | about 3.5x | about 2x |
| A10 / A10G | 31 | 1.0 | about 3.5x | about 4x |
| L40S | 91 | 1.4 | about 10x | about 5x |
| V100 | 15.7 | 7.8 | about 2x | about 30x |
| A100 | 19.5 | 9.7 | about 2.5x | about 40x |
| H100 SXM | 67 | 34 | about 8x | about 130x |
