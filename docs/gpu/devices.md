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

`crates/gatk-engine/src/gpu/cuda.rs` is the Linux backend. Its kernels are written in Rust,
once: `crates/gatk-gpu-kernels` is `kernels.metal` function for function, a `no_std` crate with no
dependency that two compilers read.

- **The workspace's own compiler** builds it for the host. `gpu::kernels_on_host` runs each kernel
  one thread after another, and `crates/gatk-engine/tests/gpu.rs` and
  `crates/gatk-tools/tests/nv_score_variants_gpu.rs` hold the result to the CPU path on every
  run: 400,648 additions and as many multiplications against the host's own, 732 read/haplotype
  pairs against `read_likelihood_given_haplotype_log10`, 408,192 `fused` and as many additions
  against `kernels::fused`, and five convolutions at the models' shapes against `conv2d_on_host`,
  bit for bit. So the arithmetic an NVIDIA device executes is checked on hosts that have no GPU.
- **[Rust-CUDA](https://rust-gpu.github.io/rust-cuda/)** builds it for the device.
  `tools/gpu/cuda-kernels` adds a `#[kernel]` entry per kernel, which finds its thread and calls
  the shared crate, and `tools/gpu/build_ptx.sh` compiles it to `kernels.ptx` in Rust-CUDA's image,
  pinned by digest: revision `3a82c35a`, `nightly-2026-04-02`, LLVM 7.1, libNVVM of CUDA 12.8.1,
  target `Compute75`, with contraction, flush-to-zero and the fast square root and division off.
  Compiling needs no NVIDIA device or driver. The PTX is versioned, 4 entries under the names the
  host loads, and compiling it again from nothing gives the same bytes; the `ptx` job of
  `gpu-gate.yml` does that and refuses a difference.

The host loads the PTX through the driver, which is opened with `dlopen`, so a host without one
runs the CPU path; nothing is compiled on the user's machine. The kernels are integer only: the
PTX holds no floating-point instruction or register at all, only integer work (`mad.lo.s32` from
index arithmetic among it), and `tools/audit/gpu_kernels.py` refuses one that does. They need
nothing newer than Turing, so a T4 (sm_75) is enough.

Why Rust-CUDA and not NVIDIA's CUDA Rust (`cuda-oxide`, github.com/NVIDIA/cuda-rust): `cuda-oxide`
starts at sm_80, above the T4 that GitHub hosts, pins Rust 1.99.1, which miscompiles this
workspace, and does not document loading its PTX through another binding. It stays the fallback.

**Not observed yet.** No NVIDIA device has run these kernels: the table above has no row for one,
and gets one only from a run. What is established is the source's bits on the host, the PTX's
reproducibility, its content, and that its four entries take the parameters `cuda.rs` binds, in
number, order and width.

The PTX is `.version 8.7`, fixed when it is built, where NVRTC wrote whatever the machine's own
toolkit did. A driver too old for that version refuses the module and the host falls back to the
CPU path. Which driver is the oldest that loads it is not known until one is tried.

`kernels.ptx` carries code of Rust-CUDA's `cuda_std` (MIT OR Apache-2.0) and is written by
NVIDIA's libNVVM; the image it is built in is under the NVIDIA Deep Learning Container License.
A release that ships the PTX lists `cuda_std` in its third-party notices.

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
