//! Compiles `kernels/` to PTX with Rust-CUDA and writes it where the CUDA host embeds it.

use std::env;
use std::path::PathBuf;

use cuda_builder::{CudaBuilder, NvvmArch};

fn main() {
    println!("cargo::rerun-if-changed=build.rs");
    println!("cargo::rerun-if-changed=kernels");
    println!("cargo::rerun-if-changed=../../../crates/gatk-gpu-kernels");

    let manifest_dir = PathBuf::from(env::var("CARGO_MANIFEST_DIR").unwrap());
    let ptx = manifest_dir.join("../../../crates/gatk-engine/src/gpu/kernels.ptx");
    CudaBuilder::new(manifest_dir.join("kernels"))
        // Turing: the oldest architecture the gate runs on (a T4), and virtual PTX for it loads
        // on everything newer.
        .arch(NvvmArch::Compute75)
        // The kernels hold no floating-point instruction, so none of these can reach a bit. They
        // are pinned anyway, to the values docs/gpu/eligibility.md asks of any kernel, and
        // tools/audit/gpu_kernels.py refuses this file without them.
        .fma_contraction(false)
        .ftz(false)
        .fast_sqrt(false)
        .fast_div(false)
        .copy_to(ptx)
        .build()
        .unwrap();
}
