//! The CUDA entry points of Milestone GPU: `crates/gatk-gpu-kernels` with a thread index.
//!
//! Each `#[kernel]` below is one entry of the PTX, under its own name, with the buffers and words
//! `crates/gatk-engine/src/gpu/cuda.rs` binds, in that order. It finds its thread, returns if the
//! launch rounded the grid up past the work, and stores what the shared crate computes for that
//! thread. No arithmetic lives here, so nothing the device runs escapes the host tests.

use cuda_std::prelude::*;
use gatk_gpu_kernels as kernels;

/// One binary64 operation per thread: 0 is `a + b`, 1 is `a * b`.
#[kernel]
#[allow(improper_ctypes_definitions, clippy::missing_safety_doc)]
pub unsafe fn f64_ops(a: *const u64, b: *const u64, out: *mut u64, operation: u32, count: u32) {
    let id = thread::index_1d();
    if id >= count {
        return;
    }
    let i = id as usize;
    unsafe { *out.add(i) = kernels::f64_op(operation, *a.add(i), *b.add(i)) };
}

/// One read/haplotype pair per thread.
#[kernel]
#[allow(
    improper_ctypes_definitions,
    clippy::missing_safety_doc,
    clippy::too_many_arguments
)]
pub unsafe fn pair_hmm(
    read_bases: *const u8,
    read_spans: *const [u32; 2],
    read_rows: *const u64,
    haplotype_bases: *const u8,
    haplotype_spans: *const [u32; 2],
    haplotype_initial: *const u64,
    jobs: *const kernels::PairJob,
    scratch: *mut u64,
    out: *mut u64,
    job_count: u32,
    stride: u32,
) {
    let id = thread::index_1d();
    if id >= job_count {
        return;
    }
    unsafe {
        *out.add(id as usize) = kernels::pair_hmm(
            read_bases,
            read_spans,
            read_rows,
            haplotype_bases,
            haplotype_spans,
            haplotype_initial,
            jobs,
            scratch,
            stride,
            id,
        )
    };
}

/// One binary32 operation per thread: 0 is `fused(a, b, c)`, 1 is `a + b`.
#[kernel]
#[allow(improper_ctypes_definitions, clippy::missing_safety_doc)]
pub unsafe fn f32_ops(
    a: *const u32,
    b: *const u32,
    c: *const u32,
    out: *mut u32,
    operation: u32,
    count: u32,
) {
    let id = thread::index_1d();
    if id >= count {
        return;
    }
    let i = id as usize;
    unsafe { *out.add(i) = kernels::f32_op(operation, *a.add(i), *b.add(i), *c.add(i)) };
}

/// One output element of a convolution per thread.
#[kernel]
#[allow(improper_ctypes_definitions, clippy::missing_safety_doc)]
pub unsafe fn conv2d_fused(
    src: *const u32,
    weight: *const u32,
    bias: *const u32,
    dst: *mut u32,
    shape: *const kernels::ConvShape,
    count: u32,
) {
    let thread_id = thread::index_1d();
    if thread_id >= count {
        return;
    }
    unsafe {
        *dst.add(thread_id as usize) = kernels::conv2d_fused(src, weight, bias, shape, thread_id)
    };
}
