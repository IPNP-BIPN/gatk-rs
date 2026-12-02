//! The device kernels of Milestone GPU (docs/gpu/eligibility.md), written once in Rust.
//!
//! This is `crates/gatk-engine/src/gpu/kernels.metal`, function for function and in the same
//! order. Apple GPUs have no binary64 unit and LoglessPairHMM is double precision throughout, so
//! every double here is the `u64` holding its IEEE 754 bits, every float the `u32` holding its
//! bits, and every operation is integer arithmetic: correctly rounded to nearest-even, subnormals
//! kept, no fused multiply-add. Integer work has one answer on every device and under every
//! compiler flag, which is what makes these kernels eligible without a per-architecture argument.
//!
//! Two compilers read this file. The workspace's own builds it for the host, where
//! `gatk_engine::gpu::kernels_on_host` runs each kernel one thread after another and the tests
//! hold the result to the CPU path, with no device at all. Rust-CUDA builds it for NVIDIA devices
//! through `tools/gpu/cuda-kernels`, whose `#[kernel]` functions add only the thread index. Hence
//! `no_std` and no dependency: device code has neither.
//!
//! For a Java reader: `u64`/`u32`/`i32` are `long`/`int` read as unsigned/unsigned/signed, `!x` is
//! `~x`, `x as T` is a cast, and `*p.add(i)` is `p[i]` on a raw pointer, which is how a device
//! buffer arrives (no length travels with it, exactly as in the Metal and CUDA C kernels).
#![no_std]

const SIGN: u64 = 0x8000_0000_0000_0000;
const EXP_MASK: u64 = 0x7FF0_0000_0000_0000;
const FRAC_MASK: u64 = 0x000F_FFFF_FFFF_FFFF;
const QUIET_BIT: u64 = 0x0008_0000_0000_0000;
const HIDDEN_BIT: u64 = 0x0010_0000_0000_0000;
/// The NaN an invalid operation produces on AArch64 with FPCR.DN clear, the host this kernel is
/// compared against. x86-64 produces the negative one instead, so the CPU path is itself
/// host-dependent here; PairHMM refuses a NaN likelihood, so neither reaches an output.
const DEFAULT_NAN: u64 = 0x7FF8_0000_0000_0000;

fn is_nan(a: u64) -> bool {
    (a & !SIGN) > EXP_MASK
}

/// AArch64's propagation order: a signalling operand first, then the first quiet one.
fn propagate_nan(a: u64, b: u64) -> u64 {
    let a_signalling = is_nan(a) && (a & QUIET_BIT) == 0;
    let b_signalling = is_nan(b) && (b & QUIET_BIT) == 0;
    if a_signalling {
        return a | QUIET_BIT;
    }
    if b_signalling {
        return b | QUIET_BIT;
    }
    if is_nan(a) {
        a
    } else {
        b
    }
}

/// `clz64` of the Metal file: the number of zero bits above the highest set one, 64 for zero.
fn clz64(x: u64) -> u32 {
    x.leading_zeros()
}

/// Shift right, OR-ing every bit shifted out into bit zero, so the rounding still sees them.
fn shift_right_sticky(x: u64, shift: u32) -> u64 {
    if shift == 0 {
        return x;
    }
    if shift >= 64 {
        return u64::from(x != 0);
    }
    (x >> shift) | u64::from((x << (64 - shift)) != 0)
}

/// The value is `sig * 2^(exponent - 1085)`, `sig` nonzero and below 2^63. Normalised to bit 62,
/// the 53 bits from 62 down to 10 are kept and bits 9 to 0 decide the rounding.
fn round_and_pack(sign: u64, mut exponent: i32, mut sig: u64) -> u64 {
    if sig == 0 {
        return sign;
    }
    let shift = clz64(sig) as i32 - 1;
    sig <<= shift;
    exponent -= shift;
    if exponent >= 0x7FF {
        return sign | EXP_MASK;
    }
    if exponent <= 0 {
        sig = shift_right_sticky(sig, (1 - exponent) as u32);
        exponent = 0;
    }
    let mut kept = sig >> 10;
    let rest = sig & 0x3FF;
    if rest > 0x200 || (rest == 0x200 && (kept & 1) != 0) {
        kept += 1;
    }
    if exponent == 0 {
        return sign | kept;
    }
    // `kept` carries the hidden bit, so it lands one exponent up; a carry out of the significand
    // moves the exponent again, and reaching 0x7FF this way is the overflow to infinity.
    sign | ((((exponent - 1) as u64) << 52) + kept)
}

/// The exponent field and the significand of `a`, hidden bit included for a normal number.
fn unpack(a: u64) -> (i32, u64) {
    let field = ((a & EXP_MASK) >> 52) as i32;
    let sig = a & FRAC_MASK;
    if field == 0 {
        // A subnormal stays unnormalised: the addition aligns it as it is.
        (1, sig)
    } else {
        (field, sig | HIDDEN_BIT)
    }
}

/// `a + b`, as an IEEE 754 binary64 addition rounded to nearest-even.
pub fn f64_add(mut a: u64, mut b: u64) -> u64 {
    if is_nan(a) || is_nan(b) {
        return propagate_nan(a, b);
    }
    let a_mag = a & !SIGN;
    let b_mag = b & !SIGN;
    if a_mag == EXP_MASK || b_mag == EXP_MASK {
        if a_mag == EXP_MASK && b_mag == EXP_MASK && (a & SIGN) != (b & SIGN) {
            return DEFAULT_NAN;
        }
        return if a_mag == EXP_MASK { a } else { b };
    }
    if a_mag == 0 && b_mag == 0 {
        return if (a & SIGN) == (b & SIGN) { a } else { 0 };
    }
    if a_mag == 0 {
        return b;
    }
    if b_mag == 0 {
        return a;
    }
    // Order by magnitude: the result takes the larger operand's sign.
    if b_mag > a_mag {
        core::mem::swap(&mut a, &mut b);
    }
    let (a_exp, a_sig) = unpack(a);
    let (b_exp, b_sig) = unpack(b);
    let a_sig = a_sig << 9;
    let b_sig = shift_right_sticky(b_sig << 9, (a_exp - b_exp) as u32);
    let sum = if (a & SIGN) == (b & SIGN) {
        a_sig + b_sig
    } else {
        a_sig - b_sig
    };
    // Exact cancellation is +0 under round-to-nearest.
    if sum == 0 {
        return 0;
    }
    round_and_pack(a & SIGN, a_exp + 1, sum)
}

/// `a * b`, as an IEEE 754 binary64 multiplication rounded to nearest-even.
pub fn f64_mul(a: u64, b: u64) -> u64 {
    if is_nan(a) || is_nan(b) {
        return propagate_nan(a, b);
    }
    let sign = (a ^ b) & SIGN;
    let a_mag = a & !SIGN;
    let b_mag = b & !SIGN;
    if a_mag == EXP_MASK || b_mag == EXP_MASK {
        if a_mag == 0 || b_mag == 0 {
            return DEFAULT_NAN;
        }
        return sign | EXP_MASK;
    }
    if a_mag == 0 || b_mag == 0 {
        return sign;
    }
    let (mut a_exp, mut a_sig) = unpack(a);
    let (mut b_exp, mut b_sig) = unpack(b);
    // A subnormal is normalised first, or the product below would keep too few of its bits.
    let a_shift = clz64(a_sig) - 11;
    let b_shift = clz64(b_sig) - 11;
    a_sig <<= a_shift;
    a_exp -= a_shift as i32;
    b_sig <<= b_shift;
    b_exp -= b_shift as i32;
    // The 106-bit product from 32-bit limbs: no device is asked for a 128-bit multiply.
    let (a0, a1) = (a_sig & 0xFFFF_FFFF, a_sig >> 32);
    let (b0, b1) = (b_sig & 0xFFFF_FFFF, b_sig >> 32);
    let (p00, p01, p10, p11) = (a0 * b0, a0 * b1, a1 * b0, a1 * b1);
    let middle = (p00 >> 32) + (p01 & 0xFFFF_FFFF) + (p10 & 0xFFFF_FFFF);
    let low = (p00 & 0xFFFF_FFFF) | (middle << 32);
    let high = p11 + (p01 >> 32) + (p10 >> 32) + (middle >> 32);
    // Both significands are in [2^52, 2^53), so the product is in [2^104, 2^106). Keep its top
    // bits, with everything below folded into the sticky bit.
    let sig = (high << 21) | (low >> 43) | u64::from((low & ((1 << 43) - 1)) != 0);
    // sig * 2^43 * 2^(a_exp + b_exp - 2150) is sig * 2^(exponent - 1085).
    round_and_pack(sign, a_exp + b_exp - 1022, sig)
}

/// One thread of the `f64_ops` kernel, for the test that holds the arithmetic above to the
/// host's own: operation 0 is `a + b`, 1 is `a * b`.
pub fn f64_op(operation: u32, a: u64, b: u64) -> u64 {
    if operation == 0 {
        f64_add(a, b)
    } else {
        f64_mul(a, b)
    }
}

/// One read against one haplotype, as indices into the batch. `#[repr(C)]` lays the two words out
/// as C does, so the host's `[u32; 2]` is this struct on every device.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct PairJob {
    pub read: u32,
    pub haplotype: u32,
}

/// One thread of the `pair_hmm` kernel: `LoglessPairHMM.computeReadLikelihoodGivenHaplotypeLog10`
/// up to the sum of the last row, for the read/haplotype pair `jobs[id]`. The parallelism is
/// between pairs, never inside one, so each pair's operations run in the CPU path's order
/// (crates/gatk-engine/src/pair_hmm.rs). The host supplies, per read base, the six transitions
/// and the two priors (eight words of `read_rows`), and takes the logarithm of what comes back.
///
/// Three rolling rows replace the three matrices: cell (i, j) reads (i-1, j-1), (i-1, j) and
/// (i, j-1), so the diagonal is carried in locals and a row is overwritten left to right. A span
/// is `[offset, length]` into its bases.
///
/// # Safety
///
/// Every pointer must address the buffer `gatk_engine::gpu`'s `PairHmmBatch` packs for it, `id`
/// must be below the number of jobs, and `scratch` must hold `stride` words per job, with
/// `stride` at least three times the longest haplotype plus one. Nothing here checks a bound.
#[allow(clippy::too_many_arguments)] // The kernel's buffers, one argument each, as the host binds them.
pub unsafe fn pair_hmm(
    read_bases: *const u8,
    read_spans: *const [u32; 2],
    read_rows: *const u64,
    haplotype_bases: *const u8,
    haplotype_spans: *const [u32; 2],
    haplotype_initial: *const u64,
    jobs: *const PairJob,
    scratch: *mut u64,
    stride: u32,
    id: u32,
) -> u64 {
    let job = *jobs.add(id as usize);
    let [read_offset, read_length] = *read_spans.add(job.read as usize);
    let [haplotype_offset, haplotype_length] = *haplotype_spans.add(job.haplotype as usize);
    let (read_offset, haplotype_offset) = (read_offset as usize, haplotype_offset as usize);
    let width = haplotype_length as usize + 1;
    let m = scratch.add(id as usize * stride as usize);
    let ins = m.add(width);
    let del = ins.add(width);
    let initial = *haplotype_initial.add(job.haplotype as usize);
    for j in 0..width {
        *m.add(j) = 0;
        *ins.add(j) = 0;
        *del.add(j) = initial;
    }
    for i in 0..read_length as usize {
        let t = read_rows.add((read_offset + i) * 8);
        let read_base = *read_bases.add(read_offset + i);
        let (mut diagonal_m, mut diagonal_i, mut diagonal_d) = (*m, *ins, *del);
        *m = 0;
        *ins = 0;
        *del = 0;
        let (mut left_m, mut left_d) = (0u64, 0u64);
        for j in 1..width {
            let haplotype_base = *haplotype_bases.add(haplotype_offset + j - 1);
            let same = read_base == haplotype_base || read_base == b'N' || haplotype_base == b'N';
            let prior = if same { *t.add(6) } else { *t.add(7) };
            let (up_m, up_i, up_d) = (*m.add(j), *ins.add(j), *del.add(j));
            let next_m = f64_mul(
                prior,
                f64_add(
                    f64_add(f64_mul(diagonal_m, *t), f64_mul(diagonal_i, *t.add(1))),
                    f64_mul(diagonal_d, *t.add(1)),
                ),
            );
            let next_i = f64_add(f64_mul(up_m, *t.add(2)), f64_mul(up_i, *t.add(3)));
            let next_d = f64_add(f64_mul(left_m, *t.add(4)), f64_mul(left_d, *t.add(5)));
            *m.add(j) = next_m;
            *ins.add(j) = next_i;
            *del.add(j) = next_d;
            diagonal_m = up_m;
            diagonal_i = up_i;
            diagonal_d = up_d;
            left_m = next_m;
            left_d = next_d;
        }
    }
    let mut total = 0u64;
    for j in 1..width {
        total = f64_add(total, f64_add(*m.add(j), *ins.add(j)));
    }
    total
}

// ---- binary32, for NVScoreVariants' convolutions (crates/gatk-tools/src/nv_score_variants) ----
//
// A float is carried as the `u32` holding its bits, and every operation goes through the binary64
// arithmetic above, so this half is integer work too.

/// 2^-126, the smallest normal float, as a double.
const F32_MIN_NORMAL_AS_F64: u64 = 0x3810_0000_0000_0000;

/// `f64::from(f32)`: exact. A signalling NaN comes back quiet, as `fcvt` returns it.
fn f32_to_f64(a: u32) -> u64 {
    let sign = u64::from(a & 0x8000_0000) << 32;
    let field = (a >> 23) & 0xFF;
    let mut frac = u64::from(a & 0x7F_FFFF);
    if field == 0xFF {
        return sign | EXP_MASK | if frac != 0 { QUIET_BIT } else { 0 } | (frac << 29);
    }
    if field == 0 {
        if frac == 0 {
            return sign;
        }
        // A subnormal float is a normal double: bring its leading bit up to the hidden bit.
        let shift = clz64(frac) - 40;
        frac = (frac << shift) & 0x7F_FFFF;
        return sign | (u64::from(897 - shift) << 52) | (frac << 29);
    }
    sign | (u64::from(field + 896) << 52) | (frac << 29)
}

/// `f64 as f32`: rounded to nearest-even, subnormals kept, overflow to infinity, NaN quietened.
fn f64_to_f32(a: u64) -> u32 {
    let sign = (a >> 32) as u32 & 0x8000_0000;
    let field = ((a & EXP_MASK) >> 52) as i32;
    let frac = a & FRAC_MASK;
    if field == 0x7FF {
        return if frac != 0 {
            sign | 0x7FC0_0000 | (frac >> 29) as u32
        } else {
            sign | 0x7F80_0000
        };
    }
    // A subnormal double is below half the smallest subnormal float.
    if field == 0 {
        return sign;
    }
    let mut exponent = field - 896;
    let sig = frac | HIDDEN_BIT;
    let mut shift = 29u32;
    if exponent <= 0 {
        if 30 - exponent >= 64 {
            return sign;
        }
        shift = (30 - exponent) as u32;
        exponent = 0;
    }
    let mut kept = sig >> shift;
    let rest = sig & ((1u64 << shift) - 1);
    let midpoint = 1u64 << (shift - 1);
    if rest > midpoint || (rest == midpoint && (kept & 1) != 0) {
        kept += 1;
    }
    if exponent == 0 {
        return sign | kept as u32;
    }
    // As in round_and_pack: the hidden bit carries the exponent up by one, and so does a carry.
    let bits = (((exponent - 1) as u64) << 23) + kept;
    if bits >= 0x7F80_0000 {
        sign | 0x7F80_0000
    } else {
        sign | bits as u32
    }
}

/// `a - b` as the CPU's `fsub`: a NaN `b` propagates with its own sign.
fn f64_sub(a: u64, b: u64) -> u64 {
    f64_add(a, if is_nan(b) { b } else { b ^ SIGN })
}

fn f64_is_zero(a: u64) -> bool {
    (a & !SIGN) == 0
}

fn f64_positive(a: u64) -> bool {
    !is_nan(a) && (a & SIGN) == 0 && !f64_is_zero(a)
}

/// f32 + f32. The double holds the exact sum to 53 bits, and 53 >= 2 * 24 + 2 makes rounding it
/// again to a float the same as rounding the exact sum once.
pub fn f32_add(a: u32, b: u32) -> u32 {
    // NaNs first, in binary32: widening would quieten a signalling one before it could take
    // precedence, as AArch64's order gives it.
    let a_nan = (a & 0x7FFF_FFFF) > 0x7F80_0000;
    let b_nan = (b & 0x7FFF_FFFF) > 0x7F80_0000;
    if a_nan && (a & 0x0040_0000) == 0 {
        return a | 0x0040_0000;
    }
    if b_nan && (b & 0x0040_0000) == 0 {
        return b | 0x0040_0000;
    }
    if a_nan {
        return a;
    }
    if b_nan {
        return b;
    }
    f64_to_f32(f64_add(f32_to_f64(a), f32_to_f64(b)))
}

/// `kernels::fused` of NVScoreVariants, operation for operation: `vfmadd231ps` on one lane,
/// `a * b + c` rounded once.
pub fn f32_fused(a: u32, b: u32, c: u32) -> u32 {
    let product = f64_mul(f32_to_f64(a), f32_to_f64(b));
    let addend = f32_to_f64(c);
    let sum = f64_add(product, addend);
    if (sum & 0x1FFF_FFFF) != 0x1000_0000 && !is_nan(sum) && (sum & !SIGN) >= F32_MIN_NORMAL_AS_F64
    {
        return f64_to_f32(sum);
    }
    // `rounded_once`: round to odd in the double.
    let from_product = f64_sub(sum, addend);
    let error = f64_add(
        f64_sub(product, from_product),
        f64_sub(addend, f64_sub(sum, from_product)),
    );
    if f64_is_zero(error) || (sum & 1) != 0 {
        return f64_to_f32(sum);
    }
    let outward = f64_positive(error) == f64_positive(sum);
    // One ulp away from or towards zero: on the bit pattern that is plus or minus one, and
    // `wrapping_` keeps it the C unsigned arithmetic of the Metal file rather than a checked one.
    f64_to_f32(if outward {
        sum.wrapping_add(1)
    } else {
        sum.wrapping_sub(1)
    })
}

/// One thread of the `f32_ops` kernel, for the test that holds the arithmetic above to the
/// host's: operation 0 is `fused(a, b, c)`, 1 is `a + b`.
pub fn f32_op(operation: u32, a: u32, b: u32, c: u32) -> u32 {
    if operation == 0 {
        f32_fused(a, b, c)
    } else {
        f32_add(a, b)
    }
}

/// The words of a convolution, in the order `gatk_engine::gpu` writes them: an NCHW input,
/// `(outputs, inputs, kernel_height, kernel_width)` weights, stride 1, no padding. `first` is the
/// index of the first output this launch computes.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct ConvShape {
    pub batch: u32,
    pub inputs: u32,
    pub height: u32,
    pub width: u32,
    pub outputs: u32,
    pub kernel_height: u32,
    pub kernel_width: u32,
    pub block: u32,
    pub bias_last: u32,
    pub padded: u32,
    pub first: u32,
}

/// One thread of the `conv2d_fused` kernel: `kernels::conv2d` of NVScoreVariants, output element
/// `shape.first + thread_id`. Every accumulator is one thread's own chain of `fused`, in the CPU
/// path's order, and no sum is split between threads.
///
/// # Safety
///
/// `src`, `weight` and `bias` must hold the tensors `shape` describes, as float bits, and
/// `shape.first + thread_id` must be below the number of outputs. Nothing here checks a bound.
pub unsafe fn conv2d_fused(
    src: *const u32,
    weight: *const u32,
    bias: *const u32,
    shape: *const ConvShape,
    thread_id: u32,
) -> u32 {
    let s = *shape;
    let id = s.first + thread_id;
    let out_height = s.height + 1 - s.kernel_height;
    let out_width = s.width + 1 - s.kernel_width;
    let plane = out_height * out_width;
    let batch_channel = id / plane;
    let y = (id % plane) / out_width;
    let x = (id % plane) % out_width;
    let channel = batch_channel % s.outputs;
    // Offsets into the tensors are 64-bit, as in the Metal file: an input can pass 2^32 words.
    let span = u64::from(s.height) * u64::from(s.width);
    let span_w = s.kernel_height * s.kernel_width;
    let image =
        src.add((u64::from(batch_channel / s.outputs) * u64::from(s.inputs) * span) as usize);
    let w = weight.add((u64::from(channel) * u64::from(s.inputs) * u64::from(span_w)) as usize);
    let mut sum = if s.bias_last != 0 {
        0
    } else {
        *bias.add(channel as usize)
    };
    // A `while`, because the step is `s.block` and `for` over a range steps by one.
    let mut first = 0u32;
    while first < s.inputs {
        let last = (first + s.block).min(s.inputs);
        for ky in 0..s.kernel_height {
            for kx in 0..s.kernel_width {
                let at_k = ky * s.kernel_width + kx;
                let at_i = u64::from(y + ky) * u64::from(s.width) + u64::from(x) + u64::from(kx);
                for c in first..last {
                    sum = f32_fused(
                        *image.add((u64::from(c) * span + at_i) as usize),
                        *w.add((c * span_w + at_k) as usize),
                        sum,
                    );
                }
            }
        }
        first += s.block;
    }
    if s.padded != 0 {
        sum = f32_add(sum, 0);
    }
    if s.bias_last != 0 {
        sum = f32_add(sum, *bias.add(channel as usize));
    }
    sum
}
