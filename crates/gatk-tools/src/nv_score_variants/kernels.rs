//! The arithmetic of the reference's forward pass, in the order its CPU backend does it.
//!
//! Each kernel here answers to a layer of the dump `tools/nvscorevariants/dump_layers.py` writes,
//! compared bit for bit. `docs/nvscorevariants.md` has the numbers and what they do not cover. The
//! order is the one a single-threaded run of the image takes on an AVX2 dispatch, and that is not
//! one order among equals by accident: `dense_2` moves its last bits with the thread count in the
//! reference itself.
//!
//! * **Convolutions** in the 1D model are oneDNN 3.1.1's `jit:avx2`: one accumulator for each output,
//!   starting from the bias, taking `vfmadd231ps` over input channel blocks of 8, then the kernel's
//!   height and width, then the channels of the block. In the 2D model they are `brgconv:avx2`: from
//!   zero over the kernel's height and width, then all the input channels, with the bias added last.
//! * **Dense layers** are MKL's `SGEMM`, whose source is not public, so its order was read off from
//!   outside by `tools/nvscorevariants/probe_gemm.py`: which terms have met before which others is
//!   observable by adding a huge number and two ones. Terms are taken 256 at a time, the last
//!   block and a bit split in two, and each block's sum, started from zero, is added to the output.
//! * **Batch norm** is `batch_norm_cpu_contiguous_impl`, where GCC's contraction fused both
//!   `bias - mean * alpha` and `x * alpha + beta`.
//! * **Softmax** is `_vec_softmax_lastdim` over SLEEF's `expf8_u10`.

/// `vfmadd231ps` on one lane: `a * b + c` rounded once.
///
/// The product of two floats is exact in a double. The sum rounds again there, which only matters
/// when that rounding lands exactly on a midpoint between two floats, and then the float it goes to
/// depends on which side the exact sum was. Everywhere else the double's rounding cannot have
/// crossed a midpoint, since every midpoint is itself a double.
#[inline(always)]
pub fn fused(a: f32, b: f32, c: f32) -> f32 {
    let product = f64::from(a) * f64::from(b);
    let addend = f64::from(c);
    let sum = product + addend;
    let bits = sum.to_bits();
    // The midpoint between two normal floats is 29 low bits of 1 followed by zeros; a result too
    // small to be a normal float has its midpoints elsewhere and goes the long way too.
    if bits & 0x1FFF_FFFF != 0x1000_0000 && sum.abs() >= 1.1754943508222875e-38 {
        return sum as f32;
    }
    rounded_once(product, addend, sum)
}

/// Round to odd in the double, which a later rounding to fewer bits cannot be fooled by.
#[cold]
fn rounded_once(product: f64, addend: f64, sum: f64) -> f32 {
    let from_product = sum - addend;
    let error = (product - from_product) + (addend - (sum - from_product));
    let bits = sum.to_bits();
    if error == 0.0 || bits & 1 == 1 {
        return sum as f32;
    }
    let outward = (error > 0.0) == (sum > 0.0);
    f64::from_bits(if outward { bits + 1 } else { bits - 1 }) as f32
}

/// Outputs whose [`fused`] sums are taken side by side, and the terms whose weights are laid side by
/// side for them at a time.
const LANES: usize = 8;
const RUN: usize = 32;

/// The weights of a [`RUN`] of terms, those of [`LANES`] outputs side by side.
type Beside = [[f32; LANES]; RUN];

/// For each of up to [`LANES`] `outputs`, `values` times its weights added to `sums` with [`fused`],
/// one term after the other. An output's weights are `size` of `weight`, and a value comes with the
/// place of its own among them. The lanes past the last output are not to be read.
///
/// Every lane takes the way through doubles, without asking at each term whether it may. A lane that
/// met a midpoint, or a sum too small for that way, is summed again from the start.
#[inline(never)]
fn chain(
    start: [f32; LANES],
    values: &[(u32, f32)],
    (weight, size): (&[f32], usize),
    outputs: &[usize],
    beside: &mut Beside,
) -> [f32; LANES] {
    let of = |output: usize| &weight[output * size..][..size];
    let mut sums = start;
    let mut doubtful = [0u32; LANES];
    for values in values.chunks(RUN) {
        for (lane, output) in outputs.iter().enumerate() {
            let weights = of(*output);
            for (beside, (at, _)) in beside.iter_mut().zip(values) {
                beside[lane] = weights[*at as usize];
            }
        }
        for (weights, (_, value)) in beside.iter().zip(values) {
            let mut wide = [0f64; LANES];
            for ((wide, weight), sum) in wide.iter_mut().zip(weights).zip(&sums) {
                *wide = f64::from(*weight) * f64::from(*value) + f64::from(*sum);
            }
            for (sum, wide) in sums.iter_mut().zip(&wide) {
                *sum = *wide as f32;
            }
            for ((sum, wide), doubtful) in sums.iter().zip(&wide).zip(&mut doubtful) {
                let midpoint = (wide.to_bits() as u32) & 0x1FFF_FFFF == 0x1000_0000;
                // A whole word of ones, which a comparison of lanes gives as it is.
                *doubtful |= if midpoint | (sum.abs() <= f32::MIN_POSITIVE) {
                    !0
                } else {
                    0
                };
            }
        }
    }
    for (lane, output) in outputs.iter().enumerate() {
        if doubtful[lane] != 0 {
            let weights = of(*output);
            sums[lane] = (values.iter()).fold(start[lane], |sum, (at, value)| {
                fused(weights[*at as usize], *value, sum)
            });
        }
    }
    sums
}

/// The shape of an NCHW tensor.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Shape {
    pub batch: usize,
    pub channels: usize,
    pub height: usize,
    pub width: usize,
}

impl Shape {
    pub fn len(&self) -> usize {
        self.batch * self.channels * self.height * self.width
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

/// A convolution's weights, `(output channels, input channels, height, width)`, and its bias.
pub struct ConvWeights<'a> {
    pub outputs: usize,
    pub inputs: usize,
    pub height: usize,
    pub width: usize,
    pub weight: &'a [f32],
    pub bias: &'a [f32],
    /// `brgconv:avx2`, which the 2D model gets, and not `jit:avx2`: from zero with every input
    /// channel at each kernel position, and the bias added at the end. Measured on 4000 positions
    /// of each of its layers, with no difference, by the layer test's first batch.
    pub bias_last: bool,
}

/// [`conv2d_on_host`], or the same sums on the device when `GATK_RS_GPU` asks for it.
pub fn conv2d(src: &[f32], input: Shape, conv: &ConvWeights, threads: usize) -> (Vec<f32>, Shape) {
    match conv2d_on_device(src, input, conv) {
        Some(dst) => (dst, output_shape(input, conv)),
        None => conv2d_on_host(src, input, conv, threads),
    }
}

fn output_shape(input: Shape, conv: &ConvWeights) -> Shape {
    Shape {
        batch: input.batch,
        channels: conv.outputs,
        height: input.height + 1 - conv.height,
        width: input.width + 1 - conv.width,
    }
}

/// Input channels per block of a sum: oneDNN's 8, or all of them for its flat first convolution
/// and for `brgconv`.
fn block(conv: &ConvWeights) -> usize {
    if conv.inputs < 8 || conv.bias_last {
        conv.inputs
    } else {
        8
    }
}

/// The convolution as the device kernel is told it.
fn kernel_shape(input: Shape, conv: &ConvWeights) -> gatk_engine::gpu::ConvShape {
    // The kernel strides the image and the weights by the same channel count.
    assert_eq!(input.channels, conv.inputs);
    gatk_engine::gpu::ConvShape {
        batch: input.batch,
        inputs: input.channels,
        height: input.height,
        width: input.width,
        outputs: conv.outputs,
        kernel_height: conv.height,
        kernel_width: conv.width,
        block: block(conv),
        bias_last: conv.bias_last,
        padded: !conv.inputs.is_multiple_of(block(conv)),
    }
}

/// [`conv2d_on_host`]'s sums in `crates/gatk-engine/src/gpu/kernels.metal`, or `None` when the
/// device path is not taken.
pub fn conv2d_on_device(src: &[f32], input: Shape, conv: &ConvWeights) -> Option<Vec<f32>> {
    gatk_engine::gpu::conv2d_fused(src, conv.weight, conv.bias, &kernel_shape(input, conv))
}

/// [`conv2d_on_device`]'s kernel as `crates/gatk-gpu-kernels` writes it, run on the host: the
/// source of the CUDA device's PTX, for the test that holds it to [`conv2d_on_host`] with no
/// device. The tool never calls this.
#[doc(hidden)]
pub fn conv2d_on_host_kernels(src: &[f32], input: Shape, conv: &ConvWeights) -> Vec<f32> {
    gatk_engine::gpu::kernels_on_host::conv2d_fused(
        src,
        conv.weight,
        conv.bias,
        &kernel_shape(input, conv),
    )
}

/// `jit_avx2_convolution_fwd_t` on a NCHW tensor, stride 1 and no padding.
///
/// The blocks are of 8 input channels unless there are fewer than 8 in all, which is oneDNN's flat
/// first convolution. A partial last block is padded with zeros in both the input and the weights,
/// which leaves every sum where it was except a negative zero. The threads share out images and not
/// terms, so no accumulator is ever split: this is the same number of threads as the reference has or
/// not, and the bits do not care.
pub fn conv2d_on_host(
    src: &[f32],
    input: Shape,
    conv: &ConvWeights,
    threads: usize,
) -> (Vec<f32>, Shape) {
    convolve(src, input, conv, threads, false)
}

/// [`conv2d`] and then [`relu`], which on the host is far less work than the two.
pub fn conv2d_relu(
    src: &[f32],
    input: Shape,
    conv: &ConvWeights,
    threads: usize,
) -> (Vec<f32>, Shape) {
    match conv2d_on_device(src, input, conv) {
        Some(mut dst) => {
            relu(&mut dst);
            (dst, output_shape(input, conv))
        }
        None => convolve(src, input, conv, threads, true),
    }
}

/// The reference's sums, each taken only where that can be seen:
///
/// * A term whose value is zero is left out, since adding it moves no sum. Past a `ReLU` that is
///   half of the terms and more.
/// * Windows with the same values have the same sums, which are taken for the first of them. The
///   variants of a batch share reference, and the empty rows of a pileup are all alike.
/// * Of a `rectified` sum that ends below zero nothing else is seen. A plain sum tells that, one
///   multiplication and one addition to a term: see [`Sums::ends_below`].
fn convolve(
    src: &[f32],
    input: Shape,
    conv: &ConvWeights,
    threads: usize,
    rectified: bool,
) -> (Vec<f32>, Shape) {
    let out = output_shape(input, conv);
    let plane = out.height * out.width;
    let mut dst = vec![0f32; out.len()];
    let sums = Sums::of(input, conv, rectified);
    let first = first_alike(src, input, conv);
    let images = src.chunks(input.channels * input.height * input.width);
    let slabs: Vec<_> = images.zip(dst.chunks_mut(conv.outputs * plane)).collect();
    run_over(slabs, threads, &|image, (src, planes)| {
        let windows: Vec<usize> = (0..plane)
            .filter(|at| first[image * plane + at] == image * plane + at)
            .collect();
        sums.of_windows(src, input, &windows, planes);
    });
    let place = |at: usize| at / plane * conv.outputs * plane + at % plane;
    for (at, first) in first.into_iter().enumerate() {
        if first != at {
            let (from, to) = (place(first), place(at));
            for output in (0..conv.outputs * plane).step_by(plane) {
                dst[to + output] = dst[from + output];
            }
        }
    }
    (dst, out)
}

/// For each window of the batch, the first one that holds the same values.
fn first_alike(src: &[f32], input: Shape, conv: &ConvWeights) -> Vec<usize> {
    // The places of the input first, by the values of their channels, and then the windows, by the
    // places under them.
    let span = input.height * input.width;
    let mut hashes = vec![0; input.batch * span];
    let images = src.chunks(input.channels * span);
    for (image, hashes) in images.zip(hashes.chunks_mut(span)) {
        for values in image.chunks(span) {
            for (hash, value) in hashes.iter_mut().zip(values) {
                *hash = mixed(*hash, value.to_bits() as usize);
            }
        }
    }
    let value = |at: usize, c: usize| src[(at / span * input.channels + c) * span + at % span];
    let places = first_equal(&hashes, |a, b| {
        (0..input.channels).all(|c| value(a, c).to_bits() == value(b, c).to_bits())
    });
    let out = output_shape(input, conv);
    let plane = out.height * out.width;
    let under = |at: usize| {
        let (y, x) = (at % plane / out.width, at % out.width);
        let corner = at / plane * span + y * input.width + x;
        let rows = (0..conv.height).map(move |ky| corner + ky * input.width);
        rows.flat_map(|row| &places[row..row + conv.width])
    };
    let hashes: Vec<u64> = (0..input.batch * plane)
        .map(|at| under(at).fold(0, |hash, place| mixed(hash, *place)))
        .collect();
    first_equal(&hashes, |a, b| under(a).eq(under(b)))
}

/// `FxHasher`'s step.
fn mixed(hash: u64, value: usize) -> u64 {
    (hash.rotate_left(5) ^ value as u64).wrapping_mul(0x517C_C1B7_2722_0A95)
}

/// For each item the first one with its hash, unless the two are not the `same`.
fn first_equal(hashes: &[u64], same: impl Fn(usize, usize) -> bool) -> Vec<usize> {
    let mut seen = std::collections::HashMap::new();
    (hashes.iter().enumerate())
        .map(|(at, hash)| {
            let first = *seen.entry(*hash).or_insert(at);
            if first == at || same(first, at) {
                first
            } else {
                at
            }
        })
        .collect()
}

/// Outputs whose plain sums are taken side by side.
const PLAIN: usize = 32;

/// Windows taken through a group of weights before the next group, so that neither the weights nor
/// the windows leave the second cache.
const WINDOWS: usize = 16;

/// A convolution ready to be taken over its windows.
struct Sums<'a> {
    conv: &'a ConvWeights<'a>,
    rectified: bool,
    /// Every term of a sum in the order it is taken in: where its value is, from the first value
    /// under the window, and where its weight is, from the output's first.
    terms: Vec<(usize, u32)>,
    /// The weights again, those of [`PLAIN`] outputs side by side.
    weights: Vec<[f32; PLAIN]>,
    /// The length of each output's weights as a vector.
    lengths: Vec<f32>,
}

/// What a window holds.
#[derive(Default)]
struct Window {
    /// The values that are not zero, each with the place of its weight.
    values: Vec<(u32, f32)>,
    /// Their length as a vector.
    length: f32,
    /// Whether all of them are one, as a base's is. No product is rounded then.
    ones: bool,
    /// The outputs whose sum has yet to be the reference's.
    left: Vec<usize>,
}

impl Window {
    fn take(&mut self, image: &[f32], terms: &[(usize, u32)]) {
        self.values.resize(terms.len(), (0, 0.0));
        let mut kept = 0;
        for (place, weight) in terms {
            let value = image[*place];
            self.values[kept] = (*weight, value);
            kept += usize::from(value != 0.0);
        }
        self.values.truncate(kept);
        self.length = length(self.values.iter().map(|(_, value)| value));
        self.ones = self.values.iter().all(|(_, value)| *value == 1.0);
        self.left.clear();
    }
}

fn length<'a>(values: impl Iterator<Item = &'a f32>) -> f32 {
    values.map(|value| value * value).sum::<f32>().sqrt()
}

impl<'a> Sums<'a> {
    fn of(input: Shape, conv: &'a ConvWeights, rectified: bool) -> Self {
        let (span, span_w) = (input.height * input.width, conv.height * conv.width);
        let mut terms = Vec::new();
        for first in (0..conv.inputs).step_by(block(conv)) {
            for ky in 0..conv.height {
                for kx in 0..conv.width {
                    for c in first..(first + block(conv)).min(conv.inputs) {
                        let weight = c * span_w + ky * conv.width + kx;
                        terms.push((c * span + ky * input.width + kx, weight as u32));
                    }
                }
            }
        }
        let size = terms.len();
        let mut weights = vec![[0f32; PLAIN]; conv.outputs.div_ceil(PLAIN) * size];
        for (output, own) in conv.weight.chunks(size).enumerate() {
            for (beside, weight) in weights[output / PLAIN * size..].iter_mut().zip(own) {
                beside[output % PLAIN] = *weight;
            }
        }
        Sums {
            conv,
            rectified,
            terms,
            weights,
            lengths: (conv.weight.chunks(size))
                .map(|own| length(own.iter()))
                .collect(),
        }
    }

    /// The sums of one image's `windows`, each put in its place in every output's plane.
    fn of_windows(&self, image: &[f32], input: Shape, windows: &[usize], planes: &mut [f32]) {
        let (conv, size) = (self.conv, self.terms.len());
        let width = input.width + 1 - conv.width;
        let plane = (input.height + 1 - conv.height) * width;
        let mut put = |output: usize, at: usize, sum: f32| {
            let below = self.rectified && sum <= 0.0;
            planes[output * plane + at] = if below { 0.0 } else { sum };
        };
        let mut held: [Window; WINDOWS] = Default::default();
        let mut beside = Beside::default();
        for windows in windows.chunks(WINDOWS) {
            for (window, at) in held.iter_mut().zip(windows) {
                window.take(&image[at / width * input.width + at % width..], &self.terms);
            }
            for (group, weights) in self.weights.chunks(size).enumerate() {
                let outputs = group * PLAIN..((group + 1) * PLAIN).min(conv.outputs);
                for (window, at) in held.iter_mut().zip(windows) {
                    let mut sums = [0f32; PLAIN];
                    for (sum, output) in sums.iter_mut().zip(outputs.clone()) {
                        *sum = self.start(output);
                    }
                    add_plain(&mut sums, &window.values, weights);
                    for (sum, output) in sums.into_iter().zip(outputs.clone()) {
                        let sum = self.end(output, sum);
                        if window.ones {
                            put(output, *at, sum);
                        } else if !(self.rectified && self.ends_below(output, window.length, sum)) {
                            window.left.push(output);
                        }
                    }
                }
            }
            for (window, at) in held.iter().zip(windows) {
                for outputs in window.left.chunks(LANES) {
                    let mut start = [0f32; LANES];
                    for (start, output) in start.iter_mut().zip(outputs) {
                        *start = self.start(*output);
                    }
                    let weight = (conv.weight, size);
                    let sums = chain(start, &window.values, weight, outputs, &mut beside);
                    for (output, sum) in outputs.iter().zip(sums) {
                        put(*output, *at, self.end(*output, sum));
                    }
                }
            }
        }
    }

    /// What an output's sum starts from.
    fn start(&self, output: usize) -> f32 {
        if self.conv.bias_last {
            0.0
        } else {
            self.conv.bias[output]
        }
    }

    /// What is still added after the last term.
    fn end(&self, output: usize, mut sum: f32) -> f32 {
        if !self.conv.inputs.is_multiple_of(block(self.conv)) {
            sum += 0.0;
        }
        if self.conv.bias_last {
            sum += self.conv.bias[output];
        }
        sum
    }

    /// Whether the reference's sum is zero or less, going by the `plain` one.
    ///
    /// With `n` terms either sum is made of `n` products and as many additions, none of which moves
    /// it by more than half a unit in the last place. So it is within `(n + 2) * 2^-24` of the exact
    /// sum, relative to the magnitudes of all the terms together, and those come to no more than the
    /// product of the two vectors' lengths. The margin is for the rounding of the lengths and of this
    /// comparison, and `MIN_POSITIVE` for products too small for an error in proportion.
    fn ends_below(&self, output: usize, length: f32, plain: f32) -> bool {
        let slack = 1.01 * (self.terms.len() + 16) as f32 * f32::EPSILON;
        let terms = self.conv.bias[output].abs() + self.lengths[output] * length;
        plain + (slack * terms + f32::MIN_POSITIVE) <= 0.0
    }
}

/// `values` times the weights of [`PLAIN`] outputs added to `sums`, products and sums both rounded.
#[inline(never)]
fn add_plain(sums: &mut [f32; PLAIN], values: &[(u32, f32)], weights: &[[f32; PLAIN]]) {
    let mut held = *sums;
    for (at, value) in values {
        for (sum, weight) in held.iter_mut().zip(&weights[*at as usize]) {
            *sum += weight * value;
        }
    }
    *sums = held;
}

/// Hand each piece to a thread as one comes free, without any sharing between them.
fn run_over<T: Send>(items: Vec<T>, threads: usize, work: &(dyn Fn(usize, T) + Sync)) {
    let threads = threads.min(items.len());
    let items = std::sync::Mutex::new(items.into_iter().enumerate());
    let next = || items.lock().expect("no thread panics with it").next();
    let run = || {
        while let Some((at, item)) = next() {
            work(at, item);
        }
    };
    if threads < 2 {
        return run();
    }
    std::thread::scope(|scope| {
        for _ in 0..threads {
            scope.spawn(run);
        }
    });
}

/// `clamp_min(0)`: what `ReLU` does, and a NaN stays one.
pub fn relu(values: &mut [f32]) {
    for value in values {
        if *value <= 0.0 {
            *value = 0.0;
        }
    }
}

/// `MaxPool2d` with a stride equal to its height and a width of one.
pub fn max_pool_height(src: &[f32], input: Shape, height: usize) -> (Vec<f32>, Shape) {
    let out = Shape {
        height: input.height / height,
        ..input
    };
    let mut dst = vec![0f32; out.len()];
    for b in 0..input.batch {
        for c in 0..input.channels {
            let image = (b * input.channels + c) * input.height * input.width;
            let target = (b * out.channels + c) * out.height * out.width;
            for y in 0..out.height {
                for x in 0..out.width {
                    let mut best = src[image + (y * height) * input.width + x];
                    for k in 1..height {
                        let value = src[image + (y * height + k) * input.width + x];
                        // The kernel's `(val > maxval) || isnan(val)`.
                        if value > best || value.is_nan() {
                            best = value;
                        }
                    }
                    dst[target + y * out.width + x] = best;
                }
            }
        }
    }
    (dst, out)
}

/// A batch norm's parameters, in evaluation mode.
pub struct BatchNorm<'a> {
    pub weight: &'a [f32],
    pub bias: &'a [f32],
    pub mean: &'a [f32],
    pub var: &'a [f32],
    pub eps: f64,
}

/// `batch_norm_cpu_contiguous_impl`.
pub fn batch_norm(src: &[f32], parameters: &BatchNorm) -> Vec<f32> {
    let channels = parameters.weight.len();
    let eps = parameters.eps as f32;
    let terms: Vec<(f32, f32)> = (0..channels)
        .map(|c| {
            let invstd = 1.0 / (parameters.var[c] + eps).sqrt();
            let alpha = invstd * parameters.weight[c];
            (alpha, fused(-parameters.mean[c], alpha, parameters.bias[c]))
        })
        .collect();
    src.chunks(channels)
        .flat_map(|row| {
            row.iter()
                .zip(&terms)
                .map(|(x, (alpha, beta))| fused(*x, *alpha, *beta))
                .collect::<Vec<_>>()
        })
        .collect()
}

/// How MKL's `SGEMM` sums the terms of one output within one block of `K`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Terms {
    /// One accumulator, in order.
    Chain,
    /// One accumulator for the even terms and one for the odd, added together, and a term left
    /// over when there is an odd number of them goes on afterwards.
    EvenOdd,
}

/// `SGEMM`'s block of `K`.
pub const GEMM_BLOCK: usize = 256;

/// How much of the `remaining` of `K` the next block takes: a whole block while two would still
/// fit, half of what is left when one and a bit are, so the tail is never one long and one short.
fn gemm_block(remaining: usize) -> usize {
    if remaining >= 2 * GEMM_BLOCK {
        GEMM_BLOCK
    } else if remaining > GEMM_BLOCK {
        remaining.div_ceil(2)
    } else {
        remaining
    }
}

/// `Linear` on `(batch, K)`: `at::addmm(bias, input, weight.t())`, so `SGEMM` with `M` outputs, `N`
/// rows of the batch and `beta` 1 over a copy of the bias. `terms(output, row)` is which sum that
/// position gets, which is a property of `M`, `N` and `K` only.
pub fn linear(
    src: &[f32],
    weight: &[f32],
    bias: &[f32],
    terms: &(dyn Fn(usize, usize) -> Terms + Sync),
    threads: usize,
) -> Vec<f32> {
    let outputs = bias.len();
    let k = weight.len() / outputs;
    let batch = src.len() / k;
    let mut dst = vec![0f32; batch * outputs];
    let each_row = |row: usize, out: &mut [f32]| {
        let column = &src[row * k..(row + 1) * k];
        let mut beside = Beside::default();
        for kind in [Terms::Chain, Terms::EvenOdd] {
            let alike: Vec<usize> = (0..outputs).filter(|o| terms(*o, row) == kind).collect();
            for alike in alike.chunks(LANES) {
                // A value of zero moves no sum here either.
                let mut add = |sums: [f32; LANES], terms: &mut dyn Iterator<Item = usize>| {
                    let values: Vec<(u32, f32)> = terms
                        .map(|t| (t as u32, column[t]))
                        .filter(|(_, value)| *value != 0.0)
                        .collect();
                    chain(sums, &values, (weight, k), alike, &mut beside)
                };
                for o in alike {
                    out[*o] = bias[*o];
                }
                let mut start = 0;
                while start < k {
                    let end = start + gemm_block(k - start);
                    let paired = match kind {
                        Terms::Chain => start,
                        Terms::EvenOdd => end - (end - start) % 2,
                    };
                    let mut sums = add([0.0; LANES], &mut (start..paired).step_by(2));
                    let odd = add([0.0; LANES], &mut (start + 1..paired).step_by(2));
                    for (sum, odd) in sums.iter_mut().zip(odd) {
                        *sum += odd;
                    }
                    let block = add(sums, &mut (paired..end));
                    for (o, block) in alike.iter().zip(block) {
                        out[*o] += block;
                    }
                    start = end;
                }
            }
        }
    };
    let chunks: Vec<&mut [f32]> = dst.chunks_mut(outputs).collect();
    run_over(chunks, threads, &each_row);
    dst
}

/// SLEEF's `xexpf`, on one lane of the AVX2 build, where `vmla` is `vfmadd`.
#[allow(clippy::excessive_precision, clippy::approx_constant)]
pub fn sleef_expf(d: f32) -> f32 {
    const R_LN2: f32 = 1.442_695_040_888_963_4;
    const L2U: f32 = 0.693_145_751_953_125;
    const L2L: f32 = 1.428_606_765_330_187_0e-6;
    // `vrint_vi2_vf`, `_mm256_cvtps_epi32`: to nearest, ties to even.
    let q = (d * R_LN2).round_ties_even();
    let integer = q as i32;
    let mut s = fused(q, -L2U, d);
    s = fused(q, -L2L, s);
    let mut u = 0.000_198_527_62_f32;
    u = fused(u, s, 0.001_393_043_6);
    u = fused(u, s, 0.008_333_361);
    u = fused(u, s, 0.041_666_485);
    u = fused(u, s, 0.166_666_67);
    u = fused(u, s, 0.5);
    u = 1.0 + fused(s * s, u, s);
    // `vldexp2`: two multiplications by powers of two, so a subnormal rounds in the second.
    let half = integer >> 1;
    u = u * power_of_two(half) * power_of_two(integer - half);
    if d < -104.0 {
        return 0.0;
    }
    if d > 100.0 {
        return f32::INFINITY;
    }
    u
}

/// `vpow2i`.
fn power_of_two(exponent: i32) -> f32 {
    f32::from_bits(((exponent.wrapping_add(0x7f)) as u32) << 23)
}

/// `_vec_softmax_lastdim` over four outputs.
pub fn softmax(logits: &[f32]) -> Vec<f32> {
    let mut out = Vec::with_capacity(logits.len());
    for row in logits.chunks(4) {
        let mut most = row[0];
        for value in &row[1..] {
            // `vec::maximum`: a NaN wins.
            if most.is_nan() || value.is_nan() {
                most = f32::NAN;
            } else if *value > most {
                most = *value;
            }
        }
        let exps: Vec<f32> = row.iter().map(|x| sleef_expf(*x - most)).collect();
        let sum = exps[0] + exps[1] + exps[2] + exps[3];
        let inverse = 1.0 / sum;
        out.extend(exps.iter().map(|x| *x * inverse));
    }
    out
}

/// `VariantLabel`.
const NOT_SNP: usize = 0;
const NOT_INDEL: usize = 1;
const SNP: usize = 2;
const INDEL: usize = 3;

/// `torch.log`, which is MKL's `vsLn` at `VML_HA`. Its source is not public and its table is not
/// reproduced: this is the correctly rounded log of the double, rounded to a float, and the distance
/// from the reference is what `docs/nvscorevariants.md` measures.
fn log(value: f32) -> f32 {
    if value.is_nan() {
        return value;
    }
    jmath::math::log(f64::from(value)) as f32
}

/// `predictions_to_score`, on the softmax and the encoded `VariantType`.
pub fn scores(probabilities: &[f32], types: &[i64]) -> Vec<f32> {
    const EPS: f32 = 1e-7;
    probabilities
        .chunks(4)
        .zip(types)
        .map(|(p, kind)| {
            let snp = log(EPS + p[SNP] / (p[NOT_SNP] + EPS));
            let indel = log(EPS + p[INDEL] / (p[NOT_INDEL] + EPS));
            match kind {
                0 => snp,
                1 => indel,
                // `torch.maximum`, where a NaN wins.
                _ if snp.is_nan() || indel.is_nan() => f32::NAN,
                _ => {
                    if indel > snp {
                        indel
                    } else {
                        snp
                    }
                }
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// What the layers are tried on: floats of either sign over twenty binades, so that every sum
    /// rounds, the same with zeros for the negative ones, ones between zeros, and small numbers,
    /// whose sums fall on midpoints.
    fn values(kind: usize, length: usize) -> Vec<f32> {
        let mut state = 1u32;
        let mut next = || {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            state
        };
        let mut float = || {
            let bits = next();
            let float = f32::from_bits((bits & 0x807F_FFFF) | ((110 + (bits >> 23) % 20) << 23));
            match kind {
                0 => float,
                1 => float.max(0.0),
                2 => f32::from((bits >> 24) % 4 == 0),
                _ => ((bits >> 24) % 4) as f32,
            }
        };
        (0..length).map(|_| float()).collect()
    }

    /// The sum of each window taken one term at a time with [`fused`], the way the layer dumps were
    /// first matched.
    fn software_sums(src: &[f32], input: Shape, conv: &ConvWeights) -> Vec<f32> {
        let out = output_shape(input, conv);
        let (plane, span_w) = (out.height * out.width, conv.height * conv.width);
        let sum = |at: usize| {
            let (slab, y, x) = (at / plane, at % plane / out.width, at % out.width);
            let (image, output) = (slab / conv.outputs, slab % conv.outputs);
            let mut sum = if conv.bias_last {
                0.0
            } else {
                conv.bias[output]
            };
            for first in (0..conv.inputs).step_by(block(conv)) {
                for k in 0..span_w {
                    for c in first..(first + block(conv)).min(conv.inputs) {
                        let row = (image * conv.inputs + c) * input.height + y + k / conv.width;
                        let weight = conv.weight[(output * conv.inputs + c) * span_w + k];
                        sum = fused(src[row * input.width + x + k % conv.width], weight, sum);
                    }
                }
            }
            sum + if conv.bias_last {
                conv.bias[output]
            } else {
                0.0
            }
        };
        (0..out.len()).map(sum).collect()
    }

    fn bits(values: &[f32]) -> Vec<u32> {
        values.iter().map(|value| value.to_bits()).collect()
    }

    /// Sums a hair under the midpoint of two floats, which a double cannot tell from it, one of them
    /// among the numbers too small to have all their digits.
    #[test]
    fn a_lane_at_a_midpoint_is_summed_again() {
        let two = |exponent: i32| f64::from_bits(((1023 + exponent) as u64) << 52) as f32;
        let (over, under) = (1.0 + two(-18), 1.0 - two(-18));
        for (start, value, weight) in [
            (1.0 + two(-23), over, under * two(-24)),
            (two(-130) + two(-149), over * two(-75), under * two(-75)),
        ] {
            let double = f64::from(value) * f64::from(weight) + f64::from(start);
            assert_ne!(double as f32, start);
            assert_eq!(fused(value, weight, start), start);
            let outputs: Vec<usize> = (0..LANES).collect();
            let weights = (&[weight; LANES][..], 1);
            let mut beside = Beside::default();
            let sums = chain(
                [start; LANES],
                &[(0, value)],
                weights,
                &outputs,
                &mut beside,
            );
            assert_eq!(sums, [start; LANES]);
        }
    }

    #[test]
    fn items_of_one_hash_are_told_apart() {
        let items = [7, 7, 8, 7];
        assert_eq!(
            first_equal(&[0; 4], |a, b| items[a] == items[b]),
            [0, 0, 2, 0]
        );
    }

    /// Whole and partial blocks, both orders of the bias, outputs left over from the lanes, and
    /// windows seen before, since the second image is the first one a place further.
    #[test]
    fn convolutions_have_the_bits_of_the_software_sum() {
        for (inputs, height, width, bias_last) in [
            (4, 1, 20, false),
            (16, 1, 40, false),
            (11, 2, 30, false),
            (15, 5, 20, true),
            (3, 4, 9, true),
        ] {
            for kind in 0..4 {
                let input = Shape {
                    batch: 2,
                    channels: inputs,
                    height,
                    width,
                };
                let mut src = values(kind, input.len());
                let (one, other) = src.split_at_mut(input.len() / 2);
                for (one, other) in one.chunks(width).zip(other.chunks_mut(width)) {
                    other[..width - 1].copy_from_slice(&one[1..]);
                }
                let outputs = PLAIN + 3;
                let (span_y, span_x) = (height.min(3), 5);
                let weight = values(0, outputs * inputs * span_y * span_x);
                let mut conv = ConvWeights {
                    outputs,
                    inputs,
                    height: span_y,
                    width: span_x,
                    weight: &weight,
                    bias: &vec![0.0; outputs],
                    bias_last,
                };
                // Of each output one window ends as near to zero as the rounding lets it.
                let sums = software_sums(&src, input, &conv);
                let plane = sums.len() / 2 / outputs;
                let bias: Vec<f32> = (0..outputs).map(|o| -sums[o * plane + o % plane]).collect();
                conv.bias = &bias;
                let mut sums = software_sums(&src, input, &conv);
                let (exact, _) = conv2d_on_host(&src, input, &conv, 2);
                assert_eq!(bits(&exact), bits(&sums), "{input:?} {kind}");
                relu(&mut sums);
                let (rectified, _) = convolve(&src, input, &conv, 2, true);
                assert_eq!(bits(&rectified), bits(&sums), "{input:?} {kind}");
            }
        }
    }

    #[test]
    fn dense_layers_have_the_bits_of_the_software_sum() {
        let batch = 9;
        for (outputs, k) in [(40, 7), (24, 2 * GEMM_BLOCK + 1), (4, GEMM_BLOCK + 90)] {
            for kind in 0..4 {
                let src = values(kind, batch * k);
                let weight = values(0, outputs * k);
                let bias = values(0, outputs);
                let terms = |output: usize, row: usize| match (output + row) % 3 {
                    0 => Terms::EvenOdd,
                    _ => Terms::Chain,
                };
                let sums = linear(&src, &weight, &bias, &terms, 2);
                for (at, value) in sums.iter().enumerate() {
                    let (row, output) = (at / outputs, at % outputs);
                    let (values, weights) = (&src[row * k..][..k], &weight[output * k..][..k]);
                    let (mut sum, mut start) = (bias[output], 0);
                    while start < k {
                        let end = start + gemm_block(k - start);
                        let paired = match terms(output, row) {
                            Terms::Chain => start,
                            Terms::EvenOdd => end - (end - start) % 2,
                        };
                        let mut halves = [0f32; 2];
                        for t in start..paired {
                            let half = &mut halves[(t - start) % 2];
                            *half = fused(weights[t], values[t], *half);
                        }
                        let mut block = halves[0] + halves[1];
                        for t in paired..end {
                            block = fused(weights[t], values[t], block);
                        }
                        sum += block;
                        start = end;
                    }
                    assert_eq!(value.to_bits(), sum.to_bits(), "{outputs} {k} {kind} {at}");
                }
            }
        }
    }
}
