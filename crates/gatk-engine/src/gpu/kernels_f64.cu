// The CUDA backend's PairHMM on the card's own binary64 unit (class `float-pinned`,
// docs/gpu/eligibility.md), where kernels.cu emulates binary64 in integers for Apple GPUs, which
// have none. Hand-written, CUDA only; kernels.cu stays what tools/gpu/metal_to_cuda.py derives.
//
// How it meets the rule:
// - every operation is `__dadd_rn` or `__dmul_rn`: IEEE 754 binary64, round to nearest-even,
//   subnormals kept (only binary32 is ever flushed on NVIDIA), and never contracted into a fused
//   multiply-add, whatever the compiler's flags (NVRTC also gets --fmad=false, cuda.rs);
// - the operations and their order are pair_hmm's in kernels.cu, which are the CPU path's
//   (crates/gatk-engine/src/pair_hmm.rs), one read/haplotype pair per thread, so no reduction
//   crosses threads and the last-row sum runs left to right;
// - nothing transcendental: the host takes the logarithm, as for the integer kernel.
// A NaN's bits are the card's, not the host's; PairHMM refuses a NaN likelihood, and tests/gpu.rs
// holds a NaN only to being a NaN, as it does for the integer kernel.
//
// The rows are laid out column-major across the launch (`[word][pair]`): the threads of a warp
// work on neighbouring pairs at the same column, so their loads and stores coalesce.

typedef unsigned int uint;
typedef unsigned char uchar;

struct PairJob {
    uint read;
    uint haplotype;
};

// a + b (`operation` 0) or a * b (1), so tests/gpu.rs holds this unit to the host's.
extern "C" __global__ void f64_ops_native(const double *a,
                                          const double *b,
                                          double *out,
                                          uint operation,
                                          uint count) {
    uint id = blockIdx.x * blockDim.x + threadIdx.x;
    if (id >= count) return;
    out[id] = operation == 0 ? __dadd_rn(a[id], b[id]) : __dmul_rn(a[id], b[id]);
}

// kernels.cu's pair_hmm, operation for operation, on doubles. `row` is the words per row (the
// longest haplotype plus one) and word w of pair `id` is at scratch[w * job_count + id].
extern "C" __global__ void pair_hmm_native(const uchar *read_bases,
                                           const uint2 *read_spans,
                                           const double *read_rows,
                                           const uchar *haplotype_bases,
                                           const uint2 *haplotype_spans,
                                           const double *haplotype_initial,
                                           const PairJob *jobs,
                                           double *scratch,
                                           double *out,
                                           uint job_count,
                                           uint row) {
    uint id = blockIdx.x * blockDim.x + threadIdx.x;
    if (id >= job_count) return;
    PairJob job = jobs[id];
    uint2 read = read_spans[job.read];
    uint2 haplotype = haplotype_spans[job.haplotype];
    uint width = haplotype.y + 1;
    size_t pitch = job_count;
    double *m = scratch + id;
    double *ins = m + size_t(row) * pitch;
    double *del = ins + size_t(row) * pitch;
    double initial = haplotype_initial[job.haplotype];
    for (uint j = 0; j < width; j++) {
        m[j * pitch] = 0.0;
        ins[j * pitch] = 0.0;
        del[j * pitch] = initial;
    }
    for (uint i = 0; i < read.y; i++) {
        const double *t = read_rows + size_t(read.x + i) * 8;
        double t0 = t[0], t1 = t[1], t2 = t[2], t3 = t[3], t4 = t[4], t5 = t[5];
        double match = t[6], mismatch = t[7];
        uchar read_base = read_bases[read.x + i];
        double diagonal_m = m[0], diagonal_i = ins[0], diagonal_d = del[0];
        m[0] = 0.0;
        ins[0] = 0.0;
        del[0] = 0.0;
        double left_m = 0.0, left_d = 0.0;
        for (uint j = 1; j < width; j++) {
            uchar haplotype_base = haplotype_bases[haplotype.x + j - 1];
            bool same = read_base == haplotype_base || read_base == 'N' || haplotype_base == 'N';
            double prior = same ? match : mismatch;
            size_t at = j * pitch;
            double up_m = m[at], up_i = ins[at], up_d = del[at];
            double next_m = __dmul_rn(
                prior,
                __dadd_rn(__dadd_rn(__dmul_rn(diagonal_m, t0), __dmul_rn(diagonal_i, t1)),
                          __dmul_rn(diagonal_d, t1)));
            double next_i = __dadd_rn(__dmul_rn(up_m, t2), __dmul_rn(up_i, t3));
            double next_d = __dadd_rn(__dmul_rn(left_m, t4), __dmul_rn(left_d, t5));
            m[at] = next_m;
            ins[at] = next_i;
            del[at] = next_d;
            diagonal_m = up_m;
            diagonal_i = up_i;
            diagonal_d = up_d;
            left_m = next_m;
            left_d = next_d;
        }
    }
    double total = 0.0;
    for (uint j = 1; j < width; j++) total = __dadd_rn(total, __dadd_rn(m[j * pitch], ins[j * pitch]));
    out[id] = total;
}
