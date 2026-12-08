// GATK's native PairHMM (Intel GKL 0.9.1's VectorLoglessPairHMM) on a CUDA card, class
// `float-pinned` (docs/gpu/eligibility.md). A transcription, cell for cell, of the port's
// crates/gatk-engine/src/pairhmm_gkl/mod.rs (`row_cells` and `full_prob`), which is itself held to
// GKL's own library by tests/gkl_pairhmm.rs; one read/haplotype pair per thread.
//
// How it meets the rule:
// - every operation is an explicit IEEE one, round to nearest-even with gradual underflow:
//   `__fmul_rn`/`__fadd_rn` (f32), `__dmul_rn`/`__dadd_rn` (f64), never contracted (and NVRTC gets
//   --fmad=false and no -ftz, cuda.rs);
// - a fused multiply-add (`__fmaf_rn`/`__fma_rn`) exactly where the CPU path fuses: the AVX-512
//   build of GKL, which gcc compiled with four fused multiply-adds per cell. The AVX2 build fuses
//   none, and neither does this kernel's AVX2 instance;
// - x86's flush-to-zero is not the card's: like the port, the matrix runs at twice GKL's value and
//   `flush` zeroes a product under 2·MIN_POSITIVE, which is x86's tininess-after-rounding test;
// - the last-row sums are left folds in column order, M and X apart, as GKL takes them;
// - nothing transcendental: the host takes both logs with the port's glibc ones, picks the pairs
//   to redo in f64 (`MIN_ACCEPTED`), and sends a pair whose doubled matrix ends non-finite to the
//   port's exact path on the CPU.
//
// Inputs, built by the host from the port's own tables, in the kernel's precision T: per read row
// eleven factors, mm, gapm, mx, xx, my, yy and distm for haplotype codes A C T G N; per haplotype
// its codes and `initial / len * 2`. The rows are laid out [word][pair] across the launch.

typedef unsigned int uint;
typedef unsigned char uchar;

struct PairJob {
    uint read;
    uint haplotype;
};

template <typename T> struct Arith;
template <> struct Arith<float> {
    static __device__ inline float mul(float a, float b) { return __fmul_rn(a, b); }
    static __device__ inline float add(float a, float b) { return __fadd_rn(a, b); }
    static __device__ inline float fused(float a, float b, float c) { return __fmaf_rn(a, b, c); }
    static __device__ inline float flush_below() { return 0x1p-125f; } // 2·MIN_POSITIVE
};
template <> struct Arith<double> {
    static __device__ inline double mul(double a, double b) { return __dmul_rn(a, b); }
    static __device__ inline double add(double a, double b) { return __dadd_rn(a, b); }
    static __device__ inline double fused(double a, double b, double c) { return __fma_rn(a, b, c); }
    static __device__ inline double flush_below() { return 0x1p-1021; } // 2·MIN_POSITIVE
};

// x86 FTZ on a value of the doubled matrix (the port's `flush`); a NaN is kept.
template <typename T> __device__ inline T flush(T v) { return v < Arith<T>::flush_below() ? T(0) : v; }

// distm for haplotype code 0..4, by selects so the factors stay in registers.
template <typename T> __device__ inline T pick(const T *f, uchar code) {
    return code == 0 ? f[6] : code == 1 ? f[7] : code == 2 ? f[8] : code == 3 ? f[9] : f[10];
}

// One cell, GKL's operations in GKL's order (the port's `row_cells`).
template <typename T, bool FUSED>
__device__ inline void gkl_cell(T diag_m, T diag_x, T diag_y, T up_m, T up_x, T left_m, T left_y,
                                const T *f, T dist, T &cell_m, T &cell_x, T &cell_y) {
    typedef Arith<T> A;
    T mm = f[0], gapm = f[1], mx = f[2], xx = f[3], my = f[4], yy = f[5];
    if (FUSED) {
        T t = flush(A::mul(diag_m, mm));
        t = flush(A::fused(diag_x, gapm, t));
        t = flush(A::fused(diag_y, gapm, t));
        cell_m = flush(A::mul(t, dist));
        t = flush(A::mul(up_m, mx));
        cell_x = flush(A::fused(up_x, xx, t));
        t = flush(A::mul(left_m, my));
        cell_y = flush(A::fused(left_y, yy, t));
    } else {
        T t = A::add(flush(A::mul(diag_m, mm)), flush(A::mul(diag_x, gapm)));
        t = A::add(t, flush(A::mul(diag_y, gapm)));
        cell_m = flush(A::mul(t, dist));
        cell_x = A::add(flush(A::mul(up_m, mx)), flush(A::mul(up_x, xx)));
        cell_y = A::add(flush(A::mul(left_m, my)), flush(A::mul(left_y, yy)));
    }
}

// The matrix in strips of R read rows held in registers, each strip swept column by column: the
// cells and their operations are the row-by-row order's, only the order cells are visited in
// changes, and no cell reads one not yet computed. Global memory holds one row (the strip's top),
// so a cell costs 6/R loads and stores instead of 6. The last strip folds its bottom row into the
// sums in column order, M and X apart, as GKL does.
template <typename T, bool FUSED, int R>
__device__ void gkl_pair(const uchar *haplotype_codes,
                         const uint2 *haplotype_spans,
                         const T *haplotype_initial,
                         const uint2 *read_spans,
                         const T *read_rows,
                         const PairJob *jobs,
                         T *scratch,
                         T *out,
                         uint job_count,
                         uint row) {
    typedef Arith<T> A;
    uint id = blockIdx.x * blockDim.x + threadIdx.x;
    if (id >= job_count) return;
    PairJob job = jobs[id];
    uint2 read = read_spans[job.read];
    uint2 haplotype = haplotype_spans[job.haplotype];
    uint width = haplotype.y;
    size_t pitch = job_count;
    T *top_m = scratch + id;
    T *top_x = top_m + size_t(row) * pitch;
    T *top_y = top_x + size_t(row) * pitch;
    T initial = haplotype_initial[job.haplotype];
    // Row 0: M = X = 0 and Y = 2^scale / haplen, every column, the doubled matrix.
    for (uint j = 1; j <= width; j++) {
        top_m[j * pitch] = T(0);
        top_x[j * pitch] = T(0);
        top_y[j * pitch] = initial;
    }
    T sum_m = T(0), sum_x = T(0);
    for (uint i0 = 0; i0 < read.y; i0 += R) {
        uint n = min(uint(R), read.y - i0);
        bool last = i0 + n == read.y;
        T f[R][11];
#pragma unroll
        for (int r = 0; r < R; r++)
            if (r < n)
#pragma unroll
                for (int k = 0; k < 11; k++) f[r][k] = read_rows[size_t(read.x + i0 + r) * 11 + k];
        // Column 0: zero below row 0, so the left of every row and the strip's first diagonal.
        T cm[R], cx[R], cy[R];
#pragma unroll
        for (int r = 0; r < R; r++) cm[r] = cx[r] = cy[r] = T(0);
        T prev_m = T(0), prev_x = T(0), prev_y = i0 == 0 ? initial : T(0);
        for (uint j = 1; j <= width; j++) {
            uchar code = haplotype_codes[haplotype.x + j - 1];
            size_t at = j * pitch;
            T dm = prev_m, dx = prev_x, dy = prev_y;
            T um = top_m[at], ux = top_x[at], uy = top_y[at];
            prev_m = um;
            prev_x = ux;
            prev_y = uy;
            T bm = T(0), bx = T(0), by = T(0);
#pragma unroll
            for (int r = 0; r < R; r++) {
                if (r < n) {
                    T om = cm[r], ox = cx[r], oy = cy[r];
                    gkl_cell<T, FUSED>(dm, dx, dy, um, ux, om, oy, f[r], pick(f[r], code), cm[r], cx[r], cy[r]);
                    dm = om;
                    dx = ox;
                    dy = oy;
                    um = cm[r];
                    ux = cx[r];
                    uy = cy[r];
                    bm = cm[r];
                    bx = cx[r];
                    by = cy[r];
                }
            }
            if (last) {
                sum_m = A::add(sum_m, bm);
                sum_x = A::add(sum_x, bx);
            } else {
                top_m[at] = bm;
                top_x[at] = bx;
                top_y[at] = by;
            }
        }
    }
    // Halving the doubled sum is exact: it is 0 or at least 2·MIN_POSITIVE.
    out[id] = A::mul(A::add(sum_m, sum_x), T(0.5));
}

// Rows per strip: what fits in registers beside the eleven factors per row.
#define F32_ROWS 8
#define F64_ROWS 4

// The four instances the host loads: GKL's two x86 builds, f32 then the f64 redo.
extern "C" __global__ void gkl_f32_avx2(const uchar *hc, const uint2 *hs, const float *hi,
        const uint2 *rs, const float *rr, const PairJob *jobs, float *scratch, float *out, uint job_count,
        uint row) {
    gkl_pair<float, false, F32_ROWS>(hc, hs, hi, rs, rr, jobs, scratch, out, job_count, row);
}

extern "C" __global__ void gkl_f32_avx512(const uchar *hc, const uint2 *hs, const float *hi,
        const uint2 *rs, const float *rr, const PairJob *jobs, float *scratch, float *out, uint job_count,
        uint row) {
    gkl_pair<float, true, F32_ROWS>(hc, hs, hi, rs, rr, jobs, scratch, out, job_count, row);
}

extern "C" __global__ void gkl_f64_avx2(const uchar *hc, const uint2 *hs, const double *hi,
        const uint2 *rs, const double *rr, const PairJob *jobs, double *scratch, double *out, uint job_count,
        uint row) {
    gkl_pair<double, false, F64_ROWS>(hc, hs, hi, rs, rr, jobs, scratch, out, job_count, row);
}

extern "C" __global__ void gkl_f64_avx512(const uchar *hc, const uint2 *hs, const double *hi,
        const uint2 *rs, const double *rr, const PairJob *jobs, double *scratch, double *out, uint job_count,
        uint row) {
    gkl_pair<double, true, F64_ROWS>(hc, hs, hi, rs, rr, jobs, scratch, out, job_count, row);
}
