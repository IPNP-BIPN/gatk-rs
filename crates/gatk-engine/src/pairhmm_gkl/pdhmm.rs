//! Intel GKL 0.9.1's native PDHMM, the `libgkl_pdhmm.so` in the GATK 4.7.0.0 jar that
//! `--dragen-pd-pair-hmm-implementation AVX_LOGLESS_CACHING` loads through
//! `VectorLoglessPairPDHMM`. Ported from GKL/pdhmm at 0.9.1 (`pdhmm.h`, `pdhmm-serial.cc`,
//! `JavaData.h`, `IntelPDHMM.cc`, `pdhmm-implementation.h`), and from the AVX-512 build's
//! disassembly for where gcc fused.
//!
//! # A call
//!
//! `computeLikelihoodsNative` takes one sample's reads × haplotypes, read-major, and cuts them
//! into batches of `min(pairs, limit / (5·maxReadLength + 2·maxHaplotypeLength + 24))` pairs
//! (`JavaData`), the limit being `--native-dragen-pd-pair-memory-limit` MB. In a batch of `t`
//! pairs the AVX kernels run the first `⌊t/W⌋·W` in vector lanes, `W` at a time (4 for AVX2, 8
//! for AVX-512), and the rest through the scalar kernel, whose status they ignore. The SCALAR
//! level runs every pair through the scalar kernel and checks each.
//!
//! A lane's cells never read another lane's. A shorter read's rows past its end keep the row
//! above, and a shorter haplotype's extra columns are right of every cell it reads. So each pair
//! is computed alone here; the lanes decide only which pairs are vector pairs.
//!
//! # The two kernels
//!
//! Both are GATK's `LoglessPDPairHMM` recurrence ([`crate::pd_pair_hmm`]). They differ from it
//! and from each other in ways that can move a bit:
//!
//! | | vector lane (`pdhmm.h`) | scalar (`pdhmm-serial.cc`) |
//! |---|---|---|
//! | state at a row's start | normal | the row before's, as Java |
//! | match sum | `pr·(mm·tmm + (im·tim + dm·tim))` | `pr·((mm·tmm + im·tim) + dm·tim)` |
//! | max | `maxpd`: `a > b ? a : b` | `std::max`: `a < b ? b : a` |
//! | read base not ACGTN at a SNP | taken as A (`toPrime`) | an input error |
//! | status | a negative gap quality | that, the base above, a result above 0 or NaN |
//!
//! The AVX-512 build fuses five multiply-adds a cell: gcc contracts the right-hand product of
//! each add, so `inner = dm⊗tim⊕(im·tim)`, `M = pr·(mm⊗tmm⊕inner)`, `D = dl⊗tdd⊕(ml·tmd)` and
//! `I = it⊗tii⊕(mt·tmi)`, the branch maxima in place of `mt`, `it` after a deletion's end. Read
//! from the remainder rows' body and the first of the four unrolled rows; the other three are
//! the same inlined body. AVX2 and the scalar kernel are built without FMA.
//!
//! # What else the bits depend on
//!
//! * The tables are GKL's `ProbabilityCache` as glibc 2.35 builds it (`data/pd_*.bin`, dumped
//!   from the library in broadinstitute/gatk:4.7.0.0): `qualToErrorProbCache`, all 255 entries,
//!   and the 8256 entries of `matchToMatchProb` that qualities of 0 to 127 reach. Its
//!   match-to-match values are not the PairHMM's. The final `log10` is glibc's ([`glibc`]).
//! * GKL's PDHMM never touches MXCSR, but GKL's PairHMM `initNative` sets FTZ on GATK's thread,
//!   and HaplotypeCaller builds that engine before the PD one. [`NativePd::ftz`] flushes as x86
//!   then does.
//! * GKL caps the memory limit at the host's free RAM (`sysinfo`); the port takes the limit as
//!   given.

use super::{floats, ftz, glibc, Real, LOG10_INITIAL_F64};
use crate::haplotype::pd_bytes;
use crate::pair_hmm::HmmRead;
use std::sync::LazyLock;

/// Which of `libgkl_pdhmm.so`'s kernels `initNative` set up (`AVXLevel`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kernel {
    /// `computePDHMM_serial` for every pair.
    Scalar,
    /// `computePDHMM_avx2`: four lanes, no FMA.
    Avx2,
    /// `computePDHMM_avx512`: eight lanes, fused.
    Avx512,
}

impl Kernel {
    fn width(self) -> usize {
        match self {
            Kernel::Scalar => 1,
            Kernel::Avx2 => 4,
            Kernel::Avx512 => 8,
        }
    }
}

/// `--native-dragen-pd-pair-avx-level` (unset is FASTEST_AVAILABLE) as `ComputeConfig.initialize`
/// resolves it on the x86 host [`super::variant`] stands for: FASTEST_AVAILABLE takes that host's
/// widest kernel. `None` is AVX512 on an AVX2 host, which `initNative` refuses with
/// `IllegalStateException("Requested AVX level is not available on this system.")`.
///
/// # Panics
///
/// On a name that is not an `AVXLevel`, which the argument parser has already refused.
pub fn kernel(avx_level: Option<&str>) -> Option<Kernel> {
    let host = match super::variant() {
        super::Variant::Avx2 => Kernel::Avx2,
        super::Variant::Avx512 => Kernel::Avx512,
    };
    match avx_level {
        None | Some("FASTEST_AVAILABLE") => Some(host),
        Some("SCALAR") => Some(Kernel::Scalar),
        Some("AVX2") => Some(Kernel::Avx2),
        Some("AVX512") => (host == Kernel::Avx512).then_some(Kernel::Avx512),
        Some(other) => panic!("{other} is not an AVXLevel"),
    }
}

/// GATK's `VectorLoglessPairPDHMM` over GKL's `libgkl_pdhmm.so`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NativePd {
    pub kernel: Kernel,
    /// `--native-dragen-pd-pair-memory-limit`, in MB: it sizes the batches.
    pub memory_limit_mb: i32,
    /// MXCSR.FTZ on the calling thread, which GKL's PairHMM `initNative` leaves set.
    pub ftz: bool,
}

/// Why `computeLikelihoodsNative` threw.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Failure {
    /// `PDHMM_INPUT_DATA_ERROR`.
    InputData,
    /// `PDHMM_FAILURE`: a scalar result above zero, or NaN.
    Result,
    /// `JavaData`: no reads or no haplotypes.
    Empty,
    /// `JavaData`: not one pair fits the memory limit.
    BatchTooSmall,
}

impl Failure {
    /// What GKL throws: the class as `FindClass` names it, and the message.
    pub fn native(self) -> (&'static str, &'static str) {
        match self {
            Failure::InputData => (
                "java/lang/IllegalArgumentException",
                "Error while calculating PDHMM. Input arrays aren't valid.",
            ),
            Failure::Result => (
                "java/lang/RuntimeException",
                "Failure while computing PDHMM.",
            ),
            Failure::Empty => (
                "java/lang/IllegalArgumentException",
                "Input arrays are empty.",
            ),
            Failure::BatchTooSmall => (
                "java/lang/IllegalArgumentException",
                "Batch size is too small. Please increase the memory limit for PDHMM by using \
                 the maxMemoryInMB argument.",
            ),
        }
    }

    /// What GATK reports, once `IntelPDHMM.computeLikelihoods` has rethrown it.
    pub fn gatk(self) -> String {
        match self.native() {
            ("java/lang/RuntimeException", message) => format!(
                "java.lang.RuntimeException: Runtime exception thrown from native pdhmm function \
                 call {message}"
            ),
            _ => "java.lang.IllegalArgumentException: Ran into invalid argument issue".to_string(),
        }
    }
}

struct Tables {
    ph2pr: Vec<f64>,
    m2m: Vec<f64>,
}

static TABLES: LazyLock<Tables> = LazyLock::new(|| Tables {
    ph2pr: floats(include_bytes!("data/pd_ph2pr_f64.bin"), f64::from_le_bytes),
    m2m: floats(include_bytes!("data/pd_m2m_f64.bin"), f64::from_le_bytes),
});

/// `INITIAL_CONDITION`, 2^1020.
const INITIAL_CONDITION: f64 = f64::from_bits(0x7fb0_0000_0000_0000);

/// `qualToErrorProbCache[qual & 0xff]`.
///
/// # Panics
///
/// On 0xff: GKL's table has 255 entries and reads past its end there. The port's callers never
/// pass it: GATK lifts every base quality under 6 to 6, and a gap quality is checked non-negative
/// before its lookup.
fn error_prob(qual: u8) -> f64 {
    TABLES.ph2pr[qual as usize]
}

/// One read row's transitions (`ProbIndex`), for non-negative gap qualities.
#[derive(Clone, Copy, Default)]
struct Transitions {
    mm: f64,
    im: f64,
    mi: f64,
    ii: f64,
    md: f64,
    dd: f64,
}

impl Transitions {
    fn new(insertion: u8, deletion: u8, gap: u8) -> Transitions {
        let (min, max) = (
            insertion.min(deletion) as usize,
            insertion.max(deletion) as usize,
        );
        let gap_error = error_prob(gap);
        Transitions {
            mm: TABLES.m2m[((max * (max + 1)) >> 1) + min],
            im: 1.0 - gap_error,
            mi: error_prob(insertion),
            ii: gap_error,
            md: error_prob(deletion),
            dd: gap_error,
        }
    }

    fn negative(insertion: u8, deletion: u8, gap: u8) -> bool {
        (insertion | deletion | gap) & 0x80 != 0
    }
}

/// x86 FTZ on `v`, the rounded `a·b + c` where `b` is a probability: only a `v` under twice
/// `MIN_POSITIVE` can be tiny, and [`ftz`] decides those exactly.
#[inline(always)]
fn flush<const FTZ: bool>(v: f64, a: f64, b: f64, c: f64) -> f64 {
    if FTZ && v < 2.0 * f64::MIN_POSITIVE {
        ftz(v, a, b * <f64 as Real>::SCALE, c)
    } else {
        v
    }
}

/// `a·b`, `b` a probability.
#[inline(always)]
fn mul<const FTZ: bool>(a: f64, b: f64) -> f64 {
    flush::<FTZ>(a * b, a, b, 0.0)
}

/// `a⊗b⊕c`, one rounding, `b` a probability.
#[inline(always)]
fn fma<const FTZ: bool>(a: f64, b: f64, c: f64) -> f64 {
    flush::<FTZ>(a.fused(b, c), a, b, c)
}

/// `_mm*_max_pd(a, b)`.
#[inline(always)]
fn maxpd(a: f64, b: f64) -> f64 {
    if a > b {
        a
    } else {
        b
    }
}

/// `std::max(a, b)`.
#[inline(always)]
fn std_max(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum State {
    Normal,
    InsideDel,
    AfterDel,
}

impl State {
    /// The state for the next column, after the haplotype base flagged `pd`.
    fn next(self, pd: u8) -> State {
        let mut state = if self == State::AfterDel {
            State::Normal
        } else {
            self
        };
        if pd & pd_bytes::DEL_START == pd_bytes::DEL_START {
            state = State::InsideDel;
        }
        if pd & pd_bytes::DEL_END == pd_bytes::DEL_END {
            state = State::AfterDel;
        }
        state
    }
}

/// The six cells of one column, match, insertion and deletion and their branches.
#[derive(Clone, Copy, Default)]
struct Cells {
    m: f64,
    i: f64,
    d: f64,
    bm: f64,
    bi: f64,
    bd: f64,
}

/// One row of [`Cells`] per haplotype column, column 0 included; the deletion row seeded with
/// `INITIAL_CONDITION` over the haplotype's length.
fn first_row(haplotype_len: usize) -> (Vec<Cells>, f64) {
    let initial = INITIAL_CONDITION / haplotype_len as f64;
    let row = vec![
        Cells {
            d: initial,
            ..Cells::default()
        };
        haplotype_len + 1
    ];
    (row, initial)
}

/// `log10(Σj M[R][j] + I[R][j]) - INITIAL_CONDITION_LOG10`, the sum in column order.
fn finish(row: &[Cells]) -> f64 {
    let sum = row[1..].iter().fold(0.0, |s, c| s + (c.m + c.i));
    glibc::log10(sum) - LOG10_INITIAL_F64
}

/// One pair in a vector lane (`computeReadLikelihoodGivenHaplotypeLog10Vec_avx*`), its gap
/// qualities non-negative.
fn lane<const FUSED: bool, const FTZ: bool>(haplotype: &[u8], pd: &[u8], read: &HmmRead) -> f64 {
    let (mut row, initial) = first_row(haplotype.len());
    for i in 0..read.bases.len() {
        let t = Transitions::new(
            read.insertion_quals[i],
            read.deletion_quals[i],
            read.gap_continuation[i],
        );
        let x = read.bases[i];
        let error = error_prob(read.quals[i]);
        let (hit, miss) = (1.0 - error, error / 3.0);
        // `toPrime`, of the base upper-cased when it is at least 'a': C, G and T, else A.
        let prime = match if x as i8 >= b'a' as i8 {
            x.wrapping_sub(32)
        } else {
            x
        } {
            b'C' => pd_bytes::C,
            b'G' => pd_bytes::G,
            b'T' => pd_bytes::T,
            _ => pd_bytes::A,
        };
        // Each row starts normal, unlike Java's.
        let mut state = State::Normal;
        let mut left = Cells::default();
        let mut diag = Cells {
            d: if i == 0 { initial } else { 0.0 },
            ..Cells::default()
        };
        for j in 1..row.len() {
            let top = row[j];
            let (y, flags) = (haplotype[j - 1], pd[j - 1]);
            let matching = x == y
                || x == b'N'
                || y == b'N'
                || (flags & pd_bytes::SNP != 0 && flags & prime != 0);
            let pr = if matching { hit } else { miss };
            let max_m_left = maxpd(left.m, left.bm);
            let max_d_left = maxpd(left.d, left.bd);
            let (bm, bi, bd, mm, im, dm, ml, dl) = match state {
                State::Normal => (
                    left.m, left.i, left.d, diag.m, diag.i, diag.d, left.m, left.d,
                ),
                State::InsideDel => (
                    left.bm, left.bi, left.bd, diag.m, diag.i, diag.d, left.m, left.d,
                ),
                State::AfterDel => (
                    max_m_left,
                    maxpd(left.i, left.bi),
                    max_d_left,
                    maxpd(diag.m, diag.bm),
                    maxpd(diag.i, diag.bi),
                    maxpd(diag.d, diag.bd),
                    max_m_left,
                    max_d_left,
                ),
            };
            let (mt, it) = if flags & pd_bytes::DEL_END == pd_bytes::DEL_END {
                (maxpd(top.bm, top.m), maxpd(top.bi, top.i))
            } else {
                (top.m, top.i)
            };
            let cells = if FUSED {
                let inner = fma::<FTZ>(dm, t.im, mul::<FTZ>(im, t.im));
                Cells {
                    m: mul::<FTZ>(fma::<FTZ>(mm, t.mm, inner), pr),
                    d: fma::<FTZ>(dl, t.dd, mul::<FTZ>(ml, t.md)),
                    i: fma::<FTZ>(it, t.ii, mul::<FTZ>(mt, t.mi)),
                    bm,
                    bi,
                    bd,
                }
            } else {
                let sum = mul::<FTZ>(mm, t.mm) + (mul::<FTZ>(im, t.im) + mul::<FTZ>(dm, t.im));
                Cells {
                    m: mul::<FTZ>(sum, pr),
                    d: mul::<FTZ>(ml, t.md) + mul::<FTZ>(dl, t.dd),
                    i: mul::<FTZ>(mt, t.mi) + mul::<FTZ>(it, t.ii),
                    bm,
                    bi,
                    bd,
                }
            };
            state = state.next(flags);
            row[j] = cells;
            diag = top;
            left = cells;
        }
    }
    finish(&row)
}

/// `isBasePDMatching`: `None` for a read base other than the eight.
fn is_base_pd_matching(x: u8, flags: u8) -> Option<bool> {
    if flags & pd_bytes::SNP == 0 {
        return Some(false);
    }
    let flag = match x {
        b'A' | b'a' => pd_bytes::A,
        b'C' | b'c' => pd_bytes::C,
        b'T' | b't' => pd_bytes::T,
        b'G' | b'g' => pd_bytes::G,
        _ => return None,
    };
    Some(flags & flag != 0)
}

/// One pair through `computePDHMM_serial`: the answer, and whether it is the status
/// `computeReadLikelihoodGivenHaplotypeLog10` leaves.
fn serial<const FTZ: bool>(haplotype: &[u8], pd: &[u8], read: &HmmRead) -> (f64, Option<Failure>) {
    let (n, m) = (read.bases.len(), haplotype.len());
    let mut status = None;
    // `initializeProbabilities` stops at a row with a negative quality; the rest stay zero.
    let mut transitions = vec![Transitions::default(); n + 1];
    for i in 0..n {
        let (ins, del, gap) = (
            read.insertion_quals[i],
            read.deletion_quals[i],
            read.gap_continuation[i],
        );
        if Transitions::negative(ins, del, gap) {
            status = Some(Failure::InputData);
            break;
        }
        transitions[i + 1] = Transitions::new(ins, del, gap);
    }
    // `initializePriors` stops after the cell whose read base it cannot match; the rest stay zero.
    let mut priors = vec![0.0; (n + 1) * (m + 1)];
    'priors: for i in 0..n {
        let x = read.bases[i];
        let error = error_prob(read.quals[i]);
        for j in 0..m {
            let y = haplotype[j];
            let pd_match = || is_base_pd_matching(x, pd[j]);
            let matching = x == y || x == b'N' || y == b'N' || pd_match() == Some(true);
            priors[(i + 1) * (m + 1) + j + 1] = if matching { 1.0 - error } else { error / 3.0 };
            if !matching && pd_match().is_none() {
                status = Some(Failure::InputData);
                break 'priors;
            }
        }
    }
    let (mut row, initial) = first_row(m);
    // Carried from row to row, as in Java.
    let mut state = State::Normal;
    for i in 1..=n {
        let t = transitions[i];
        let mut left = Cells::default();
        let mut diag = Cells {
            d: if i == 1 { initial } else { 0.0 },
            ..Cells::default()
        };
        for j in 1..=m {
            let top = row[j];
            let flags = pd[j - 1];
            let (bm, bi, bd, mm, im, dm, ml, dl) = match state {
                State::Normal => (
                    left.m, left.i, left.d, diag.m, diag.i, diag.d, left.m, left.d,
                ),
                State::InsideDel => (
                    left.bm, left.bi, left.bd, diag.m, diag.i, diag.d, left.m, left.d,
                ),
                State::AfterDel => (
                    std_max(left.bm, left.m),
                    std_max(left.bi, left.i),
                    std_max(left.bd, left.d),
                    std_max(diag.m, diag.bm),
                    std_max(diag.i, diag.bi),
                    std_max(diag.d, diag.bd),
                    std_max(left.m, left.bm),
                    std_max(left.d, left.bd),
                ),
            };
            let pr = priors[i * (m + 1) + j];
            let sum = (mul::<FTZ>(mm, t.mm) + mul::<FTZ>(im, t.im)) + mul::<FTZ>(dm, t.im);
            let (mt, it) = if flags & pd_bytes::DEL_END == pd_bytes::DEL_END {
                (std_max(top.bm, top.m), std_max(top.bi, top.i))
            } else {
                (top.m, top.i)
            };
            let cells = Cells {
                m: mul::<FTZ>(sum, pr),
                d: mul::<FTZ>(ml, t.md) + mul::<FTZ>(dl, t.dd),
                i: mul::<FTZ>(mt, t.mi) + mul::<FTZ>(it, t.ii),
                bm,
                bi,
                bd,
            };
            state = state.next(flags);
            row[j] = cells;
            diag = top;
            left = cells;
        }
    }
    let result = finish(&row);
    // `result > 0.0`, then `isValidLog10Probability`'s `result <= 0.0`, which NaN fails.
    if result.is_nan() || result > 0.0 {
        status = Some(Failure::Result);
    }
    (result, status)
}

impl NativePd {
    /// `IntelPDHMM.computeLikelihoods` over one sample: each read's log10 likelihood given each
    /// haplotype (bases, partially determined flags), read-major, `out[r * haplotypes.len() + a]`.
    pub fn compute(
        &self,
        haplotypes: &[(&[u8], &[u8])],
        reads: &[HmmRead<'_>],
    ) -> Result<Vec<f64>, Failure> {
        match (self.kernel, self.ftz) {
            (Kernel::Avx512, false) => self.batches::<true, false>(haplotypes, reads),
            (Kernel::Avx512, true) => self.batches::<true, true>(haplotypes, reads),
            (_, false) => self.batches::<false, false>(haplotypes, reads),
            (_, true) => self.batches::<false, true>(haplotypes, reads),
        }
    }

    fn batches<const FUSED: bool, const FTZ: bool>(
        &self,
        haplotypes: &[(&[u8], &[u8])],
        reads: &[HmmRead<'_>],
    ) -> Result<Vec<f64>, Failure> {
        let pairs = reads.len() * haplotypes.len();
        if pairs == 0 {
            return Err(Failure::Empty);
        }
        let longest_read = reads.iter().map(|r| r.bases.len()).max().unwrap_or(0);
        let longest_haplotype = haplotypes.iter().map(|h| h.0.len()).max().unwrap_or(0);
        let per_pair = (longest_read * 5 + longest_haplotype * 2 + 24) as i64;
        // `static_cast<int>(maxMemory / memoryPerPair)`.
        let fits = (i64::from(self.memory_limit_mb) * 1024 * 1024 / per_pair) as i32;
        let batch = (pairs as i64).min(i64::from(fits));
        if batch <= 0 {
            return Err(Failure::BatchTooSmall);
        }
        let batch = batch as usize;
        let mut out = vec![0.0; pairs];
        for start in (0..pairs).step_by(batch) {
            let end = (start + batch).min(pairs);
            let width = self.kernel.width();
            // The SCALAR level's every pair, and the AVX levels' remainder, go through the scalar
            // kernel; only the SCALAR level checks its status.
            let vector_end = if width == 1 {
                start
            } else {
                start + (end - start) / width * width
            };
            let mut status = None;
            for (p, value) in out.iter_mut().enumerate().take(end).skip(start) {
                let read = &reads[p / haplotypes.len()];
                let (haplotype, pd) = haplotypes[p % haplotypes.len()];
                if p < vector_end {
                    let negative = (0..read.bases.len()).any(|i| {
                        Transitions::negative(
                            read.insertion_quals[i],
                            read.deletion_quals[i],
                            read.gap_continuation[i],
                        )
                    });
                    if negative {
                        status = Some(Failure::InputData);
                    } else {
                        *value = lane::<FUSED, FTZ>(haplotype, pd, read);
                    }
                } else {
                    let (result, pair_status) = serial::<FTZ>(haplotype, pd, read);
                    *value = result;
                    if width == 1 && pair_status.is_some() {
                        // One thread's status: the last pair's to fail.
                        status = pair_status;
                    }
                }
            }
            if let Some(failure) = status {
                return Err(failure);
            }
        }
        Ok(out)
    }
}
