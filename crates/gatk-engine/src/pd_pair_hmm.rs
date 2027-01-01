//! `LoglessPDPairHMM`: the PairHMM over a partially determined haplotype.
//!
//! Ported from `org.broadinstitute.hellbender.utils.pairhmm.LoglessPDPairHMM`, `N2MemoryPDPairHMM`
//! and `PDPairHMM` (GATK 4.6.2.0).
//!
//! The recursion is [`crate::pair_hmm`]'s with two additions, both read off the haplotype's
//! alternate bytes. A base flagged `SNP` also matches the read wherever its flags name the read's
//! base. And a deletion that may or may not be there, flagged `DEL_START` before its first base
//! and `DEL_END` on its last, is skipped as well as walked: a second set of matrices carries the
//! state from before the deletion across it, and after its end each cell takes the larger of the
//! two paths.
//!
//! # What the reference's state machine does that a reader would not expect
//!
//! The state (normal, inside a deletion, just after one) is advanced at the end of each column and
//! is **not reset at the start of a row**: a row that ends inside a deletion starts the next one in
//! that state. The port keeps it that way.
//!
//! # Why every call starts fresh
//!
//! The reference keeps its matrices between calls and only writes the cells a call reads: the
//! deletion row seeded with the initial condition over the haplotype's length (re-seeded only when
//! the length changes, to the same values), every cell of the read's rows over the haplotype's
//! columns, and column zero never, so it stays at zero. Starting each call from zeros is the same
//! state.
//!
//! # What is kept of the six matrices
//!
//! One row, the reads of a chunk side by side as in [`crate::pair_hmm`]: each lane does its own
//! pair's operations in the reference's order, never fused, so its bits are the reference's. The
//! state depends on the haplotype's flags alone, so it is the same in every lane, and since the
//! flags also fix the state a row ends in, every row after the first runs through the same states.
//! The three branch matrices are read at the column before and, from the row above, at a deletion's
//! last base and the base after it: a running value and one cell per deletion hold those.
//!
//! # GKL's native kernel
//!
//! `--dragen-pd-pair-hmm-implementation AVX_LOGLESS_CACHING` loads Intel GKL 0.9.1's `gkl_pdhmm`
//! (MIT, Intel), ported here from its source and, for what gcc fused, its disassembly. It holds
//! three computations of the recursion above, over its own tables and glibc's `log10`:
//!
//! * the scalar one does the Java operations in the Java order, state carried from row to row;
//! * the AVX2 one adds `M`'s insertion and deletion terms first, and starts every row in the
//!   normal state;
//! * the AVX-512 one also fuses its multiply-adds.
//!
//! A vector kernel takes the pairs four or eight at a time, read by read, and leaves what does
//! not fill a vector at the end of a batch to the scalar one, so the memory limit, which sizes the
//! batches, chooses which pairs get which bits ([`gkl_likelihoods`]).

use crate::haplotype::pd_bytes;
use crate::pair_hmm::{
    initial_condition, initial_condition_log10, Cell, HmmRead, Tables, TABLES, TRISTATE_CORRECTION,
};
use crate::pairhmm_gkl::{glibc_log10, Variant};

/// `HMMState`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum HmmState {
    Normal,
    InsideDel,
    AfterDel,
}

/// `isBasePDMatching`: whether a base flagged `SNP` may be the read's base. A read base other than
/// the four is the reference's `RuntimeException`.
fn is_base_pd_matching(read_base: u8, pd: u8) -> Result<bool, String> {
    if pd & pd_bytes::SNP == 0 {
        return Ok(false);
    }
    let flag = match read_base {
        b'A' | b'a' => pd_bytes::A,
        b'C' | b'c' => pd_bytes::C,
        b'T' | b't' => pd_bytes::T,
        b'G' | b'g' => pd_bytes::G,
        _ => {
            return Err(
                "java.lang.RuntimeException: Found unexpected base in alt alleles".to_string(),
            )
        }
    };
    Ok(pd & flag != 0)
}

/// How a kernel adds a cell's products up, and what it does at the start of a row.
trait Kernel {
    /// Whether a row starts in the state the one before it ended in.
    const CARRIES_STATE: bool;
    /// Whether a read base other than the four, under a possible SNP, is taken for an A.
    const ODD_BASE_IS_A: bool;
    /// `a * b + c * d`.
    fn two(a: f64, b: f64, c: f64, d: f64) -> f64;
    /// `m * mm + x * im + y * im`.
    fn three(m: f64, mm: f64, x: f64, y: f64, im: f64) -> f64;
}

/// `LoglessPDPairHMM`, and GKL's scalar kernel.
struct Java;
impl Kernel for Java {
    const CARRIES_STATE: bool = true;
    const ODD_BASE_IS_A: bool = false;
    #[inline(always)]
    fn two(a: f64, b: f64, c: f64, d: f64) -> f64 {
        a * b + c * d
    }
    #[inline(always)]
    fn three(m: f64, mm: f64, x: f64, y: f64, im: f64) -> f64 {
        m * mm + x * im + y * im
    }
}

struct Avx2;
impl Kernel for Avx2 {
    const CARRIES_STATE: bool = false;
    const ODD_BASE_IS_A: bool = true;
    #[inline(always)]
    fn two(a: f64, b: f64, c: f64, d: f64) -> f64 {
        a * b + c * d
    }
    #[inline(always)]
    fn three(m: f64, mm: f64, x: f64, y: f64, im: f64) -> f64 {
        m * mm + (x * im + y * im)
    }
}

/// gcc fuses the left operand of every sum but `x * im`.
struct Avx512;
impl Kernel for Avx512 {
    const CARRIES_STATE: bool = false;
    const ODD_BASE_IS_A: bool = true;
    #[inline(always)]
    fn two(a: f64, b: f64, c: f64, d: f64) -> f64 {
        c.mul_add(d, a * b)
    }
    #[inline(always)]
    fn three(m: f64, mm: f64, x: f64, y: f64, im: f64) -> f64 {
        m.mul_add(mm, y.mul_add(im, x * im))
    }
}

/// How many reads are scored side by side: one AVX2 register, or two of the baseline's.
const LANES: usize = 4;
type Lane = [f64; LANES];

/// Consecutive columns (`from..to`, zero-based) in one state. The base after a deletion, and a
/// deletion's last base, are each a run of their own.
struct Run {
    from: usize,
    to: usize,
    state: HmmState,
    del_end: bool,
}

/// The runs of a row that starts in `state`, and the state it ends in.
fn runs(haplotype_pd: &[u8], mut state: HmmState) -> (Vec<Run>, HmmState) {
    let mut runs: Vec<Run> = Vec::new();
    for (column, &pd) in haplotype_pd.iter().enumerate() {
        let del_end = pd & pd_bytes::DEL_END != 0;
        let alone = del_end || state == HmmState::AfterDel;
        match runs.last_mut() {
            Some(run) if !alone && !run.del_end && run.state == state => run.to = column + 1,
            _ => runs.push(Run {
                from: column,
                to: column + 1,
                state,
                del_end,
            }),
        }
        if state == HmmState::AfterDel {
            state = HmmState::Normal;
        }
        if pd & pd_bytes::DEL_START != 0 {
            state = HmmState::InsideDel;
        }
        if del_end {
            state = HmmState::AfterDel;
        }
    }
    (runs, state)
}

/// The larger of the two paths at a deletion's end, value by value.
fn larger(branch: &Cell<LANES>, walked: &Cell<LANES>) -> Cell<LANES> {
    let max = |a: &Lane, b: &Lane| std::array::from_fn(|lane| a[lane].max(b[lane]));
    Cell {
        m: max(&branch.m, &walked.m),
        x: max(&branch.x, &walked.x),
        y: max(&branch.y, &walked.y),
    }
}

/// One read row of a chunk. A lane whose read has ended holds zeros.
struct Row {
    match_to_match: Lane,
    indel_to_match: Lane,
    match_to_insertion: Lane,
    insertion_to_insertion: Lane,
    match_to_deletion: Lane,
}

impl Row {
    /// One cell: its match value from the diagonal, its insertion from above and its deletion from
    /// the left.
    #[inline(always)]
    fn cell<K: Kernel>(
        &self,
        prior: &Lane,
        diagonal: &Cell<LANES>,
        up: &Cell<LANES>,
        left: &Cell<LANES>,
    ) -> Cell<LANES> {
        use std::array::from_fn;
        Cell {
            m: from_fn(|lane| {
                prior[lane]
                    * K::three(
                        diagonal.m[lane],
                        self.match_to_match[lane],
                        diagonal.x[lane],
                        diagonal.y[lane],
                        self.indel_to_match[lane],
                    )
            }),
            x: from_fn(|lane| {
                K::two(
                    up.m[lane],
                    self.match_to_insertion[lane],
                    up.x[lane],
                    self.insertion_to_insertion[lane],
                )
            }),
            // The deletion's continuation is the insertion's.
            y: from_fn(|lane| {
                K::two(
                    left.m[lane],
                    self.match_to_deletion[lane],
                    left.y[lane],
                    self.insertion_to_insertion[lane],
                )
            }),
        }
    }
}

/// `computeReadLikelihoodGivenHaplotypeLog10` for every read of `reads` against one partially
/// determined haplotype, in their order, with the reference's two checks on each answer.
pub fn pd_reads_likelihoods_given_haplotype_log10(
    haplotype: &[u8],
    haplotype_pd: &[u8],
    reads: &[HmmRead<'_>],
) -> Vec<Result<f64, String>> {
    totals::<Java>(&TABLES, haplotype, haplotype_pd, reads)
        .into_iter()
        .zip(reads)
        .map(|(total, read)| checked(total?, haplotype, read.bases))
        .collect()
}

/// Each read's last row summed, matches and insertions, in the widest vectors the host has: the
/// operations and their order are the kernel's own in either.
fn totals<K: Kernel>(
    tables: &Tables,
    haplotype: &[u8],
    haplotype_pd: &[u8],
    reads: &[HmmRead<'_>],
) -> Vec<Result<f64, String>> {
    #[cfg(target_arch = "x86_64")]
    {
        #[target_feature(enable = "avx2,fma")]
        unsafe fn wide<K: Kernel>(
            tables: &Tables,
            haplotype: &[u8],
            haplotype_pd: &[u8],
            reads: &[HmmRead<'_>],
        ) -> Vec<Result<f64, String>> {
            totals_body::<K>(tables, haplotype, haplotype_pd, reads)
        }
        if std::arch::is_x86_feature_detected!("avx2") && std::arch::is_x86_feature_detected!("fma")
        {
            // SAFETY: both features were detected on this host.
            return unsafe { wide::<K>(tables, haplotype, haplotype_pd, reads) };
        }
    }
    totals_body::<K>(tables, haplotype, haplotype_pd, reads)
}

#[inline(always)]
fn totals_body<K: Kernel>(
    tables: &Tables,
    haplotype: &[u8],
    haplotype_pd: &[u8],
    reads: &[HmmRead<'_>],
) -> Vec<Result<f64, String>> {
    let (first, end_state) = runs(haplotype_pd, HmmState::Normal);
    let start = if K::CARRIES_STATE {
        end_state
    } else {
        HmmState::Normal
    };
    let (later, _) = runs(haplotype_pd, start);
    // What a prior depends on, once per kind of column.
    let mut distinct: Vec<(u8, u8)> = Vec::new();
    let codes: Vec<usize> = (haplotype.iter().zip(haplotype_pd))
        .map(|(&base, &pd)| {
            let column = (base, pd & !(pd_bytes::DEL_START | pd_bytes::DEL_END));
            (distinct.iter().position(|&seen| seen == column)).unwrap_or_else(|| {
                distinct.push(column);
                distinct.len() - 1
            })
        })
        .collect();
    let initial = initial_condition() / haplotype.len() as f64;

    let mut order: Vec<usize> = (0..reads.len()).collect();
    order.sort_by_key(|&r| reads[r].bases.len());
    let mut answers = vec![Ok(0.0); reads.len()];
    let mut cells = vec![Cell::ZERO; haplotype.len() + 1];
    let mut priors: Vec<Lane> = vec![[0.0; LANES]; distinct.len()];
    // The branch matrices' row above, at each deletion's last base.
    let mut ends = vec![Cell::ZERO; first.iter().filter(|run| run.del_end).count()];
    for chunk in order.chunks(LANES) {
        cells.fill(Cell {
            y: [initial; LANES],
            ..Cell::ZERO
        });
        ends.fill(Cell::ZERO);
        let longest = reads[chunk[chunk.len() - 1]].bases.len();
        for i in 0..=longest {
            // The reads whose last row is done.
            for (lane, &r) in chunk.iter().enumerate() {
                if reads[r].bases.len() == i && answers[r].is_ok() {
                    let mut total = 0.0;
                    for cell in &cells[1..] {
                        total += cell.m[lane] + cell.x[lane];
                    }
                    answers[r] = Ok(total);
                }
            }
            if i == longest {
                break;
            }
            let mut row = Row {
                match_to_match: [0.0; LANES],
                indel_to_match: [0.0; LANES],
                match_to_insertion: [0.0; LANES],
                insertion_to_insertion: [0.0; LANES],
                match_to_deletion: [0.0; LANES],
            };
            priors.fill([0.0; LANES]);
            for (lane, &r) in chunk.iter().enumerate() {
                let read = &reads[r];
                if i >= read.bases.len() {
                    continue;
                }
                let insertion = usize::from(read.insertion_quals[i]);
                let deletion = usize::from(read.deletion_quals[i]);
                let gap = usize::from(read.gap_continuation[i]);
                let quality = usize::from(read.quals[i]);
                row.match_to_match[lane] = tables.match_to_match[insertion * 256 + deletion];
                row.indel_to_match[lane] = tables.prob[gap];
                row.match_to_insertion[lane] = tables.error[insertion];
                row.insertion_to_insertion[lane] = tables.error[gap];
                row.match_to_deletion[lane] = tables.error[deletion];
                // `initializePriors`.
                let x = read.bases[i];
                let flag = if K::ODD_BASE_IS_A && !b"CGTcgt".contains(&x) {
                    b'A'
                } else {
                    x
                };
                for (prior, &(y, pd)) in priors.iter_mut().zip(&distinct) {
                    let matching = x == y || x == b'N' || y == b'N' || {
                        match is_base_pd_matching(flag, pd) {
                            Ok(matching) => matching,
                            Err(refusal) => {
                                answers[r] = Err(refusal);
                                false
                            }
                        }
                    };
                    prior[lane] = if matching {
                        tables.prob[quality]
                    } else {
                        tables.mismatch[quality]
                    };
                }
            }

            // Column zero of every row past the first is zero, and of the branches' always.
            let mut diagonal = std::mem::replace(&mut cells[0], Cell::ZERO);
            let mut left = Cell::ZERO;
            let (mut branch, mut diagonal_branch) = (Cell::ZERO, Cell::ZERO);
            let mut deletion = ends.iter_mut();
            for run in if i == 0 { &first } else { &later } {
                let (from, to) = (run.from, run.to);
                if run.del_end || run.state == HmmState::AfterDel {
                    let up = cells[to];
                    let mut unread = Cell::ZERO;
                    let above = if run.del_end {
                        deletion.next().expect("one per deletion")
                    } else {
                        &mut unread
                    };
                    let prior = &priors[codes[from]];
                    // An insertion compares the paths at the deletion's last base already.
                    let across = if run.del_end { larger(above, &up) } else { up };
                    let (next, here) = if run.state == HmmState::AfterDel {
                        let joined = larger(&branch, &left);
                        let next = row.cell::<K>(
                            prior,
                            &larger(&diagonal_branch, &diagonal),
                            &across,
                            &joined,
                        );
                        (next, joined)
                    } else {
                        let next = row.cell::<K>(prior, &diagonal, &across, &left);
                        let inside = run.state == HmmState::InsideDel;
                        (next, if inside { branch } else { left })
                    };
                    branch = here;
                    diagonal_branch = std::mem::replace(above, here);
                    cells[to] = next;
                    diagonal = up;
                    left = next;
                    continue;
                }
                for (cell, &code) in cells[from + 1..=to].iter_mut().zip(&codes[from..to]) {
                    let up = *cell;
                    let next = row.cell::<K>(&priors[code], &diagonal, &up, &left);
                    *cell = next;
                    diagonal = up;
                    left = next;
                }
                if run.state == HmmState::Normal {
                    branch = cells[to - 1];
                }
            }
        }
    }
    answers
}

/// GKL's tables, `glibc 2.35`'s `pow` and `log1p`, for the 7-bit qualities a read is left with:
/// both error tables are [`crate::pairhmm_gkl`]'s, and the match-to-match one rounds elsewhere.
static GKL_TABLES: std::sync::LazyLock<Tables> = std::sync::LazyLock::new(|| {
    fn doubles(bytes: &[u8]) -> Vec<f64> {
        let bytes = bytes.as_chunks::<8>().0;
        bytes.iter().map(|b| f64::from_le_bytes(*b)).collect()
    }
    let errors = doubles(include_bytes!("pairhmm_gkl/data/ph2pr_f64.bin"));
    let triangle = doubles(include_bytes!("pairhmm_gkl/data/pd_m2m_f64.bin"));
    let error = std::array::from_fn(|q| errors[q & 127]);
    let match_to_match = (0..256 * 256)
        .map(|k| {
            let (insertion, deletion) = ((k / 256) & 127, k & 127);
            let (high, low) = (insertion.max(deletion), insertion.min(deletion));
            triangle[high * (high + 1) / 2 + low]
        })
        .collect();
    Tables {
        prob: error.map(|error| 1.0 - error),
        error,
        mismatch: error.map(|error| error / TRISTATE_CORRECTION),
        match_to_match,
    }
});

/// The kernel `--native-dragen-pd-pair-avx-level` selects, and how much it takes at once.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GklPdPairHmm {
    /// None is `SCALAR`.
    pub vector: Option<Variant>,
    /// `--native-dragen-pd-pair-memory-limit`, which GKL also holds to the machine's free memory.
    pub memory_limit_mb: usize,
}

/// `IntelPDHMM.computeLikelihoods`: every read against every haplotype and its alternate bytes,
/// by haplotype then read.
///
/// The scalar kernel, alone, refuses a base it does not know and an answer above zero; at the end
/// of a vector kernel's batch its refusal is dropped and what it left in the matrices is the
/// answer.
pub fn gkl_likelihoods(
    kernel: GklPdPairHmm,
    haplotypes: &[(&[u8], &[u8])],
    reads: &[HmmRead<'_>],
) -> Result<Vec<Vec<f64>>, String> {
    const INVALID: &str = "java.lang.IllegalArgumentException: Ran into invalid argument issue";
    let longest = |lengths: &mut dyn Iterator<Item = usize>| lengths.max().unwrap_or(0);
    let read_length = longest(&mut reads.iter().map(|read| read.bases.len()));
    let haplotype_length = longest(&mut haplotypes.iter().map(|(bases, _)| bases.len()));
    let pairs = reads.len() * haplotypes.len();
    let pair_bytes = 5 * read_length + 2 * haplotype_length + 24;
    let batch = pairs.min((kernel.memory_limit_mb << 20) / pair_bytes);
    if batch == 0
        || reads.iter().any(|read| {
            [
                read.insertion_quals,
                read.deletion_quals,
                read.gap_continuation,
            ]
            .iter()
            .any(|qualities| !qualities.is_ascii())
        })
    {
        return Err(INVALID.to_string());
    }
    // Whether a pair, counted read by read, is one a vector kernel leaves to the scalar one.
    let left_over = |pair: usize| {
        let width = match kernel.vector {
            None => return false,
            Some(Variant::Avx2) => 4,
            Some(Variant::Avx512) => 8,
        };
        let start = pair / batch * batch;
        let size = batch.min(pairs - start);
        pair - start >= size / width * width
    };
    // A sum that overflowed is x86's NaN, whose sign is set.
    let log = |total: f64| match glibc_log10(total) - initial_condition_log10() {
        answer if answer.is_nan() => -f64::NAN,
        answer => answer,
    };
    let mut refused: Option<(usize, String)> = None;
    let mut answers = Vec::with_capacity(haplotypes.len());
    for (a, &(haplotype, pd)) in haplotypes.iter().enumerate() {
        let totals = match kernel.vector {
            None => totals::<Java>(&GKL_TABLES, haplotype, pd, reads),
            Some(Variant::Avx2) => totals::<Avx2>(&GKL_TABLES, haplotype, pd, reads),
            Some(Variant::Avx512) => totals::<Avx512>(&GKL_TABLES, haplotype, pd, reads),
        };
        let mut row = Vec::with_capacity(reads.len());
        for (r, total) in totals.into_iter().enumerate() {
            let pair = r * haplotypes.len() + a;
            let refusal = match total {
                Ok(_) if left_over(pair) => {
                    row.push(log(serial_total(haplotype, pd, &reads[r])));
                    continue;
                }
                Ok(total) => {
                    let answer = log(total);
                    row.push(answer);
                    if kernel.vector.is_some() || answer <= 0.0 {
                        continue;
                    }
                    "java.lang.RuntimeException: Runtime exception thrown from native pdhmm \
                     function call Failure while computing PDHMM."
                }
                Err(_) => {
                    row.push(0.0);
                    INVALID
                }
            };
            // The batch's status is its last failure's, and the first batch that fails throws.
            let later = |(seen, _): &(usize, String)| {
                (pair / batch, std::cmp::Reverse(pair)) < (seen / batch, std::cmp::Reverse(*seen))
            };
            if refused.as_ref().is_none_or(later) {
                refused = Some((pair, refusal.to_string()));
            }
        }
        answers.push(row);
    }
    match refused {
        Some((_, refusal)) => Err(refusal),
        None => Ok(answers),
    }
}

/// The scalar kernel's sum for one pair at the end of a vector kernel's batch, transcribed.
/// `initializePriors` stops at the first base it does not know under a possible SNP, and the
/// priors after it stay at zero.
fn serial_total(haplotype: &[u8], haplotype_pd: &[u8], read: &HmmRead<'_>) -> f64 {
    let tables = &*GKL_TABLES;
    let initial = initial_condition() / haplotype.len() as f64;
    // Match, insertion and deletion, then their branch matrices.
    let mut row = vec![[0.0, 0.0, initial, 0.0, 0.0, 0.0]; haplotype.len() + 1];
    let larger = |cell: [f64; 6]| {
        let max = |k: usize| cell[k].max(cell[k + 3]);
        [max(0), max(1), max(2)]
    };
    let walked = |cell: [f64; 6]| [cell[0], cell[1], cell[2]];
    let mut state = HmmState::Normal;
    let mut stopped = false;
    for (i, &x) in read.bases.iter().enumerate() {
        let insertion = usize::from(read.insertion_quals[i]);
        let deletion = usize::from(read.deletion_quals[i]);
        let gap = usize::from(read.gap_continuation[i]);
        let quality = usize::from(read.quals[i]);
        let mut diagonal = std::mem::replace(&mut row[0], [0.0; 6]);
        let mut left = [0.0; 6];
        for (j, (&y, &pd)) in haplotype.iter().zip(haplotype_pd).enumerate() {
            let top = row[j + 1];
            let mut prior = 0.0;
            if !stopped {
                let matching = if x == y || x == b'N' || y == b'N' {
                    Ok(true)
                } else {
                    is_base_pd_matching(x, pd)
                };
                stopped = matching.is_err();
                prior = if matching == Ok(true) {
                    tables.prob[quality]
                } else {
                    tables.mismatch[quality]
                };
            }
            let del_end = pd & pd_bytes::DEL_END != 0;
            let after = state == HmmState::AfterDel;
            let branch = match state {
                HmmState::Normal => walked(left),
                HmmState::InsideDel => [left[3], left[4], left[5]],
                HmmState::AfterDel => larger(left),
            };
            let from = |cell, joined| if joined { larger(cell) } else { walked(cell) };
            let (d, l, u) = (from(diagonal, after), from(left, after), from(top, del_end));
            left = [
                prior
                    * Java::three(
                        d[0],
                        tables.match_to_match[insertion * 256 + deletion],
                        d[1],
                        d[2],
                        tables.prob[gap],
                    ),
                Java::two(u[0], tables.error[insertion], u[1], tables.error[gap]),
                Java::two(l[0], tables.error[deletion], l[2], tables.error[gap]),
                branch[0],
                branch[1],
                branch[2],
            ];
            if after {
                state = HmmState::Normal;
            }
            if pd & pd_bytes::DEL_START != 0 {
                state = HmmState::InsideDel;
            }
            if del_end {
                state = HmmState::AfterDel;
            }
            diagonal = std::mem::replace(&mut row[j + 1], left);
        }
    }
    let mut total = 0.0;
    for cell in &row[1..] {
        total += cell[0] + cell[1];
    }
    total
}

/// The answer of a last row's sum. `Utils.validate(result <= 0.0, ...)`, then
/// `MathUtils.isValidLog10Probability`, which a NaN fails.
fn checked(total: f64, haplotype: &[u8], read: &[u8]) -> Result<f64, String> {
    let result = crate::natural_log_utils::strict_math_log10(total) - initial_condition_log10();
    if result > 0.0 {
        return Err(format!(
            "java.lang.IllegalStateException: PairHMM Log Probability cannot be greater than 0: \
             haplotype: {}, read: {}, result: {}, PairHMM: LoglessPDPairHMM",
            String::from_utf8_lossy(haplotype),
            String::from_utf8_lossy(read),
            crate::java_format::format_decimals(result, 6),
        ));
    }
    if result.is_nan() {
        return Err("java.lang.IllegalStateException: Invalid Log Probability: NaN".to_string());
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::java_random::JavaRandom;
    use crate::math_utils::{qual_to_error_prob, qual_to_prob};
    use crate::pair_hmm::{
        qual_to_trans_probs, DELETION_TO_DELETION, INDEL_TO_MATCH, INSERTION_TO_INSERTION,
        MATCH_TO_DELETION, MATCH_TO_INSERTION, MATCH_TO_MATCH, TRANS_PROB_ARRAY_LENGTH,
        TRISTATE_CORRECTION,
    };

    /// `computeReadLikelihoodGivenHaplotypeLog10` transcribed: the six matrices whole, one pair.
    #[allow(clippy::too_many_arguments)]
    fn transcription(
        haplotype: &[u8],
        haplotype_pd: &[u8],
        read: &[u8],
        read_quals: &[u8],
        insertion_quals: &[u8],
        deletion_quals: &[u8],
        gap_continuation: &[u8],
    ) -> Result<f64, String> {
        let padded_read = read.len() + 1;
        let padded_haplotype = haplotype.len() + 1;
        let zeros = || vec![vec![0.0f64; padded_haplotype]; padded_read];
        let (mut matches, mut insertions, mut deletions) = (zeros(), zeros(), zeros());
        let (mut branch_matches, mut branch_insertions, mut branch_deletions) =
            (zeros(), zeros(), zeros());

        let initial = initial_condition() / haplotype.len() as f64;
        for cell in deletions[0].iter_mut() {
            *cell = initial;
        }

        let mut transitions = vec![[0.0f64; TRANS_PROB_ARRAY_LENGTH]; padded_read];
        for index in 0..read.len() {
            transitions[index + 1] = qual_to_trans_probs(
                insertion_quals[index],
                deletion_quals[index],
                gap_continuation[index],
            );
        }

        // `initializePriors`.
        let mut priors = zeros();
        for i in 0..read.len() {
            let x = read[i];
            let qual = read_quals[i];
            for j in 0..haplotype.len() {
                let y = haplotype[j];
                let matching =
                    x == y || x == b'N' || y == b'N' || is_base_pd_matching(x, haplotype_pd[j])?;
                priors[i + 1][j + 1] = if matching {
                    qual_to_prob(f64::from(qual))
                } else {
                    qual_to_error_prob(f64::from(qual)) / TRISTATE_CORRECTION
                };
            }
        }

        let del_end = |j: usize| haplotype_pd[j - 1] & pd_bytes::DEL_END == pd_bytes::DEL_END;
        let mut state = HmmState::Normal;
        for i in 1..padded_read {
            let t = transitions[i];
            for j in 1..padded_haplotype {
                match state {
                    HmmState::Normal | HmmState::InsideDel => {
                        if state == HmmState::Normal {
                            branch_matches[i][j] = matches[i][j - 1];
                            branch_deletions[i][j] = deletions[i][j - 1];
                            branch_insertions[i][j] = insertions[i][j - 1];
                        } else {
                            branch_matches[i][j] = branch_matches[i][j - 1];
                            branch_deletions[i][j] = branch_deletions[i][j - 1];
                            branch_insertions[i][j] = branch_insertions[i][j - 1];
                        }
                        matches[i][j] = priors[i][j]
                            * (matches[i - 1][j - 1] * t[MATCH_TO_MATCH]
                                + insertions[i - 1][j - 1] * t[INDEL_TO_MATCH]
                                + deletions[i - 1][j - 1] * t[INDEL_TO_MATCH]);
                        deletions[i][j] = matches[i][j - 1] * t[MATCH_TO_DELETION]
                            + deletions[i][j - 1] * t[DELETION_TO_DELETION];
                    }
                    HmmState::AfterDel => {
                        branch_matches[i][j] = branch_matches[i][j - 1].max(matches[i][j - 1]);
                        branch_deletions[i][j] =
                            branch_deletions[i][j - 1].max(deletions[i][j - 1]);
                        branch_insertions[i][j] =
                            branch_insertions[i][j - 1].max(insertions[i][j - 1]);
                        matches[i][j] = priors[i][j]
                            * (branch_matches[i - 1][j - 1].max(matches[i - 1][j - 1])
                                * t[MATCH_TO_MATCH]
                                + branch_insertions[i - 1][j - 1].max(insertions[i - 1][j - 1])
                                    * t[INDEL_TO_MATCH]
                                + branch_deletions[i - 1][j - 1].max(deletions[i - 1][j - 1])
                                    * t[INDEL_TO_MATCH]);
                        deletions[i][j] = branch_matches[i][j - 1].max(matches[i][j - 1])
                            * t[MATCH_TO_DELETION]
                            + branch_deletions[i][j - 1].max(deletions[i][j - 1])
                                * t[DELETION_TO_DELETION];
                    }
                }
                insertions[i][j] = if del_end(j) {
                    branch_matches[i - 1][j].max(matches[i - 1][j]) * t[MATCH_TO_INSERTION]
                        + branch_insertions[i - 1][j].max(insertions[i - 1][j])
                            * t[INSERTION_TO_INSERTION]
                } else {
                    matches[i - 1][j] * t[MATCH_TO_INSERTION]
                        + insertions[i - 1][j] * t[INSERTION_TO_INSERTION]
                };
                if state == HmmState::AfterDel {
                    state = HmmState::Normal;
                }
                if haplotype_pd[j - 1] & pd_bytes::DEL_START == pd_bytes::DEL_START {
                    state = HmmState::InsideDel;
                }
                if del_end(j) {
                    state = HmmState::AfterDel;
                }
            }
        }

        let end = padded_read - 1;
        let mut total = 0.0;
        for j in 1..padded_haplotype {
            total += matches[end][j] + insertions[end][j];
        }
        checked(total, haplotype, read)
    }

    #[test]
    fn every_lane_has_the_bits_of_its_own_pair() {
        let mut random = JavaRandom::new(3);
        let mut refused = 0;
        for round in 0..400 {
            let below = |random: &mut JavaRandom, n: i32| random.next_int_bound(n);
            let base = |random: &mut JavaRandom| b"ACGTACGTACGTACGTN"[below(random, 17) as usize];
            let length = 1 + below(&mut random, 90) as usize;
            let haplotype: Vec<u8> = (0..length).map(|_| base(&mut random)).collect();
            // Deletions that nest, touch, start without an end and end without a start, too.
            let pd: Vec<u8> = (0..length)
                .map(|_| match below(&mut random, 12) {
                    0 => pd_bytes::SNP | (pd_bytes::A << below(&mut random, 4)),
                    1 => pd_bytes::DEL_START,
                    2 => pd_bytes::DEL_END,
                    3 => pd_bytes::DEL_START | pd_bytes::DEL_END,
                    _ => 0,
                })
                .map(|pd| {
                    if round % 5 == 0 {
                        pd & pd_bytes::SNP
                    } else {
                        pd
                    }
                })
                .collect();
            let reads: Vec<[Vec<u8>; 5]> = (0..1 + below(&mut random, 11))
                .map(|_| {
                    let from = below(&mut random, length as i32) as usize;
                    let mut bases = haplotype[from..].to_vec();
                    bases.truncate(below(&mut random, 60) as usize);
                    for read_base in &mut bases {
                        match below(&mut random, 200) {
                            0..=9 => *read_base = base(&mut random),
                            10 => *read_base = b'R',
                            _ => {}
                        }
                    }
                    let mut quals = |low: i32, span: i32| -> Vec<u8> {
                        (bases.iter())
                            .map(|_| (low + below(&mut random, span)) as u8)
                            .collect()
                    };
                    let (q, i, d, g) = (quals(2, 40), quals(10, 40), quals(10, 40), quals(10, 5));
                    [bases, q, i, d, g]
                })
                .collect();
            let lanes: Vec<HmmRead<'_>> = (reads.iter())
                .map(|[bases, quals, insertion, deletion, gap]| HmmRead {
                    bases,
                    quals,
                    insertion_quals: insertion,
                    deletion_quals: deletion,
                    gap_continuation: gap,
                })
                .collect();
            let answers = pd_reads_likelihoods_given_haplotype_log10(&haplotype, &pd, &lanes);
            for ([bases, q, i, d, g], answer) in reads.iter().zip(answers) {
                let expected = transcription(&haplotype, &pd, bases, q, i, d, g);
                refused += usize::from(expected.is_err());
                assert_eq!(
                    answer.map(f64::to_bits),
                    expected.map(f64::to_bits),
                    "round {round}"
                );
            }
        }
        assert!(refused > 10, "{refused}");
    }

    /// `serial_total` is the Java recursion, but for what a refusal leaves behind.
    #[test]
    fn the_scalar_tail_is_the_java_order_until_a_base_it_does_not_know() {
        let haplotype = b"ACGTTGCAACGGTTACCA";
        let mut pd = [0; 18];
        (pd[3], pd[7], pd[9]) = (pd_bytes::DEL_START, pd_bytes::DEL_END, pd_bytes::SNP);
        pd[17] = pd_bytes::DEL_START;
        let quals = [30, 12, 45, 8, 27, 33, 10, 39];
        let total = |bases: &[u8]| {
            let read = HmmRead {
                bases,
                quals: &quals,
                insertion_quals: &quals,
                deletion_quals: &quals,
                gap_continuation: &quals,
            };
            let lanes = totals::<Java>(&GKL_TABLES, haplotype, &pd, &[read]);
            (serial_total(haplotype, &pd, &read), lanes[0].clone())
        };
        let (serial, lanes) = total(b"ACGTAACG");
        assert_eq!(Ok(serial), lanes);
        // The odd base's own row keeps the priors up to column nine; no later row has any.
        let (stopped, lanes) = total(b"ACGTRACG");
        assert!(lanes.is_err());
        assert!(stopped > 0.0 && stopped < serial, "{stopped} {serial}");
    }
}
