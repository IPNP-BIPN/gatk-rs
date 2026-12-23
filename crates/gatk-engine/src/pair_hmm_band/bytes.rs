//! Sixteen bytes at a time, in the instructions every arm64 (NEON) and x86-64 (SSE2) processor has.
//! The compiler does not find them from loops over `[u8; 16]`: a register took it ten times as long.

/// The bytes of a register.
pub const LANES: usize = 16;

/// How much less than the lesser of two costs that of the sum is, in half bits, by how far they are
/// apart: `2^(n / 2) >= 1 + 2^(-apart / 2)`. From 16 on the sum is a 256th more at the most.
const NEAR: [u8; LANES] = [2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1];

#[cfg(target_arch = "aarch64")]
mod register {
    use std::arch::aarch64::*;
    pub type Register = uint8x16_t;

    #[inline(always)]
    pub fn splat(value: u8) -> Register {
        // SAFETY: NEON is part of every arm64 processor.
        unsafe { vdupq_n_u8(value) }
    }
    #[inline(always)]
    pub fn add(a: Register, b: Register) -> Register {
        // SAFETY: as in `splat`.
        unsafe { vqaddq_u8(a, b) }
    }
    #[inline(always)]
    pub fn sub(a: Register, b: Register) -> Register {
        // SAFETY: as in `splat`.
        unsafe { vqsubq_u8(a, b) }
    }
    #[inline(always)]
    pub fn min(a: Register, b: Register) -> Register {
        // SAFETY: as in `splat`.
        unsafe { vminq_u8(a, b) }
    }
    #[inline(always)]
    pub fn and(a: Register, b: Register) -> Register {
        // SAFETY: as in `splat`.
        unsafe { vandq_u8(a, b) }
    }
    #[inline(always)]
    pub fn or(a: Register, b: Register) -> Register {
        // SAFETY: as in `splat`.
        unsafe { vorrq_u8(a, b) }
    }
    #[inline(always)]
    pub fn apart(a: Register, b: Register) -> Register {
        // SAFETY: as in `splat`.
        unsafe { vabdq_u8(a, b) }
    }
    /// 0 for the lanes of `index` over 15.
    #[inline(always)]
    pub fn pick(table: Register, index: Register) -> Register {
        // SAFETY: as in `splat`.
        unsafe { vqtbl1q_u8(table, index) }
    }
    #[inline(always)]
    pub fn from<const N: i32, const REST: i32>(a: Register, b: Register) -> Register {
        // SAFETY: as in `splat`.
        unsafe { vextq_u8::<N>(a, b) }
    }
    #[inline(always)]
    pub fn first(a: Register) -> Register {
        // SAFETY: as in `splat`.
        unsafe { vdupq_laneq_u8::<0>(a) }
    }
    #[inline(always)]
    pub fn last(a: Register) -> Register {
        // SAFETY: as in `splat`.
        unsafe { vdupq_laneq_u8::<15>(a) }
    }
    /// The bits of a lane in what `below` gives.
    pub const BITS: u32 = 4;
    #[inline(always)]
    pub fn below(a: Register, limit: Register) -> u64 {
        // SAFETY: as in `splat`.
        unsafe {
            let pairs = vreinterpretq_u16_u8(vcltq_u8(a, limit));
            vget_lane_u64::<0>(vreinterpret_u64_u8(vshrn_n_u16::<4>(pairs)))
        }
    }
}

#[cfg(target_arch = "x86_64")]
mod register {
    use std::arch::x86_64::*;
    pub type Register = __m128i;

    #[inline(always)]
    pub fn splat(value: u8) -> Register {
        // SAFETY: SSE2 is part of every x86-64 processor.
        unsafe { _mm_set1_epi8(value as i8) }
    }
    #[inline(always)]
    pub fn add(a: Register, b: Register) -> Register {
        // SAFETY: as in `splat`.
        unsafe { _mm_adds_epu8(a, b) }
    }
    #[inline(always)]
    pub fn sub(a: Register, b: Register) -> Register {
        // SAFETY: as in `splat`.
        unsafe { _mm_subs_epu8(a, b) }
    }
    #[inline(always)]
    pub fn min(a: Register, b: Register) -> Register {
        // SAFETY: as in `splat`.
        unsafe { _mm_min_epu8(a, b) }
    }
    #[inline(always)]
    pub fn and(a: Register, b: Register) -> Register {
        // SAFETY: as in `splat`.
        unsafe { _mm_and_si128(a, b) }
    }
    #[inline(always)]
    pub fn or(a: Register, b: Register) -> Register {
        // SAFETY: as in `splat`.
        unsafe { _mm_or_si128(a, b) }
    }
    #[inline(always)]
    pub fn apart(a: Register, b: Register) -> Register {
        // SAFETY: as in `splat`.
        unsafe { _mm_or_si128(_mm_subs_epu8(a, b), _mm_subs_epu8(b, a)) }
    }
    /// 0 for the lanes of `index` over 15.
    #[inline(always)]
    pub fn pick(table: Register, index: Register) -> Register {
        // SAFETY: a band is only counted where AVX2 was detected, which has SSSE3.
        unsafe { _mm_shuffle_epi8(table, _mm_adds_epu8(index, _mm_set1_epi8(112))) }
    }
    #[inline(always)]
    pub fn from<const N: i32, const REST: i32>(a: Register, b: Register) -> Register {
        // SAFETY: as in `splat`.
        unsafe { _mm_or_si128(_mm_srli_si128::<N>(a), _mm_slli_si128::<REST>(b)) }
    }
    #[inline(always)]
    pub fn first(a: Register) -> Register {
        // SAFETY: as in `pick`.
        unsafe { _mm_shuffle_epi8(a, _mm_setzero_si128()) }
    }
    #[inline(always)]
    pub fn last(a: Register) -> Register {
        // SAFETY: as in `pick`.
        unsafe { _mm_shuffle_epi8(a, _mm_set1_epi8(15)) }
    }
    /// The bits of a lane in what `below` gives.
    pub const BITS: u32 = 1;
    #[inline(always)]
    pub fn below(a: Register, limit: Register) -> u64 {
        // SAFETY: as in `splat`.
        let others = unsafe { _mm_movemask_epi8(_mm_cmpeq_epi8(_mm_min_epu8(a, limit), limit)) };
        u64::from(!others as u16)
    }
}

/// The same without the processor's instructions, for the targets that have neither.
#[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
mod register {
    use super::LANES;
    pub type Register = [u8; LANES];

    fn both(a: Register, b: Register, f: impl Fn(u8, u8) -> u8) -> Register {
        std::array::from_fn(|k| f(a[k], b[k]))
    }
    pub fn splat(value: u8) -> Register {
        [value; LANES]
    }
    pub fn add(a: Register, b: Register) -> Register {
        both(a, b, u8::saturating_add)
    }
    pub fn sub(a: Register, b: Register) -> Register {
        both(a, b, u8::saturating_sub)
    }
    pub fn min(a: Register, b: Register) -> Register {
        both(a, b, u8::min)
    }
    pub fn and(a: Register, b: Register) -> Register {
        both(a, b, |a, b| a & b)
    }
    pub fn or(a: Register, b: Register) -> Register {
        both(a, b, |a, b| a | b)
    }
    pub fn apart(a: Register, b: Register) -> Register {
        both(a, b, u8::abs_diff)
    }
    pub fn pick(table: Register, index: Register) -> Register {
        index.map(|k| table.get(usize::from(k)).copied().unwrap_or(0))
    }
    pub fn from<const N: i32, const REST: i32>(a: Register, b: Register) -> Register {
        std::array::from_fn(|k| {
            let k = k + N as usize;
            if k < LANES {
                a[k]
            } else {
                b[k - LANES]
            }
        })
    }
    pub fn first(a: Register) -> Register {
        splat(a[0])
    }
    pub fn last(a: Register) -> Register {
        splat(a[LANES - 1])
    }
    pub const BITS: u32 = 1;
    pub fn below(a: Register, limit: Register) -> u64 {
        (0..LANES).map(|k| u64::from(a[k] < limit[k]) << k).sum()
    }
}

/// A register of bytes, one a diagonal: costs, or sets of letters.
#[derive(Clone, Copy)]
#[repr(transparent)]
pub struct Bytes(register::Register);

#[inline(always)]
fn bytes(register: register::Register) -> [u8; LANES] {
    // SAFETY: both are sixteen bytes, and every value of either is one of the other.
    unsafe { std::mem::transmute(register) }
}

impl From<[u8; LANES]> for Bytes {
    #[inline(always)]
    fn from(value: [u8; LANES]) -> Self {
        // SAFETY: as in `bytes`.
        Bytes(unsafe { std::mem::transmute::<[u8; LANES], register::Register>(value) })
    }
}

impl From<Bytes> for [u8; LANES] {
    #[inline(always)]
    fn from(value: Bytes) -> Self {
        bytes(value.0)
    }
}

/// The bytes of a row of registers, to load others from that begin at any of them.
#[inline(always)]
pub fn row(registers: &[Bytes]) -> &[u8] {
    // SAFETY: a `Bytes` is one register, which is sixteen bytes that may have any value.
    unsafe {
        std::slice::from_raw_parts(registers.as_ptr().cast(), std::mem::size_of_val(registers))
    }
}

impl Bytes {
    /// The sixteen bytes of a row from `place` on.
    #[inline(always)]
    pub fn at(row: &[u8], place: usize) -> Self {
        let bytes: [u8; LANES] = row[place..place + LANES].try_into().expect("a register");
        bytes.into()
    }
    #[inline(always)]
    pub fn splat(value: u8) -> Self {
        Bytes(register::splat(value))
    }
    /// The sums, 255 at most.
    #[inline(always)]
    pub fn plus(self, other: Self) -> Self {
        Bytes(register::add(self.0, other.0))
    }
    /// The differences, 0 at least.
    #[inline(always)]
    pub fn minus(self, other: Self) -> Self {
        Bytes(register::sub(self.0, other.0))
    }
    #[inline(always)]
    pub fn min(self, other: Self) -> Self {
        Bytes(register::min(self.0, other.0))
    }
    #[inline(always)]
    pub fn and(self, other: Self) -> Self {
        Bytes(register::and(self.0, other.0))
    }
    #[inline(always)]
    pub fn or(self, other: Self) -> Self {
        Bytes(register::or(self.0, other.0))
    }
    /// The lanes of `self` that the lanes of `index` name, 0 for those over 15.
    #[inline(always)]
    pub fn pick(self, index: Self) -> Self {
        Bytes(register::pick(self.0, index.0))
    }
    /// The cost of a sum of two shares, or less, but for a 256th of it: see [`NEAR`].
    #[inline(always)]
    pub fn less_near(self, other: Self) -> Self {
        let apart = Bytes(register::apart(self.0, other.0));
        self.min(other).minus(Bytes::from(NEAR).pick(apart))
    }
    /// The lanes from the `N`th on, then the first of `next`; `REST` is what `N` leaves of sixteen.
    #[inline(always)]
    pub fn on_from<const N: i32, const REST: i32>(self, next: Self) -> Self {
        const { assert!(N + REST == LANES as i32) };
        Bytes(register::from::<N, REST>(self.0, next.0))
    }
    /// The first lane in every lane.
    #[inline(always)]
    pub fn first(self) -> Self {
        Bytes(register::first(self.0))
    }
    /// The last lane in every lane.
    #[inline(always)]
    pub fn last(self) -> Self {
        Bytes(register::last(self.0))
    }
    #[inline(always)]
    pub fn least(self) -> u8 {
        bytes(self.0).into_iter().fold(u8::MAX, u8::min)
    }
    #[inline(always)]
    pub fn lane(&self, lane: usize) -> u8 {
        row(std::slice::from_ref(self))[lane]
    }
    /// The first and the last lane that are under `limit`.
    #[inline(always)]
    pub fn below(self, limit: u8) -> Option<(usize, usize)> {
        let mask = register::below(self.0, register::splat(limit));
        (mask != 0).then(|| {
            let last = u64::BITS - 1 - mask.leading_zeros();
            (
                (mask.trailing_zeros() / register::BITS) as usize,
                (last / register::BITS) as usize,
            )
        })
    }
}
