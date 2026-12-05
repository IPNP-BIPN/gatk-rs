//! `BaseUtils`, ported from `org.broadinstitute.hellbender.utils.BaseUtils` (GATK 4.7.0.0;
//! `BaseUtils.java` is unchanged since 4.6.2.0).
//!
//! The four functions that turn a base into a number and back. They live in one module because a
//! second copy of them is a second definition of what a base is, and three of them have a case a
//! reader would not guess:
//!
//!  * [`simple_base_to_base_index`] maps `*` to `A`, so a wildcard is a base as far as every caller
//!    is concerned, while `N` is not;
//!  * [`base_index_to_simple_base`] answers `.` for anything outside `0..=3` rather than failing;
//!  * [`simple_complement`] **uppercases**: the complement of `a` is `T`, not `t`. htsjdk's
//!    `SequenceUtil.complement` preserves case, and the two are not interchangeable.
//!
//! # Reading this file without reading Rust
//!
//! - `u8` is an unsigned byte. Java's `byte` is signed, which is why the reference masks with
//!   `& 0xff` before it indexes its table; a `u8` needs no mask.
//! - `b'A'` is the byte value of the character `A`, Java's `(byte) 'A'`.
//! - `match` is Java's `switch` without fall-through. `b'A' | b'a'` is two case labels sharing one
//!   arm, and `_` (or a bare name such as `other`) is `default`. The compiler refuses a `match`
//!   that leaves a value uncovered. The tests write the reference's `switch` out this way and
//!   check every table below against it.
//! - `i32` is Java's `int`; a function's last expression is its return value.
//! - `const NAME: [T; 256] = { .. };` is a table the compiler computes once, as Java's `static`
//!   block fills a `static final` array once when the class loads. `[-1i8; 256]` is 256 copies of
//!   `-1`, Java's `Arrays.fill`. Nothing can write to a `const` afterwards.
//! - `table[byte as usize]`: `as usize` widens the byte to an index. A `u8` is `0..=255`, so it
//!   always indexes a 256-entry table and the lookup cannot run off its end; this is the reason
//!   the tables are exactly 256 entries long.
//! - Inside a `const` block, `while` stands in for `for`, which Rust does not allow there.
//!
//! Why tables at all: the base-quality recalibration's context covariate looks up every base of
//! every read, and complements every reverse-strand read. A table answers each byte
//! with one load where the `match` was a chain of comparisons; the answers are the same bytes.

/// `BaseUtils.simpleBaseToBaseIndex`.
///
/// `A`, `C`, `G` and `T` in either case, plus one entry that is not a base at all: the wildcard `*`
/// maps to `A`. Everything else, `N` included, is `-1`.
///
/// The reference is a 256-entry table filled with `-1` and then set for these nine bytes, one of
/// them with its own note:
///
/// ```java
/// baseIndexMap['*'] = Base.A.ordinal();    // the wildcard character counts as an A
/// ```
///
/// `BASE_INDEX` is that table, filled the same way. The class's other table,
/// `baseIndexWithIupacMap`, sets `*` back to `-1` and maps the IUPAC codes to `N`; only
/// `convertIUPACtoN` reads it, and nothing here does.
pub fn simple_base_to_base_index(base: u8) -> i32 {
    // `as i32` widens the stored `i8` with its sign, so `-1` stays `-1`.
    BASE_INDEX[base as usize] as i32
}

/// [`simple_base_to_base_index`] for every byte, looked up rather than matched: the context
/// covariate asks it of every base of every read.
///
/// `i8` rather than Java's `int`: the values are `-1..=3`, and a quarter of the size keeps the
/// whole table in four cache lines.
const BASE_INDEX: [i8; 256] = {
    // `Arrays.fill(baseIndexMap, -1)`: every byte is "not a base" until it is set below.
    let mut table = [-1i8; 256];
    // `Base.A.ordinal()` is 0, in either case.
    table[b'A' as usize] = 0;
    table[b'a' as usize] = 0;
    // "the wildcard character counts as an A", the reference's own note.
    table[b'*' as usize] = 0;
    // `Base.C.ordinal()`, 1.
    table[b'C' as usize] = 1;
    table[b'c' as usize] = 1;
    // `Base.G.ordinal()`, 2.
    table[b'G' as usize] = 2;
    table[b'g' as usize] = 2;
    // `Base.T.ordinal()`, 3.
    table[b'T' as usize] = 3;
    table[b't' as usize] = 3;
    // A block's last expression is its value: the finished table.
    table
};

/// `BaseUtils.baseIndexToSimpleBase`: the inverse, with `.` for every index it does not know.
///
/// It does not fail, and the `.` is only reached by an index outside `0..=3`.
/// `ContextCovariate::context_from_key` never produces one: it reads each index through a two-bit
/// mask, so a key whose low four bits claim more bases than were written decodes the extra ones
/// as `A`, not as `.`. Its test pins that: key 4095 answers `TTTTAAAAAAAAAAA`, with no dot in it.
pub fn base_index_to_simple_base(base_index: i32) -> u8 {
    match base_index {
        0 => b'A',
        1 => b'C',
        2 => b'G',
        3 => b'T',
        _ => b'.',
    }
}

/// `BaseUtils.simpleComplement`: **uppercasing**, and the identity on anything else.
///
/// The reference's `switch` returns `'T'` for both `'A'` and `'a'`, and so on for the other three;
/// `default: return base;` is `COMPLEMENT`'s identity fill, so `N`, `n` and `*` come back
/// unchanged and in their own case.
pub fn simple_complement(base: u8) -> u8 {
    // A `u8` indexes all 256 entries, so every byte has an answer, as every byte has a `case` or
    // the `default` in the reference.
    COMPLEMENT[base as usize]
}

/// [`simple_complement`] for every byte: upper-case complements of ACGT in either case, every
/// other byte itself.
const COMPLEMENT: [u8; 256] = {
    // `default: return base;` first: every byte maps to itself, which is what `N`, `n`, `*` and
    // every non-base byte keep.
    let mut table = [0u8; 256];
    let mut byte = 0;
    while byte < 256 {
        table[byte] = byte as u8;
        byte += 1;
    }
    // `case 'A': case 'a': return 'T';`: both cases give the UPPER-case complement.
    table[b'A' as usize] = b'T';
    table[b'a' as usize] = b'T';
    // `case 'C': case 'c': return 'G';`
    table[b'C' as usize] = b'G';
    table[b'c' as usize] = b'G';
    // `case 'G': case 'g': return 'C';`
    table[b'G' as usize] = b'C';
    table[b'g' as usize] = b'C';
    // `case 'T': case 't': return 'A';`
    table[b'T' as usize] = b'A';
    table[b't' as usize] = b'A';
    table
};

/// `BaseUtils.simpleReverseComplement`: a new array, the input read backwards and complemented.
///
/// The reference fills `rcbases[i] = simpleComplement(bases[bases.length - 1 - i])`. Here
/// `.iter().rev()` walks the input from its last byte, `.map(..)` complements each, and
/// `.collect()` gathers them into a new `Vec<u8>` (Java's `byte[]`, growable). `|b| ...` is a
/// closure, Java's lambda, and `*b` reads the byte the iterator lends rather than the reference to
/// it. `&[u8]` is a borrowed, read-only view of the caller's array, which is left untouched.
pub fn simple_reverse_complement(bases: &[u8]) -> Vec<u8> {
    bases.iter().rev().map(|b| simple_complement(*b)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_tables_answer_what_the_reference_matches() {
        // Every one of the 256 bytes, against the reference's `switch` and table written out as
        // `match`es: the tables must agree on the bytes no other test names, too.
        for byte in 0..=255u8 {
            // `simpleBaseToBaseIndex`'s nine bytes, `-1` for the rest.
            let index = match byte {
                b'A' | b'a' | b'*' => 0,
                b'C' | b'c' => 1,
                b'G' | b'g' => 2,
                b'T' | b't' => 3,
                _ => -1,
            };
            // `simpleComplement`'s `switch`, case by case.
            let complement = match byte {
                b'A' | b'a' => b'T',
                b'C' | b'c' => b'G',
                b'G' | b'g' => b'C',
                b'T' | b't' => b'A',
                other => other,
            };
            assert_eq!(simple_base_to_base_index(byte), index, "{byte}");
            assert_eq!(simple_complement(byte), complement, "{byte}");
        }
    }

    #[test]
    fn a_wildcard_is_an_a_and_an_n_is_nothing() {
        assert_eq!(simple_base_to_base_index(b'*'), 0);
        assert_eq!(simple_base_to_base_index(b'A'), 0);
        assert_eq!(simple_base_to_base_index(b'N'), -1);
        assert_eq!(simple_base_to_base_index(b'n'), -1);
    }

    #[test]
    fn an_unknown_index_is_a_dot_and_not_a_failure() {
        assert_eq!(base_index_to_simple_base(3), b'T');
        assert_eq!(base_index_to_simple_base(4), b'.');
        assert_eq!(base_index_to_simple_base(-1), b'.');
    }

    #[test]
    fn the_complement_uppercases() {
        assert_eq!(simple_complement(b'a'), b'T');
        assert_eq!(simple_complement(b'N'), b'N');
        assert_eq!(simple_reverse_complement(b"acgt"), b"ACGT".to_vec());
    }
}
