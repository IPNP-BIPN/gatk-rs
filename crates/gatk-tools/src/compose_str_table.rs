//! `ComposeSTRTableFile`, ported from the tool and `STRDecimationTable` (GATK 4.6.2.0).
//!
//! A reference scanned for short tandem repeats, every site reported with the period and the number
//! of repeats that fit it best. The zip the tool writes is not ported; the sites in it are.
//!
//! # The scan does not look at a position twice, and the sites still overlap
//!
//! ```java
//! for (long pos = seqStart; pos <= seqEnd; pos++) {
//!     final BestPeriodRepeat best = findBestPeriodRepeatCombination(...);
//!     if (best != null) { pos = best.end; emitOrDecimateSTR(...); }
//! }
//! ```
//!
//! The loop jumps past the site it found, so no position starts a search twice. But the search
//! itself reaches BACKWARDS from the position that started it, so the next site can begin at a base
//! the previous one ended on: a homopolymer ending at 9 and a dinucleotide repeat beginning at 9
//! are both reported.
//!
//! # The best period is the one with the most repeats
//!
//! ```java
//! if (newRepeats > repeats || (newRepeats == repeats && newPeriod < period)) { ... }
//! ```
//!
//! Ties go to the shorter period, and the repeat count is an integer division of the span by the
//! period, so trailing bases that do not complete a unit sit inside the interval and count for
//! nothing.
//!
//! # The mask starts at the contig's index
//!
//! ```java
//! for (final int[] masks : nextMasks[i]) { Arrays.fill(masks, i); }
//! ```
//!
//! The counter that decides decimation is per contig, per period and per capped repeat, and it
//! starts at the contig's INDEX rather than at zero. So the first site of the second contig carries
//! mask 1, and under the default table that is what removes it while the same repeat on the first
//! contig is kept.
//!
//! # And the cap changes the mask
//!
//! The counter is indexed by `min(maxRepeat, repeats)`, so lowering `--max-repeat` makes distinct
//! sites share a counter. The masks change, and with them which sites decimation removes, though
//! the repeat REPORTED is never capped.

/// `STRDecimationTable.DEFAULT_DECIMATION_MATRIX`.
pub const DEFAULT_DECIMATION_MATRIX: &[&[i32]] = &[
    &[0],
    &[0, 10, 10, 9, 8, 7, 5, 3, 1, 0],
    &[0, 0, 9, 6, 3, 0],
    &[0, 0, 8, 4, 1, 0],
    &[0, 0, 6, 0],
    &[0, 0, 5, 0],
    &[0, 0, 4, 0],
    &[0, 0, 1, 0],
    &[0],
];

/// `STRDecimationTable`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DecimationTable {
    /// The bits per period and repeat, as given; what `print` writes and `decimationBit` reads.
    matrix: Vec<Vec<i32>>,
    /// `(1 << bits) - 1` per entry, computed as an int shift exactly as the reference does.
    masks: Vec<Vec<i64>>,
}

/// What reading a decimation file refuses, with the reference's own wording.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum DecimationError {
    /// `UserException.BadInput`.
    BadInput(String),
}

impl DecimationTable {
    /// `STRDecimationTable.DEFAULT`.
    pub fn default_table() -> Self {
        DecimationTable::from_matrix(DEFAULT_DECIMATION_MATRIX)
    }

    /// `STRDecimationTable.NONE`, whose matrix is a single zero, so nothing past period zero is
    /// ever decimated.
    pub fn none() -> Self {
        DecimationTable::from_rows(vec![vec![0]])
    }

    pub fn from_matrix(matrix: &[&[i32]]) -> Self {
        DecimationTable::from_rows(matrix.iter().map(|row| row.to_vec()).collect())
    }

    pub fn from_rows(matrix: Vec<Vec<i32>>) -> Self {
        let masks = matrix
            .iter()
            .map(|row| {
                row.iter()
                    .map(|bits| i64::from(1i32.wrapping_shl(*bits as u32).wrapping_sub(1)))
                    .collect()
            })
            .collect();
        DecimationTable { matrix, masks }
    }

    /// `new STRDecimationTable(spec)` over a file's text: the lines that are neither blank nor a
    /// `#` comment, each split on runs of whitespace.
    ///
    /// `path` is only what the messages quote.
    pub fn parse(text: &str, path: &str) -> Result<Self, DecimationError> {
        let rows: Vec<Vec<&str>> = text
            .lines()
            .filter(|line| !line.starts_with('#') && !line.trim().is_empty())
            .map(split_on_whitespace)
            .collect();
        if rows.is_empty() {
            return Ok(DecimationTable::from_rows(Vec::new()));
        }
        let mut matrix = Vec::new();
        let mut total = 0;
        for (i, row) in rows.iter().enumerate() {
            let mut values = Vec::new();
            for (j, cell) in row.iter().enumerate() {
                let bad = |details: &str| {
                    DecimationError::BadInput(format!(
                        "bad decimation value found in {path} for period and repeats ({i}, {j}) \
                         with string ({cell}): {details}"
                    ))
                };
                let value: i32 = cell
                    .parse()
                    .map_err(|_| bad("not a valid double literal"))?;
                if value < 0 {
                    return Err(bad("negatives are not allowed"));
                }
                values.push(value);
                total += 1;
            }
            matrix.push(values);
        }
        if total == 0 {
            return Err(DecimationError::BadInput(format!(
                "the input decimation matrix does contain any values:{path}"
            )));
        }
        Ok(DecimationTable::from_rows(matrix))
    }

    /// `print`: each row's values joined by tabs, one row per line.
    pub fn print(&self) -> String {
        let mut out = String::new();
        for row in &self.matrix {
            let cells: Vec<String> = row.iter().map(|value| value.to_string()).collect();
            out.push_str(&cells.join("\t"));
            out.push('\n');
        }
        out
    }

    /// `decimationBit`, zero past the end of the table.
    pub fn decimation_bit(&self, period: usize, repeats: usize) -> i32 {
        self.matrix
            .get(period)
            .and_then(|row| row.get(repeats))
            .copied()
            .unwrap_or(0)
    }

    /// `decimate`: a bit test, so it keeps one site in every 2^n rather than a fraction.
    ///
    /// A period or a repeat past the end of the table is never decimated.
    pub fn decimate(&self, mask: i64, period: usize, repeats: usize) -> bool {
        let Some(row) = self.masks.get(period) else {
            return false;
        };
        let Some(right) = row.get(repeats) else {
            return false;
        };
        ((mask as i32) & (*right as i32)) != 0 || ((mask >> 32) & (right >> 32)) != 0
    }
}

/// `String.split("\\s+")`: a leading run of whitespace leaves an empty first field, a trailing one
/// leaves nothing.
fn split_on_whitespace(line: &str) -> Vec<&str> {
    let mut fields: Vec<&str> = line.split(char::is_whitespace).collect();
    let leading_empty = fields.first().is_some_and(|field| field.is_empty());
    fields = std::iter::once(if leading_empty { Some("") } else { None })
        .flatten()
        .chain(fields.into_iter().filter(|field| !field.is_empty()))
        .collect();
    fields
}

/// `decode` for every byte, zero where it is `None`: the scan codes each base with it.
const DECODED: [u8; 256] = {
    let mut table = [0u8; 256];
    let letters = b"ACGTUMRWSYKVHDBN";
    let mut i = 0;
    while i < letters.len() {
        let upper = letters[i];
        // U decodes to the same value as T.
        let decoded = if upper == b'U' { b'T' } else { upper };
        table[upper as usize] = decoded;
        table[upper.to_ascii_lowercase() as usize] = decoded;
        i += 1;
    }
    table
};

/// The IUPAC letters the reference decodes, upper or lower case.
fn decode(base: u8) -> Option<u8> {
    match DECODED[base as usize] {
        0 => None,
        decoded => Some(decoded),
    }
}

/// `Nucleotide.isStandard`, of a base or of its code.
fn is_standard(base: u8) -> bool {
    const STANDARD: [bool; 256] = {
        let mut table = [false; 256];
        let mut byte = 0;
        while byte < 256 {
            table[byte] = matches!(DECODED[byte], b'A' | b'C' | b'G' | b'T');
            byte += 1;
        }
        table
    };
    STANDARD[base as usize]
}

/// A contig's bases coded so that `Nucleotide.same` of two of them is an equality of bytes: the
/// decoded letters, and for a byte that decodes to none, which is the same as nothing, not even
/// itself, one of 128 values that the bytes within a period of it do not share.
fn coded(mut bases: Vec<u8>) -> Vec<u8> {
    for (at, base) in bases.iter_mut().enumerate() {
        *base = decode(*base).unwrap_or(0x80 | (at & 0x7f) as u8);
    }
    bases
}

/// `BestPeriodRepeat`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Best {
    pub period: usize,
    pub repeats: usize,
    /// One-based and closed, as the reference keeps them.
    pub start: i64,
    pub end: i64,
}

impl Best {
    fn new(period: usize, start: i64, end: i64) -> Self {
        Best {
            period,
            repeats: ((end - start + 1) / period as i64) as usize,
            start,
            end,
        }
    }
}

/// How many bases before `at`, and from it on, are the same as the one `period` further.
///
/// Eight bases at once each way, which is as far as nearly every run goes.
fn runs(codes: &[u8], at: usize, period: usize) -> (usize, usize) {
    let (mut before, mut after) = (0, 0);
    if at >= 8 && at + period + 8 <= codes.len() {
        let word = |from: usize| {
            let bytes = codes[from..from + 8].try_into().expect("eight bytes");
            u64::from_le_bytes(bytes)
        };
        before = (word(at - 8) ^ word(at - 8 + period)).leading_zeros() as usize / 8;
        after = (word(at) ^ word(at + period)).trailing_zeros() as usize / 8;
        if before < 8 && after < 8 {
            return (before, after);
        }
    }
    while before < at && codes[at - before - 1] == codes[at - before - 1 + period] {
        before += 1;
    }
    while at + after + period < codes.len() && codes[at + after] == codes[at + after + period] {
        after += 1;
    }
    (before, after)
}

/// `findBestPeriodRepeatCombination`, over a one-based position of a contig's [`coded`] bases.
///
/// The reference walks the unit cyclically away from the position on both sides, for as long as it
/// goes on; as far as it does, each base is the one a period away.
fn find_best(codes: &[u8], pos: i64, max_period: usize) -> Option<Best> {
    let at = (pos - 1) as usize;
    if !is_standard(codes[at]) {
        return None;
    }
    let mut best = Best {
        period: 0,
        repeats: 0,
        start: pos,
        end: pos,
    };
    // copyBytesAt gives back how many bases it could copy, which is short near the end.
    for period in 1..=max_period.min(codes.len() - at) {
        // The search stops at the first period whose unit reaches a base that is not ACGT.
        if !is_standard(codes[at + period - 1]) {
            break;
        }
        let (before, after) = runs(codes, at, period);
        // One repeat more than the best has: of two periods with as many, the shorter is kept.
        if before + after >= period * best.repeats {
            let (start, end) = (pos - before as i64, pos + (period - 1 + after) as i64);
            best = Best::new(period, start, end);
        }
    }
    Some(best)
}

/// One emitted site.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Locus {
    pub contig_index: usize,
    pub start: i64,
    pub end: i64,
    pub period: usize,
    pub repeats: usize,
    pub mask: i64,
}

/// The counters `initializeMasks` fills, one per contig, period and capped repeat.
#[derive(Debug, Clone)]
pub struct Masks {
    counters: Vec<Vec<Vec<i32>>>,
}

impl Masks {
    pub fn new(contigs: usize, max_period: usize, max_repeat: usize) -> Self {
        Masks {
            counters: (0..contigs)
                .map(|index| vec![vec![index as i32; max_repeat + 1]; max_period + 1])
                .collect(),
        }
    }

    fn next(&mut self, contig: usize, period: usize, repeat: usize) -> i32 {
        let slot = &mut self.counters[contig][period][repeat];
        let value = *slot;
        *slot += 1;
        value
    }
}

/// What one contig's scan produced: the sites kept, and the ones decimation removed.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Scan {
    pub emitted: Vec<Locus>,
    /// How many sites decimation removed, by period and repeat: only the summary's totals read
    /// them, and a list of every one was most of a chr20 run's memory.
    pub decimated: std::collections::HashMap<(usize, usize), i64>,
}

/// The settings one scan runs under.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Settings {
    pub max_period: usize,
    pub max_repeat: usize,
}

/// The two `IllegalArgumentException`s a master dictionary that disagrees with the reference
/// reaches.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ScanRefusal {
    /// `BufferedReferenceBases.byteAt` past the reference's own length: a master dictionary
    /// longer than the reference.
    InvalidLocation,
    /// `STRTableFileBuilder.checkLocusIsValid` on an emitted site that ends past the master
    /// dictionary's length: a master dictionary shorter than the reference, whose bases the scan
    /// still reads to their own end.
    EndBeyondSequence,
    /// `DragstrLocus.make` on a site longer than 32767 bases, whose `(short)` length is not
    /// positive.
    NonPositiveLength,
}

impl ScanRefusal {
    /// Java's message.
    pub fn message(self) -> &'static str {
        match self {
            ScanRefusal::InvalidLocation => "invalid location",
            ScanRefusal::EndBeyondSequence => "the end position is beyond the seq's end",
            ScanRefusal::NonPositiveLength => "length",
        }
    }
}

/// `findBestPeriodRepeatCombination` at a position past the end of `bases`. `copyBytesAt` copies
/// nothing there, so the unit buffer still holds the last base copied in this interval (zero, not
/// a base, in a fresh one): a standard base runs upstream from the end as a period-one site that
/// ends at `pos`, and a position further out reads past the end, which `byteAt` refuses.
fn find_best_past_the_end(codes: &[u8], pos: i64, stale: u8) -> Result<Option<Best>, ScanRefusal> {
    let length = codes.len() as i64;
    if !is_standard(stale) {
        return Ok(None);
    }
    if pos - 1 > length {
        return Err(ScanRefusal::InvalidLocation);
    }
    let mut beg = pos - 1;
    while beg >= 1 && codes[(beg - 1) as usize] == stale {
        beg -= 1;
    }
    Ok(Some(Best::new(1, beg + 1, pos)))
}

/// `traverseInterval` plus `emitOrDecimateSTR`, over one contig.
///
/// `intervals` are one-based and closed. They decide where the scan STARTS, not how far a site may
/// reach, so a site can begin before an interval and end after it. `bases` are the reference's own
/// contig, and an interval may run past them when the master dictionary says the contig is longer.
/// `dictionary_length` is the master dictionary's, which an emitted site may not end past.
#[allow(clippy::too_many_arguments)]
pub fn scan_contig(
    bases: Vec<u8>,
    dictionary_length: i64,
    contig_index: usize,
    intervals: &[(i64, i64)],
    settings: Settings,
    table: &DecimationTable,
    masks: &mut Masks,
    into: &mut Scan,
) -> Result<(), ScanRefusal> {
    let Settings {
        max_period,
        max_repeat,
    } = settings;
    let codes = coded(bases);
    let length = codes.len() as i64;
    // The sites decimation removes, by period and repeats, but for the few with 64 and more.
    let mut removed = vec![[0i64; 64]; max_period + 1];
    for (start, stop) in intervals {
        let mut pos = *start;
        // `traverseInterval`'s unit buffer, new per interval: its first byte is all a position
        // past the end reads.
        let mut stale = 0u8;
        while pos <= *stop {
            let found = if pos <= length {
                stale = codes[(pos - 1) as usize];
                find_best(&codes, pos, max_period)
            } else {
                find_best_past_the_end(&codes, pos, stale)?
            };
            if let Some(best) = found {
                pos = best.end;
                let effective = std::cmp::min(max_repeat, best.repeats);
                let mask = i64::from(masks.next(contig_index, best.period, effective));
                if table.decimate(mask, best.period, best.repeats) {
                    match removed[best.period].get_mut(best.repeats) {
                        Some(count) => *count += 1,
                        None => {
                            let key = (best.period, best.repeats);
                            *into.decimated.entry(key).or_default() += 1;
                        }
                    }
                } else {
                    // `DragstrLocus.make` casts the length to a short, and the end is read back
                    // from that cast.
                    let length = (best.end - best.start + 1) as i16;
                    if length <= 0 {
                        return Err(ScanRefusal::NonPositiveLength);
                    }
                    if best.start + i64::from(length) - 1 > dictionary_length {
                        return Err(ScanRefusal::EndBeyondSequence);
                    }
                    into.emitted.push(Locus {
                        contig_index,
                        start: best.start,
                        end: best.end,
                        period: best.period,
                        repeats: best.repeats,
                        mask,
                    });
                }
            }
            pos += 1;
        }
    }
    for (period, counts) in removed.iter().enumerate() {
        for (repeats, count) in counts.iter().enumerate().filter(|(_, count)| **count > 0) {
            *into.decimated.entry((period, repeats)).or_default() += count;
        }
    }
    Ok(())
}

/// The whole traversal, contig by contig in the dictionary's order.
///
/// `bases_of` hands over a contig's bases by its index, asked once per contig the scan visits, so
/// only one contig is held at a time. `lengths` are the dictionary's, which a whole contig is
/// traversed over; the bases are the reference's own, which may be longer or shorter.
pub fn scan<E>(
    contigs: &[String],
    lengths: &[i64],
    intervals: &[(String, i64, i64)],
    settings: Settings,
    table: &DecimationTable,
    mut bases_of: impl FnMut(usize) -> Result<Vec<u8>, E>,
    invalid: impl Fn(ScanRefusal) -> E,
) -> Result<Scan, E> {
    let mut masks = Masks::new(contigs.len(), settings.max_period, settings.max_repeat);
    let mut scan = Scan::default();
    for (index, name) in contigs.iter().enumerate() {
        if intervals.is_empty() {
            let bases = bases_of(index)?;
            let whole = [(1, lengths[index])];
            scan_contig(
                bases,
                lengths[index],
                index,
                &whole,
                settings,
                table,
                &mut masks,
                &mut scan,
            )
            .map_err(&invalid)?;
            continue;
        }
        let chosen: Vec<(i64, i64)> = {
            intervals
                .iter()
                .filter(|(contig, _, _)| contig == name)
                .map(|(_, start, stop)| (*start, *stop))
                .collect()
        };
        if chosen.is_empty() {
            continue;
        }
        let bases = bases_of(index)?;
        scan_contig(
            bases,
            lengths[index],
            index,
            &chosen,
            settings,
            table,
            &mut masks,
            &mut scan,
        )
        .map_err(&invalid)?;
    }
    Ok(scan)
}

/// `DragstrLocusUtils.INDEX_BYTE_INTERVAL`: an index entry at least every 64 KB of sites.
pub const INDEX_BYTE_INTERVAL: u64 = 1 << 16;

/// `sites.bin` and `sites.idx`, as `DragstrLocusUtils.binaryWriter` lays them out.
///
/// A site is 23 big-endian bytes: the contig index as an int, the start as a long, the period as a
/// byte, the length in bases as a short and the mask as a long. The index holds an entry, the
/// contig index and the start as ints and the byte offset as a long, where a contig begins and then
/// wherever 64 KB have passed since the last entry.
pub fn sites_binary(loci: &[Locus]) -> (Vec<u8>, Vec<u8>) {
    let mut sites = Vec::with_capacity(loci.len() * 23);
    let mut index = Vec::new();
    let mut last_contig: i64 = -1;
    let mut last_entry_offset: u64 = 0;
    for locus in loci {
        let offset = sites.len() as u64;
        let contig = locus.contig_index as i64;
        if contig != last_contig || offset - last_entry_offset >= INDEX_BYTE_INTERVAL {
            last_contig = contig;
            index.extend_from_slice(&(locus.contig_index as i32).to_be_bytes());
            index.extend_from_slice(&(locus.start as i32).to_be_bytes());
            index.extend_from_slice(&(offset as i64).to_be_bytes());
            last_entry_offset = offset;
        }
        sites.extend_from_slice(&(locus.contig_index as i32).to_be_bytes());
        sites.extend_from_slice(&locus.start.to_be_bytes());
        sites.push(locus.period as u8);
        sites.extend_from_slice(&(locus.length() as i16).to_be_bytes());
        sites.extend_from_slice(&locus.mask.to_be_bytes());
    }
    (sites, index)
}

/// `sites.txt`, `DragstrLocusUtils.textWriter`'s table.
pub fn sites_text(loci: &[Locus], contig_names: &[String]) -> String {
    let mut out =
        String::from("chridx\tchrid\tstart\tend\tperiod\tmask\tmask_bin\tlength_bp\tlength_rp\n");
    for locus in loci {
        let length = locus.length() as i16;
        out.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{:b}\t{}\t{}\n",
            locus.contig_index,
            contig_names
                .get(locus.contig_index)
                .map(String::as_str)
                .unwrap_or(""),
            locus.start,
            locus.start + i64::from(length) - 1,
            locus.period,
            locus.mask,
            locus.mask,
            length,
            i32::from(length) / locus.period as i32,
        ));
    }
    out
}

impl Locus {
    /// `getLength`, the site's span in bases, which the writer narrows to a short.
    pub fn length(&self) -> i64 {
        self.end - self.start + 1
    }
}

/// `STRTableFileBuilder.writeSummary`.
///
/// Every site the scan found is counted in `total`, and the kept ones in `emitted` too, both by the
/// period and the repeat CAPPED at the maxima. `double_to_string` is `Double.toString`, which the
/// actual decimation column is rendered with.
pub fn summary(
    scan: &Scan,
    settings: Settings,
    annotations: &[(String, String)],
    table: &DecimationTable,
    double_to_string: impl Fn(f64) -> String,
) -> String {
    let Settings {
        max_period,
        max_repeat,
    } = settings;
    let mut total = vec![vec![0i64; max_repeat + 1]; max_period + 1];
    let mut emitted = vec![vec![0i64; max_repeat + 1]; max_period + 1];
    for locus in &scan.emitted {
        let period = locus.period.min(max_period);
        let repeats = locus.repeats.min(max_repeat);
        total[period][repeats] += 1;
        emitted[period][repeats] += 1;
    }
    for ((period, repeats), count) in &scan.decimated {
        total[(*period).min(max_period)][(*repeats).min(max_repeat)] += count;
    }
    let rule = "##########################################################################################\n";
    let mut out = String::new();
    out.push_str(rule);
    out.push_str("# STRTableSummary\n");
    out.push_str("# ---------------------------------------\n");
    out.push_str(&format!("# maxPeriod = {max_period}\n"));
    out.push_str(&format!("# maxRepeatLength = {max_repeat}\n"));
    for (name, value) in annotations {
        out.push_str(&format!("# {name} = {value}\n"));
    }
    out.push_str(rule);
    out.push_str(
        "period\trepeatLength\ttotalCounts\temittedCounts\tintendedDecimation\tactualDecimation\n",
    );
    for period in 1..=max_period {
        let first = if period == 1 { 1 } else { 2 };
        for repeats in first..=max_repeat {
            let all = total[period][repeats];
            let kept = emitted[period][repeats];
            let actual = if all > 0 {
                std::f64::consts::LOG2_E
                    * (jmath::math::log(all as f64) - jmath::math::log(kept as f64))
            } else {
                0.0
            };
            // `Math.round(x * 100) / 100.0`: a long, saturating, divided back.
            let rounded = java_round(actual * 100.0) as f64 / 100.0;
            out.push_str(&format!(
                "{period}\t{repeats}\t{all}\t{kept}\t{}\t{}\n",
                table.decimation_bit(period, repeats),
                double_to_string(rounded)
            ));
        }
    }
    out
}

/// `Math.round(double)`: `floor(x + 0.5)` saturated to a long, NaN to zero.
fn java_round(value: f64) -> i64 {
    if value.is_nan() {
        return 0;
    }
    let floored = (value + 0.5).floor();
    if floored >= i64::MAX as f64 {
        i64::MAX
    } else if floored <= i64::MIN as f64 {
        i64::MIN
    } else {
        floored as i64
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn scanned(bases: &[u8], interval: (i64, i64)) -> Result<Vec<(i64, i64, usize)>, ScanRefusal> {
        let settings = Settings {
            max_period: 8,
            max_repeat: 20,
        };
        let mut masks = Masks::new(1, 8, 20);
        let mut scan = Scan::default();
        scan_contig(
            bases.to_vec(),
            interval.1,
            0,
            &[interval],
            settings,
            &DecimationTable::none(),
            &mut masks,
            &mut scan,
        )?;
        Ok(scan
            .emitted
            .iter()
            .map(|l| (l.start, l.end, l.period))
            .collect())
    }

    /// A master dictionary longer than the reference, as `BufferedReferenceBases` reads it: one
    /// position past the end is a period-one site of the last base copied, two is a refusal, and
    /// a last base that is not ACGT reads nothing at all.
    #[test]
    fn past_the_reference_end() {
        let inside = scanned(b"ACGTTT", (1, 6)).unwrap();
        let one_past = scanned(b"ACGTTT", (1, 7)).unwrap();
        assert_eq!(&one_past[..inside.len()], &inside[..]);
        assert_eq!(one_past.last(), Some(&(4, 7, 1)));
        assert_eq!(
            scanned(b"ACGTTT", (1, 8)),
            Err(ScanRefusal::InvalidLocation)
        );
        assert_eq!(
            scanned(b"ACGTNN", (1, 9)).unwrap(),
            scanned(b"ACGTNN", (1, 6)).unwrap()
        );
        // An interval that starts past the end has copied nothing: its unit buffer is zeros.
        assert_eq!(scanned(b"ACGTTT", (8, 12)).unwrap(), vec![]);
    }
    /// A master dictionary shorter than the reference: the scan reads the reference to its own
    /// end, and an emitted site that ends past the dictionary's length is refused.
    #[test]
    fn a_site_past_a_shorter_dictionary_is_refused() {
        let settings = Settings {
            max_period: 8,
            max_repeat: 20,
        };
        let run = |dictionary_length: i64| {
            scan_contig(
                b"ACGTTTTT".to_vec(),
                dictionary_length,
                0,
                &[(1, dictionary_length)],
                settings,
                &DecimationTable::none(),
                &mut Masks::new(1, 8, 20),
                &mut Scan::default(),
            )
        };
        assert_eq!(run(8), Ok(()));
        assert_eq!(run(5), Err(ScanRefusal::EndBeyondSequence));
    }
    /// A site of 40000 bases: its length cast to a short is negative, which `DragstrLocus.make`
    /// refuses whatever the dictionary says (measured on GATK 4.7.0.0).
    #[test]
    fn a_site_longer_than_a_short_is_refused() {
        let bases = vec![b'A'; 40000];
        let refused = scan_contig(
            bases,
            40000,
            0,
            &[(1, 40000)],
            Settings {
                max_period: 8,
                max_repeat: 20,
            },
            &DecimationTable::none(),
            &mut Masks::new(1, 8, 20),
            &mut Scan::default(),
        );
        assert_eq!(refused, Err(ScanRefusal::NonPositiveLength));
    }
    /// The runs of matches find what walking the unit away from the position does, on sequences
    /// made of short repeats, with bases that are not ACGT and both cases, from every position.
    #[test]
    fn the_runs_are_the_walk_of_the_unit() {
        let same = |a: u8, b: u8| decode(a).is_some() && decode(a) == decode(b);
        let walked = |bases: &[u8], at: usize| {
            let mut best: Option<(usize, usize, usize, usize)> = None;
            for period in 1..=8.min(bases.len() - at) {
                let unit = &bases[at..at + period];
                if !is_standard(unit[period - 1]) {
                    break;
                }
                let before = (0..at)
                    .take_while(|i| same(bases[at - 1 - i], unit[period - 1 - i % period]))
                    .count();
                let after = (0..bases.len() - at - period)
                    .take_while(|i| same(bases[at + period + i], unit[i % period]))
                    .count();
                let repeats = (before + period + after) / period;
                if best.is_none_or(|(_, most, ..)| repeats > most) {
                    best = Some((period, repeats, at + 1 - before, at + period + after));
                }
            }
            best
        };
        let mut state = 1u32;
        let mut random = |below: u32| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12345);
            (state >> 16) % below
        };
        let mut found = 0;
        for _ in 0..200 {
            let mut bases = Vec::new();
            while bases.len() < 120 {
                let unit: Vec<u8> = (0..1 + random(9))
                    .map(|_| b"ACGTacgtACGTACGTNR.-"[random(20) as usize])
                    .collect();
                for _ in 0..1 + random(5) {
                    bases.extend(&unit);
                }
            }
            let codes = coded(bases.clone());
            for at in 0..bases.len() {
                let best = find_best(&codes, at as i64 + 1, 8);
                let best = best.map(|b| (b.period, b.repeats, b.start as usize, b.end as usize));
                assert_eq!(best, walked(&bases, at), "{at}");
                found += usize::from(best.is_some_and(|(period, ..)| period > 1));
            }
        }
        assert!(found > 5000, "{found}");
    }
    /// The table is the scan of the sixteen letters it replaced, byte for byte.
    #[test]
    fn the_decode_table_is_the_letter_scan() {
        for byte in 0..=255u8 {
            let upper = byte.to_ascii_uppercase();
            let scanned = b"ACGTUMRWSYKVHDBN"
                .contains(&upper)
                .then_some(if upper == b'U' { b'T' } else { upper });
            assert_eq!(super::decode(byte), scanned, "{byte}");
        }
    }
}
