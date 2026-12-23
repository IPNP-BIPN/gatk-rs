//! A container of a CRAM decoded by noodles-cram, at half the instructions of htsjdk-cram, with
//! htsjdk's rules on top: `MD` and `NM` made where the record carries none, the mates of a slice
//! joined, an unmapped read's mapping quality of zero, the bases of a BAM.
//!
//! The records are the ones htsjdk-cram gives, or none: a container that needs a rule not written
//! here (scores of some bases only, `cF`), one that noodles refuses, and one it panics on are left to
//! htsjdk-cram, whose records and refusals are htsjdk's.

use htsjdk_bam::cigar::{Cigar, CigarElement, Op};
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{integer_type, TagValue};
use htsjdk_cram::block::{BlockHeader, CompressionMethod};
use htsjdk_cram::compression_header::CompressionHeader;
use htsjdk_cram::container::ContainerHeader;
use htsjdk_cram::encoding_map::{DataSeries, EncodingId, EncodingMap};
use htsjdk_cram::preservation_map::PreservationMap;
use htsjdk_cram::reader::{FastaReference, ReferenceSource};
use htsjdk_cram::slice_header::{SliceHeader, EMBEDDED_REFERENCE_ABSENT};
use htsjdk_cram::varint::read_unsigned_itf8;
use noodles_cram::io::reader::Container;
use noodles_fasta::repository::Sequence;
use noodles_sam::alignment::record::cigar::op::Kind;
use noodles_sam::alignment::record::data::field::{value::Array, Tag, Value};
use noodles_sam::alignment::record::{QualityScoresRef, SequenceRef};
use noodles_sam::alignment::Record as _;
use std::borrow::Cow;
use std::io;
use std::sync::{Arc, Mutex};

/// Why a container is left to htsjdk-cram.
fn left(why: &'static str) -> io::Error {
    io::Error::other(why)
}

/// Where the bases last asked for start, from one, and the bases.
type Region = Arc<Mutex<Option<(usize, Sequence)>>>;

/// The reference as noodles asks for it, one slice's span at a time.
struct Spans {
    fasta: Mutex<FastaReference>,
    last: Region,
}

impl noodles_fasta::repository::Adapter for Spans {
    fn get(&self, _: &[u8]) -> io::Result<Option<Sequence>> {
        Err(left("a slice of several references, for whole sequences"))
    }

    fn get_interval(
        &self,
        name: &[u8],
        interval: noodles_core::region::Interval,
    ) -> io::Result<Option<Sequence>> {
        let (Some(start), Some(end), Ok(name)) =
            (interval.start(), interval.end(), std::str::from_utf8(name))
        else {
            return Err(left("a slice of no span"));
        };
        let (start, end) = (usize::from(start), usize::from(end));
        let mut fasta = self.fasta.lock().expect("no read panicked");
        let bases = fasta.region_bases(name, start - 1, end + 1 - start);
        let sequence = Sequence::from(bases.ok_or_else(|| left("no reference bases"))?.0);
        *self.last.lock().expect("no read panicked") = Some((start, sequence.clone()));
        Ok(Some(sequence))
    }
}

pub(super) struct Decoder {
    header: noodles_sam::Header,
    repository: noodles_fasta::Repository,
    last: Region,
    tags: TagBlock,
    counted: bool,
}

thread_local! {
    /// Whether this thread is in [`Decoder::decode`], whose panics are answers and are not printed.
    static DECODING: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

impl Decoder {
    /// `None` for a header noodles would number otherwise. The records of a decoder for reads that
    /// are only `counted` hold what `ReadsDataSource::only_count` says.
    pub(super) fn new(
        header: &SamHeader,
        reference: &std::path::Path,
        counted: bool,
    ) -> Option<Decoder> {
        use noodles_sam::header::record::value::{map, Map};
        let mut builder = noodles_sam::Header::builder();
        for sequence in &header.sequences {
            let length = usize::try_from(sequence.length).ok()?.try_into().ok()?;
            let sequence_map = Map::<map::ReferenceSequence>::new(length);
            builder = builder.add_reference_sequence(sequence.name.as_str(), sequence_map);
        }
        for group in &header.read_groups {
            builder = builder.add_read_group(group.id.as_str(), Map::<map::ReadGroup>::default());
        }
        let numbered = builder.build();
        if numbered.reference_sequences().len() != header.sequences.len()
            || numbered.read_groups().len() != header.read_groups.len()
        {
            return None;
        }
        let last = Region::default();
        let spans = Spans {
            // A window or two: the slices come in order.
            fasta: Mutex::new(FastaReference::open(reference).with_budget(2 << 20)),
            last: last.clone(),
        };
        Some(Decoder {
            header: numbered,
            repository: noodles_fasta::Repository::new(spans),
            last,
            tags: TagBlock::default(),
            counted,
        })
    }

    /// The records of the container `bytes` holds, if they are certain to be htsjdk's.
    pub(super) fn decode(&mut self, bytes: &[u8]) -> Option<Vec<BamRecord>> {
        static HOOK: std::sync::Once = std::sync::Once::new();
        HOOK.call_once(|| {
            let print = std::panic::take_hook();
            std::panic::set_hook(Box::new(move |panic| {
                if !DECODING.get() {
                    print(panic);
                }
            }));
        });
        // noodles indexes a slice's reference by what the records say.
        DECODING.set(true);
        let records =
            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| self.records(bytes)));
        DECODING.set(false);
        records.ok()?.ok()
    }

    fn records(&mut self, bytes: &[u8]) -> io::Result<Vec<BamRecord>> {
        let (encodings, preservation, slices) = headers(bytes).ok_or_else(|| left("headers"))?;
        if self.counted && !passes(&preservation.tag_id_dictionary) {
            return Err(left("tags to look at"));
        }
        let mut tags = preservation.tag_id_dictionary.iter().flatten();
        let arrays = tags.any(|[_, _, ty]| *ty == b'B');
        let mut container = Container::default();
        noodles_cram::io::Reader::new(bytes).read_container(&mut container)?;
        let compression = container.compression_header()?;
        let mut out = Vec::with_capacity(container.header().record_count());
        for (slice, header) in container.slices().zip(slices) {
            let slice = slice?;
            // The reference that a slice brings along is not checked; of any other htsjdk refuses an
            // MD5 of zeros.
            let required = preservation.reference_required;
            let known = match header.embedded_reference_content_id {
                EMBEDDED_REFERENCE_ABSENT => {
                    header.reference_context_id == -1
                        || (required && header.reference_md5 != [0; 16])
                }
                _ => header.reference_context_id >= 0 && !required,
            };
            if !known {
                return Err(left("no reference to check"));
            }
            let last = || self.last.lock().expect("no read panicked").take();
            last();
            let (core, external) = slice.decode_blocks()?;
            // Without names kept, a read whose mate is elsewhere still has its own.
            let star = || holds_a_star(&encodings, &external);
            if !self.counted && star().unwrap_or(preservation.preserve_read_names) {
                return Err(left("a read named *"));
            }
            // Which htsjdk refuses, and of which noodles takes the lowest two bits.
            let codes = block(b"BS", &encodings, &external);
            if codes.is_some_and(|codes| codes.iter().any(|code| *code > 3)) {
                return Err(left("a substitution of no base"));
            }
            let records = slice.records(
                &self.repository,
                &self.header,
                &compression,
                &core,
                &external,
            )?;
            let region = last();
            let region = match &region {
                Some((start, bases)) => Some((*start, bases.as_ref())),
                None => external
                    .iter()
                    .find(|(id, _)| *id == header.embedded_reference_content_id)
                    .map(|(_, bases)| (header.alignment_start.max(0) as usize, &bases[..])),
            };
            let first = out.len();
            for record in records.iter() {
                if self.counted && arrays {
                    // noodles has read all of a read's tags but how many an array holds.
                    self.tags.clear();
                    for field in record.data().iter() {
                        let (tag, value) = field?;
                        self.tags.push(tag.into(), &value)?;
                    }
                }
                let tags = (!self.counted).then_some(&mut self.tags);
                out.push(bam_record(&record, &self.header, region, tags)?);
            }
            join_mates(&mut out[first..], &encodings, &external)
                .ok_or_else(|| left("mates joined otherwise"))?;
        }
        Ok(out)
    }
}

/// Whether a read of the slice may be named `*`: a name like another to htsjdk, and to noodles none,
/// which it replaces by the read's number. `None` without a block of names.
fn holds_a_star(encodings: &EncodingMap, external: &[(i32, Cow<'_, [u8]>)]) -> Option<bool> {
    let encoding = encodings.get(DataSeries::by_canonical_name(b"RN")?)?;
    let (stop, id) = encoding.parameters.split_first()?;
    let (id, _) = read_unsigned_itf8(id).ok()?;
    let (_, names) = external.iter().find(|(block, _)| *block == id)?;
    let star = || names.split(|byte| byte == stop).any(|name| name == b"*");
    (encoding.id == EncodingId::ByteArrayStop).then(|| names.contains(&b'*') && star())
}

/// Whether [`bam_record`] takes the tags of any read of the container, for reads whose tags it does
/// not look at: none that it leaves to htsjdk-cram, and no read group but the one a read has a series
/// for.
fn passes(dictionary: &[Vec<[u8; 3]>]) -> bool {
    dictionary.iter().all(|tags| {
        let mut names: Vec<_> = tags.iter().map(|[one, other, _]| [*one, *other]).collect();
        names.sort_unstable();
        let twice = names.windows(2).any(|pair| pair[0] == pair[1]);
        let hexadecimal = tags.iter().any(|[_, _, ty]| *ty == b'H');
        !twice && !hexadecimal && !names.contains(b"RG") && !names.contains(b"cF")
    })
}

/// What noodles keeps to itself of a container's headers: how its series are encoded, what it
/// preserves of its reads, and its slices' own headers.
fn headers(bytes: &[u8]) -> Option<(EncodingMap, PreservationMap, Vec<SliceHeader>)> {
    let container = ContainerHeader::read(bytes, 3).ok()?;
    let blocks = bytes.get(container.byte_length..)?;
    let compression = CompressionHeader::read_block(blocks, 3).ok()?;
    let slice = |&at: &i32| {
        let block = blocks.get(usize::try_from(at).ok()?..)?;
        let header = BlockHeader::read(block).ok()?;
        let raw = header.method() == Some(CompressionMethod::Raw);
        let end = header.byte_length + usize::try_from(header.compressed_size).ok()?;
        SliceHeader::read(block.get(header.byte_length..end).filter(|_| raw)?).ok()
    };
    let slices = container
        .landmarks
        .iter()
        .map(slice)
        .collect::<Option<_>>()?;
    Some((compression.encodings, compression.preservation, slices))
}

/// The block of a series that has one of its own.
fn block<'a>(
    name: &[u8; 2],
    encodings: &EncodingMap,
    external: &'a [(i32, Cow<'_, [u8]>)],
) -> Option<&'a [u8]> {
    let encoding = encodings.get(DataSeries::by_canonical_name(name)?)?;
    let (id, _) = read_unsigned_itf8(&encoding.parameters).ok()?;
    let (_, block) = external.iter().find(|(block, _)| *block == id)?;
    (encoding.id == EncodingId::External).then_some(block)
}

/// The `count` numbers of a series that has a block of its own or is one number throughout, as
/// htslib and htsjdk write them.
fn series(
    name: &[u8; 2],
    count: usize,
    encodings: &EncodingMap,
    external: &[(i32, Cow<'_, [u8]>)],
) -> Option<Vec<i32>> {
    let numbers = |mut bytes: &[u8]| {
        let mut numbers = Vec::with_capacity(count);
        while !bytes.is_empty() {
            let (number, read) = read_unsigned_itf8(bytes).ok()?;
            numbers.push(number);
            bytes = &bytes[read..];
        }
        Some(numbers)
    };
    if count == 0 {
        return Some(Vec::new());
    }
    let encoding = encodings.get(DataSeries::by_canonical_name(name)?)?;
    match (encoding.id, &numbers(&encoding.parameters)?[..]) {
        (EncodingId::External, [_]) => {
            numbers(block(name, encodings, external)?).filter(|numbers| numbers.len() == count)
        }
        // One symbol, of a code of no bits.
        (EncodingId::Huffman, [1, number, 1, 0]) => Some(vec![*number; count]),
        _ => None,
    }
}

/// The mate fields of htsjdk 5.0.0 on the records of a slice, where noodles' are htslib's: of two
/// reads that start together, the first of the pair has the positive template length, not the one
/// that ends first; and the mate's flags are the ones stored for it or those of the mate itself, not
/// also those in the read's own. `None` for a template of three reads or more.
///
/// shortcut: noodles keeps a record's CRAM flags to itself, so they are read from the slice again;
/// all of it goes when GATK takes an htsjdk with samtools/htsjdk#1843, whose lengths are htslib's.
fn join_mates(
    records: &mut [BamRecord],
    encodings: &EncodingMap,
    external: &[(i32, Cow<'_, [u8]>)],
) -> Option<()> {
    const DETACHED: i32 = 2;
    const MATE_DOWNSTREAM: i32 = 4;
    let mut flags = series(b"CF", records.len(), encodings, external)?;
    for flags in &mut flags {
        *flags &= DETACHED | MATE_DOWNSTREAM;
    }
    let of = |wanted: i32, name| {
        let count = flags.iter().filter(|&flags| flags & wanted != 0).count();
        Some(series(name, count, encodings, external)?.into_iter())
    };
    let mut mate_flags = of(DETACHED, b"MF")?;
    if flags.contains(&(DETACHED | MATE_DOWNSTREAM)) {
        return None;
    }
    let mut between = of(MATE_DOWNSTREAM, b"NF")?;

    let mut pairs = Vec::new();
    let mut joined = vec![false; records.len()];
    for (first, flag) in flags.iter().enumerate() {
        if *flag != MATE_DOWNSTREAM {
            continue;
        }
        let second = first + 1 + usize::try_from(between.next()?).ok()?;
        let joined = std::mem::replace(joined.get_mut(second)?, true);
        let alike = records[first].read_name == records[second].read_name;
        if joined || !alike || flags[second] != 0 || records[first].flags & 1 == 0 {
            return None;
        }
        pairs.push((first, second));
    }

    for (record, flags) in records.iter_mut().zip(&flags) {
        let mate = match *flags {
            DETACHED => mate_flags.next()?,
            _ => 0,
        };
        if record.flags & 1 != 0 {
            record.flags = record.flags & !0x28 | (mate as u16 & 1) << 5 | (mate as u16 & 2) << 2;
        }
    }
    for (first, second) in pairs {
        let (before, after) = records.split_at_mut(second);
        let (first, second) = (&mut before[first], &mut after[0]);
        let place = |read: &BamRecord| (read.reference_index, read.alignment_start);
        let mate_place = |read: &BamRecord| (read.mate_reference_index, read.mate_alignment_start);
        if place(first) != mate_place(second) || place(second) != mate_place(first) {
            return None;
        }
        let ends = |read: &BamRecord| {
            let start = read.alignment_start;
            (start, start + read.cigar.reference_length() as i32 - 1)
        };
        first.inferred_insert_size = if (first.flags | second.flags) & 4 != 0
            || first.reference_index != second.reference_index
        {
            0
        } else {
            let is_first = first.flags & 0x40 != 0;
            htsjdk_cram::record_flags::template_length(ends(first), is_first, ends(second))
        };
        second.inferred_insert_size = -first.inferred_insert_size;
        // Mate unmapped, mate reversed.
        let of_mate = |mate: &BamRecord| (mate.flags & 0x14) << 1;
        let (of_first, of_second) = (of_mate(first), of_mate(second));
        first.flags |= of_second;
        second.flags |= of_first;
    }
    Some(())
}

/// `BAM_READ_BASE_SET`: any other base is an `N`.
const BAM_BASE: [u8; 256] = {
    let set = b"=ABCDGHKMNRSTVWY";
    let mut table = [b'N'; 256];
    let mut i = 0;
    while i < set.len() {
        table[set[i] as usize] = set[i];
        table[set[i].to_ascii_lowercase() as usize] = set[i];
        i += 1;
    }
    table
};

/// `region` is where the slice's reference bases start and the bases. Without `tags`, the read is
/// only counted.
fn bam_record(
    record: &noodles_cram::Record<'_>,
    header: &noodles_sam::Header,
    region: Option<(usize, &[u8])>,
    tags: Option<&mut TagBlock>,
) -> io::Result<BamRecord> {
    let index = |id: Option<io::Result<usize>>| match id {
        Some(id) => i32::try_from(id?).map_err(io::Error::other),
        None => Ok(-1),
    };
    let position = |at: Option<io::Result<noodles_core::Position>>| match at {
        Some(at) => i32::try_from(usize::from(at?)).map_err(io::Error::other),
        None => Ok(0),
    };
    let flags = record.flags()?;
    let unmapped = flags.is_unmapped();
    let mut out = BamRecord {
        flags: u16::from(flags),
        reference_index: index(record.reference_sequence_id(header))?,
        inferred_insert_size: record.template_length()?,
        ..BamRecord::default()
    };
    if out.reference_index != -1 {
        out.alignment_start = position(record.alignment_start())?;
        if !unmapped {
            let quality = record.mapping_quality().transpose()?;
            out.mapping_quality = quality.map_or(255, |quality| quality.get());
        }
    }
    if flags.is_segmented() {
        out.mate_reference_index = index(record.mate_reference_sequence_id(header))?;
        out.mate_alignment_start = position(record.mate_alignment_start())?;
    } else {
        // Mate unmapped, mate reversed.
        out.flags &= !0x28;
    }

    let bases = record.sequence_ref();
    if matches!(bases, SequenceRef::Raw(_)) != unmapped {
        return Err(left("a mapped read without bases"));
    }
    match record.quality_scores_ref() {
        QualityScoresRef::Raw(scores) if !scores.contains(&0xFF) => {
            out.base_qualities = scores.to_vec()
        }
        _ => return Err(left("scores of some bases only")),
    }
    if !unmapped {
        out.cigar = cigar(record)?;
        // htsjdk refuses what stands past the end of a read, and noodles makes the read longer.
        if bases.is_empty() || out.cigar.read_length() as usize != bases.len() {
            return Err(left("a cigar of another length"));
        }
    }

    let Some(tags) = tags else {
        out.read_bases.resize(bases.len(), b'N');
        if !unmapped {
            // Where noodles panics as it restores the bases.
            offset(&out, region)?;
        }
        if let Some(group) = record.data().get(&Tag::READ_GROUP) {
            let Value::String(group) = group? else {
                return Err(left("a read group without a name"));
            };
            let group = String::from_utf8_lossy(group).into_owned();
            let tag = htsjdk_bam::tag::Tag::new(b"RG");
            out.tags.insert(tag, TagValue::Str(group));
        }
        return Ok(out);
    };

    let name = record.name().ok_or_else(|| left("no name"))?;
    let name = std::str::from_utf8(name)
        .ok()
        .filter(|name| name.is_ascii());
    out.read_name = name.ok_or_else(|| left("a name in Latin-1"))?.to_string();
    bases.clone_into_vec(&mut out.read_bases);
    for base in &mut out.read_bases {
        *base = BAM_BASE[*base as usize];
    }
    tags.clear();
    let (mut md, mut nm) = (false, false);
    for field in record.data().iter() {
        let (tag, value) = field?;
        let tag: [u8; 2] = tag.into();
        match &tag {
            b"MD" => md = true,
            b"NM" => nm = true,
            b"cF" => return Err(left("cF")),
            _ => {}
        }
        tags.push(tag, &value)?;
    }
    if !unmapped && !(md && nm) && !out.read_bases.is_empty() {
        let (text, count) = md_and_nm(&out, region)?;
        if !md {
            tags.text(*b"MD", text.as_bytes());
        }
        if !nm {
            tags.push(*b"NM", &Value::Int32(count))?;
        }
    }
    out.tags = tags.read()?;
    Ok(out)
}

fn cigar(record: &noodles_cram::Record<'_>) -> io::Result<Cigar> {
    let mut elements = Vec::with_capacity(4);
    for op in record.cigar().iter() {
        let op = op?;
        // htsjdk makes the cigar of the read features, where such an operation leaves nothing.
        if op.is_empty() {
            continue;
        }
        elements.push(CigarElement {
            length: u32::try_from(op.len()).map_err(io::Error::other)?,
            op: match op.kind() {
                Kind::Match => Op::M,
                Kind::Insertion => Op::I,
                Kind::Deletion => Op::D,
                Kind::Skip => Op::N,
                Kind::SoftClip => Op::S,
                Kind::HardClip => Op::H,
                Kind::Pad => Op::P,
                Kind::SequenceMatch => Op::Eq,
                Kind::SequenceMismatch => Op::X,
            },
        });
    }
    Ok(Cigar::new(elements))
}

/// The bases of `region` and where the read starts in them.
fn offset<'a>(
    record: &BamRecord,
    region: Option<(usize, &'a [u8])>,
) -> io::Result<(usize, &'a [u8])> {
    let (start, bases) = region.ok_or_else(|| left("no reference bases"))?;
    let last = bases
        .len()
        .checked_sub(record.cigar.reference_length() as usize);
    usize::try_from(record.alignment_start)
        .ok()
        .and_then(|at| at.checked_sub(start))
        .filter(|at| last.is_some_and(|last| *at <= last))
        .map(|at| (at, bases))
        .ok_or_else(|| left("a read outside its slice"))
}

/// The two tags of a read over `region`.
fn md_and_nm(record: &BamRecord, region: Option<(usize, &[u8])>) -> io::Result<(String, i32)> {
    let (at, region) = offset(record, region)?;
    let end = at + record.cigar.reference_length() as usize;
    // htsjdk does not count what is inserted past the last reference base it has.
    let after = |last: &&CigarElement| !last.op.consumes_reference_bases();
    let mut after = record.cigar.elements.iter().rev().take_while(after);
    if end == region.len() && after.any(|last| last.op == Op::I) {
        return Err(left("an insertion that ends the slice"));
    }
    let bases = &record.read_bases[..];
    if let [CigarElement { op: Op::M, .. }] = record.cigar.elements[..] {
        if region.get(at..at + bases.len()) == Some(bases) {
            return Ok((bases.len().to_string(), 0));
        }
    }
    let at = at as i32 + 1;
    Ok(htsjdk_bam::md_nm::calculate_md_and_nm(
        at,
        &record.cigar,
        bases,
        region,
    ))
}

/// A record's tags as a BAM holds them.
#[derive(Default)]
struct TagBlock {
    bytes: Vec<u8>,
    /// Each tag, in htsjdk's order of them, and its bytes.
    tags: Vec<(i16, std::ops::Range<usize>)>,
    record: Vec<u8>,
}

impl TagBlock {
    fn clear(&mut self) {
        self.bytes.clear();
        self.tags.clear();
    }

    fn put(&mut self, tag: [u8; 2], ty: u8, value: &[u8]) {
        let start = self.bytes.len();
        self.bytes.extend_from_slice(&tag);
        self.bytes.push(ty);
        self.bytes.extend_from_slice(value);
        self.tags
            .push((i16::from_le_bytes(tag), start..self.bytes.len()));
    }

    fn text(&mut self, tag: [u8; 2], text: &[u8]) {
        self.put(tag, b'Z', text);
        self.bytes.push(0);
        if let Some((_, range)) = self.tags.last_mut() {
            range.end += 1;
        }
    }

    /// The narrowest integer that holds it, as htsjdk writes one whatever its type was: tags that
    /// are all as they are written are written without being parsed. An array is signed: htsjdk
    /// 5.0.0 keeps the type of its numbers without the sign, until samtools/htsjdk#1843.
    fn push(&mut self, tag: [u8; 2], value: &Value<'_>) -> io::Result<()> {
        macro_rules! array {
            ($subtype:literal, $values:expr) => {{
                let mut bytes = vec![$subtype];
                bytes.extend_from_slice(&($values.len() as u32).to_le_bytes());
                let mut count = 0;
                for value in $values.iter() {
                    bytes.extend_from_slice(&value?.to_le_bytes());
                    count += 1;
                }
                if count != $values.len() {
                    return Err(left("an array of another length"));
                }
                self.put(tag, b'B', &bytes)
            }};
        }
        if let Some(value) = value.as_int() {
            let ty = integer_type(value).map_err(|_| left("an integer of no type"))?;
            let width = match ty {
                b'c' | b'C' => 1,
                b's' | b'S' => 2,
                _ => 4,
            };
            self.put(tag, ty, &value.to_le_bytes()[..width]);
            return Ok(());
        }
        match value {
            Value::Character(value) => self.put(tag, b'A', &[*value]),
            Value::Float(value) => self.put(tag, b'f', &value.to_le_bytes()),
            Value::String(value) => self.text(tag, value),
            Value::Array(Array::Int8(values)) => array!(b'c', values),
            Value::Array(Array::UInt8(values)) => array!(b'c', values),
            Value::Array(Array::Int16(values)) => array!(b's', values),
            Value::Array(Array::UInt16(values)) => array!(b's', values),
            Value::Array(Array::Int32(values)) => array!(b'i', values),
            Value::Array(Array::UInt32(values)) => array!(b'i', values),
            Value::Array(Array::Float(values)) => array!(b'f', values),
            // The integers were above.
            _ => return Err(left("a hexadecimal tag")),
        }
        Ok(())
    }

    /// The tags as [`BamRecord::decode`] reads those of a record that has nothing else.
    fn read(&mut self) -> io::Result<htsjdk_bam::tag::Tags> {
        self.tags.sort_by_key(|(tag, _)| *tag);
        if self.tags.windows(2).any(|pair| pair[0].0 == pair[1].0) {
            return Err(left("a tag twice"));
        }
        // The fields before the name, and an empty name's NUL.
        const FIXED: usize = 32;
        let length = (FIXED + 1 + self.bytes.len()) as i32;
        self.record.clear();
        self.record.extend_from_slice(&length.to_le_bytes());
        self.record.extend_from_slice(&[0; FIXED + 1]);
        // The length of the name.
        self.record[12] = 1;
        for (_, range) in &self.tags {
            self.record.extend_from_slice(&self.bytes[range.clone()]);
        }
        match BamRecord::decode(&self.record) {
            Ok(Some((record, _))) => Ok(record.tags),
            _ => Err(left("tags a BAM does not hold")),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use htsjdk_bam::tag::Tags;
    use htsjdk_cram::reader::CramReader;

    /// What a read that is only counted keeps of its record.
    fn counted(record: BamRecord) -> BamRecord {
        let group = htsjdk_bam::tag::Tag::new(b"RG");
        let mut tags = Tags::new();
        if let Some(name) = record.tags.get(group) {
            tags.insert(group, name.clone());
        }
        BamRecord {
            read_name: String::new(),
            read_bases: vec![b'N'; record.read_bases.len()],
            tags,
            ..record
        }
    }

    /// The containers htsjdk's writer makes of `lines` over one contig, decoded here and by
    /// htsjdk-cram: every one here, to the same records, unless `certain` says otherwise of whole
    /// records and of those of reads that are only counted.
    fn check(name: &str, certain: [bool; 2], lines: &str) {
        let dir = std::env::temp_dir().join(format!("gatk-rs-{name}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fasta = dir.join("r.fasta");
        let bases: String = "ACGTTGCAAC".repeat(20);
        std::fs::write(&fasta, format!(">chr1\n{bases}\n")).unwrap();
        std::fs::write(dir.join("r.fasta.fai"), "chr1\t200\t6\t200\t201\n").unwrap();
        let text =
            format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:200\n@RG\tID:g\tSM:s\n{lines}");
        let (header, records) = htsjdk_bam::sam_file::read_sam(&text).unwrap();
        let mut reference = FastaReference::open(&fasta);
        let cram =
            htsjdk_cram::writer::write_cram(&header, &records, "id", &mut reference).unwrap();

        let (_, _, start) = htsjdk_cram::file::read_preamble(&cram).unwrap();
        let mut decoders = [false, true].map(|only| Decoder::new(&header, &fasta, only).unwrap());
        let (mut at, mut decoded) = (start, 0);
        loop {
            let container = ContainerHeader::read(&cram[at..], 3).unwrap();
            if container.is_eof() {
                break;
            }
            let end = at + container.byte_length + container.blocks_byte_size as usize;
            let alone = [&cram[..start], &cram[at..end]].concat();
            let expected = CramReader::from_read(&alone[..])
                .unwrap()
                .next_container(&mut reference)
                .unwrap();
            let records = decoders.each_mut().map(|it| it.decode(&cram[at..end]));
            assert_eq!(records.each_ref().map(Option::is_some), certain, "{lines}");
            decoded += expected.as_ref().map_or(0, Vec::len);
            let [whole, only] = records;
            if certain[0] {
                assert_eq!(whole, expected);
            }
            if certain[1] {
                let expected = expected.map(|records| records.into_iter().map(counted).collect());
                assert_eq!(only, expected);
            }
            at = end;
        }
        assert_eq!(decoded, records.len());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn the_records_are_htsjdks() {
        check(
            "cram-decode",
            [true, true],
            "a\t99\tchr1\t1\t60\t10M\t=\t1\t12\tACGTTGCAAC\tIIIIIIIIII\tRG:Z:g\n\
             a\t147\tchr1\t1\t60\t5M2D5M\t=\t1\t-12\tACGTTAACAC\tIIIIIIIIII\n\
             b\t163\tchr1\t1\t60\t5M2I3M\t=\t1\t-10\tACGTTGGGCA\tIIIIIIIIII\tXB:B:S,1,2\n\
             b\t83\tchr1\t1\t60\t10M\t=\t1\t10\tACGATGCAAC\tIIIIIIIIII\tNM:i:7\n\
             c\t73\tchr1\t11\t0\t2S8M\t=\t11\t0\tNNACGTTGCA\tIIIIIIIIII\tXA:A:q\tXF:f:1.5\n\
             c\t133\tchr1\t11\t0\t*\t=\t11\t0\tACRTTGCAAC\tIIIIIIIIII\n\
             d\t65\tchr1\t21\t9\t10M\t=\t101\t90\tACGTTGCAAC\tIIIIIIIIII\n\
             e\t0\tchr1\t31\t9\t10M\t*\t0\t0\tACGTTGCAAC\tIIIIIIIIII\tMD:Z:10",
        );
    }

    #[test]
    fn unplaced_records_are_htsjdks() {
        check(
            "cram-decode-unplaced",
            [true, true],
            "f\t77\t*\t0\t0\t*\t*\t0\t0\tACGTTGCAAC\tIIIIIIIIII\n\
             f\t141\t*\t0\t0\t*\t*\t0\t0\tACGTTGCAAC\tIIIIIIIIII\n",
        );
    }

    /// `*` is a name to htsjdk, a pair's too, and a number is one like another.
    #[test]
    fn a_read_named_star_keeps_its_name() {
        let read =
            |name: &str| format!("{name}\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTTGCAAC\tIIIIIIIIII\n");
        check(
            "cram-decode-numbered",
            [true, true],
            &(read("1") + &read("0*") + &read("a")),
        );
        check(
            "cram-left-star",
            [false, true],
            &(read("a")
                + "*\t99\tchr1\t11\t60\t10M\t=\t21\t20\tACGTTGCAAC\tIIIIIIIIII\n\
                   *\t147\tchr1\t21\t60\t10M\t=\t11\t-20\tACGTTGCAAC\tIIIIIIIIII\n"),
        );
    }

    /// What needs a rule of htsjdk's that is not written here is left to it.
    #[test]
    fn only_an_uncertain_container_is_left() {
        for (name, certain, line) in [
            ("bases", [false, false], "10M\t*\t0\t0\t*\t*"),
            ("scores", [true, true], "4M\t*\t0\t0\tACGT\t*"),
            ("end", [false, true], "4M1I\t*\t0\t0\tACGTA\tIIIII"),
            ("inside", [true, true], "3M1I1M\t*\t0\t0\tACGAT\tIIIII"),
        ] {
            let line = format!("a\t0\tchr1\t1\t60\t{line}\n");
            check(&format!("cram-left-{name}"), certain, &line);
        }
    }

    /// The tags of a read that is only counted are not looked at, so what `bam_record` would leave
    /// to htsjdk-cram is told from the container's dictionary of them.
    #[test]
    fn a_container_with_tags_to_look_at_is_left_when_counted() {
        assert!(passes(&[vec![], vec![*b"NMc", *b"MDZ"]]));
        for tags in [
            vec![*b"RGZ"],
            vec![*b"NMc", *b"cFc"],
            vec![*b"XHH"],
            vec![*b"NMc", *b"MDZ", *b"NMs"],
        ] {
            assert!(!passes(&[vec![], tags]));
        }
    }

    /// Nor are its bases restored, where noodles would find that the slice has no reference for them.
    #[test]
    fn a_read_outside_the_bases_of_its_slice_is_left() {
        let read = |start| BamRecord {
            alignment_start: start,
            cigar: Cigar::new(vec![CigarElement {
                length: 4,
                op: Op::M,
            }]),
            ..BamRecord::default()
        };
        let region = Some((11, &b"ACGTAC"[..]));
        let offset = |start| offset(&read(start), region).ok().map(|(at, _)| at);
        assert_eq!([10, 11, 13, 14].map(offset), [None, Some(0), Some(2), None]);
    }
}
