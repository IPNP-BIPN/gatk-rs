//! The one boundary between noodles' records and the in-memory types gatk-rs still holds
//! (htsjdk-bam's `BamRecord` and `SamHeader`), until the gatk-engine `Read` type replaces them
//! (IPNP-BIPN/gatk-rs#1727, step 2c). noodles reads; this only moves the values across.
//!
//! What the in-memory type keeps of htsjdk's model, because GATK's code sees it: an integer tag is
//! one integer whatever its width on disk, an `H` tag is a signed byte array, a missing name is
//! `*`, a missing position is 0 and a missing mapping quality is 255.

use htsjdk_bam::cigar::{Cigar, CigarElement, Op};
use htsjdk_bam::header::{ProgramRecord, ReadGroup, SamHeader, SequenceRecord};
use htsjdk_bam::{BamRecord, Tag, TagValue, Tags};
use noodles::sam;
use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record_buf::data::field::value::Array;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::alignment::RecordBuf;

/// One byte per char, as htsjdk reads a BAM's text (ISO-8859-1).
fn latin1(bytes: &[u8]) -> String {
    match std::str::from_utf8(bytes) {
        // Nearly every name and string is ASCII, where the two readings agree.
        Ok(text) if text.is_ascii() => text.to_owned(),
        _ => bytes.iter().map(|&b| b as char).collect(),
    }
}

fn op(kind: Kind) -> Op {
    match kind {
        Kind::Match => Op::M,
        Kind::Insertion => Op::I,
        Kind::Deletion => Op::D,
        Kind::Skip => Op::N,
        Kind::SoftClip => Op::S,
        Kind::HardClip => Op::H,
        Kind::Pad => Op::P,
        Kind::SequenceMatch => Op::Eq,
        Kind::SequenceMismatch => Op::X,
    }
}

/// A tag value as htsjdk's model holds it; `None` for an `H` string that is not hex.
fn tag_value(value: &Value) -> Option<TagValue> {
    Some(match value {
        Value::Character(c) => TagValue::Char(*c),
        Value::Int8(v) => TagValue::Int(i64::from(*v)),
        Value::UInt8(v) => TagValue::Int(i64::from(*v)),
        Value::Int16(v) => TagValue::Int(i64::from(*v)),
        Value::UInt16(v) => TagValue::Int(i64::from(*v)),
        Value::Int32(v) => TagValue::Int(i64::from(*v)),
        Value::UInt32(v) => TagValue::Int(i64::from(*v)),
        Value::Float(v) => TagValue::Float(*v),
        Value::String(s) => TagValue::Str(latin1(s)),
        Value::Hex(s) => TagValue::ByteArray {
            values: s
                .chunks(2)
                .map(|pair| {
                    let pair = std::str::from_utf8(pair).ok()?;
                    u8::from_str_radix(pair, 16).ok().map(|b| b as i8)
                })
                .collect::<Option<_>>()?,
            unsigned: false,
        },
        Value::Array(array) => match array {
            Array::Int8(v) => TagValue::ByteArray {
                values: v.clone(),
                unsigned: false,
            },
            Array::UInt8(v) => TagValue::ByteArray {
                values: v.iter().map(|&x| x as i8).collect(),
                unsigned: true,
            },
            Array::Int16(v) => TagValue::ShortArray {
                values: v.clone(),
                unsigned: false,
            },
            Array::UInt16(v) => TagValue::ShortArray {
                values: v.iter().map(|&x| x as i16).collect(),
                unsigned: true,
            },
            Array::Int32(v) => TagValue::IntArray {
                values: v.clone(),
                unsigned: false,
            },
            Array::UInt32(v) => TagValue::IntArray {
                values: v.iter().map(|&x| x as i32).collect(),
                unsigned: true,
            },
            Array::Float(v) => TagValue::FloatArray(v.clone()),
        },
    })
}

/// A record noodles decoded, as a `BamRecord`. `Err` names the tag whose value htsjdk's model
/// cannot hold.
pub fn record(r: &RecordBuf) -> Result<BamRecord, String> {
    let index = |id: Option<usize>| id.map_or(-1, |i| i as i32);
    let position = |p: Option<noodles::core::Position>| p.map_or(0, |p| usize::from(p) as i32);
    let mut tags = Tags::new();
    for (tag, value) in r.data().iter() {
        let name: [u8; 2] = *tag.as_ref();
        let value = tag_value(value)
            .ok_or_else(|| format!("{}{}: not a hex string", name[0] as char, name[1] as char))?;
        tags.insert(Tag::new(&name), value);
    }
    Ok(BamRecord {
        read_name: r.name().map_or_else(|| "*".to_string(), |n| latin1(n)),
        flags: u16::from(r.flags()),
        reference_index: index(r.reference_sequence_id()),
        alignment_start: position(r.alignment_start()),
        mapping_quality: r.mapping_quality().map_or(255, u8::from),
        cigar: Cigar::new(
            r.cigar()
                .as_ref()
                .iter()
                .map(|o| CigarElement {
                    length: o.len() as u32,
                    op: op(o.kind()),
                })
                .collect(),
        ),
        mate_reference_index: index(r.mate_reference_sequence_id()),
        mate_alignment_start: position(r.mate_alignment_start()),
        inferred_insert_size: r.template_length(),
        read_bases: r.sequence().as_ref().to_vec(),
        base_qualities: r.quality_scores().as_ref().to_vec(),
        tags,
    })
}

/// A header noodles read, as a `SamHeader`: each line's fields in the order noodles keeps them.
pub fn header(h: &sam::Header) -> SamHeader {
    use htsjdk_bam::header::Attributes;
    let fields = |out: &mut Attributes, other: &mut dyn Iterator<Item = (&[u8; 2], &[u8])>| {
        for (tag, value) in other {
            out.set(&latin1(tag), &latin1(value));
        }
    };
    let mut out = SamHeader {
        attributes: Attributes::new(),
        ..SamHeader::default()
    };
    if let Some(hd) = h.header() {
        let version = hd.version();
        out.attributes
            .set("VN", &format!("{}.{}", version.major(), version.minor()));
        fields(
            &mut out.attributes,
            &mut hd
                .other_fields()
                .iter()
                .map(|(k, v)| (k.as_ref(), v.as_ref())),
        );
    }
    for (name, sq) in h.reference_sequences() {
        let mut record = SequenceRecord::new(&latin1(name), usize::from(sq.length()) as i32);
        fields(
            &mut record.attributes,
            &mut sq
                .other_fields()
                .iter()
                .map(|(k, v)| (k.as_ref(), v.as_ref())),
        );
        out.sequences.push(record);
    }
    for (id, rg) in h.read_groups() {
        let mut record = ReadGroup::new(&latin1(id));
        fields(
            &mut record.attributes,
            &mut rg
                .other_fields()
                .iter()
                .map(|(k, v)| (k.as_ref(), v.as_ref())),
        );
        out.read_groups.push(record);
    }
    for (id, pg) in h.programs().as_ref() {
        let mut record = ProgramRecord::new(&latin1(id));
        fields(
            &mut record.attributes,
            &mut pg
                .other_fields()
                .iter()
                .map(|(k, v)| (k.as_ref(), v.as_ref())),
        );
        out.programs.push(record);
    }
    out.comments = h
        .comments()
        .iter()
        .map(|c| format!("@CO\t{}", latin1(c)))
        .collect();
    out
}

/// What htsjdk writes for a `String`: each UTF-16 unit's low byte.
pub fn latin1_bytes(text: &str) -> Vec<u8> {
    if text.is_ascii() {
        return text.as_bytes().to_vec();
    }
    text.encode_utf16().map(|u| (u & 0xFF) as u8).collect()
}

fn kind(op: Op) -> Kind {
    match op {
        Op::M => Kind::Match,
        Op::I => Kind::Insertion,
        Op::D => Kind::Deletion,
        Op::N => Kind::Skip,
        Op::S => Kind::SoftClip,
        Op::H => Kind::HardClip,
        Op::P => Kind::Pad,
        Op::Eq => Kind::SequenceMatch,
        Op::X => Kind::SequenceMismatch,
    }
}

/// A value as noodles writes it, an integer at the width htsjdk's `BinaryTagCodec` picks.
fn value(value: &TagValue) -> Result<Value, String> {
    Ok(match value {
        TagValue::Char(c) => Value::Character(*c),
        TagValue::Int(v) => {
            let v = *v;
            match htsjdk_bam::tag::integer_type(v).map_err(|e| format!("{e:?}"))? {
                b'c' => Value::Int8(v as i8),
                b'C' => Value::UInt8(v as u8),
                b's' => Value::Int16(v as i16),
                b'S' => Value::UInt16(v as u16),
                b'i' => Value::Int32(v as i32),
                _ => Value::UInt32(v as u32),
            }
        }
        TagValue::Float(v) => Value::Float(*v),
        TagValue::Str(s) => Value::String(latin1_bytes(s).into()),
        TagValue::ByteArray { values, unsigned } => Value::Array(if *unsigned {
            Array::UInt8(values.iter().map(|&x| x as u8).collect())
        } else {
            Array::Int8(values.clone())
        }),
        TagValue::ShortArray { values, unsigned } => Value::Array(if *unsigned {
            Array::UInt16(values.iter().map(|&x| x as u16).collect())
        } else {
            Array::Int16(values.clone())
        }),
        TagValue::IntArray { values, unsigned } => Value::Array(if *unsigned {
            Array::UInt32(values.iter().map(|&x| x as u32).collect())
        } else {
            Array::Int32(values.clone())
        }),
        TagValue::FloatArray(values) => Value::Array(Array::Float(values.clone())),
    })
}

/// A `BamRecord` as noodles writes it, into `out`, its tags in the order the record holds them.
/// `Err` names a tag whose integer no BAM type holds.
pub fn record_buf(r: &BamRecord, out: &mut RecordBuf) -> Result<(), String> {
    use noodles::core::Position;
    use noodles::sam::alignment::record::cigar::Op as NoodlesOp;
    let index = |i: i32| usize::try_from(i).ok();
    let position = |p: i32| usize::try_from(p).ok().and_then(Position::new);
    *out.name_mut() = (r.read_name != "*").then(|| latin1_bytes(&r.read_name).into());
    *out.flags_mut() = r.flags.into();
    *out.reference_sequence_id_mut() = index(r.reference_index);
    *out.alignment_start_mut() = position(r.alignment_start);
    *out.mapping_quality_mut() = sam::alignment::record::MappingQuality::new(r.mapping_quality);
    *out.cigar_mut() = r
        .cigar
        .elements
        .iter()
        .map(|e| NoodlesOp::new(kind(e.op), e.length as usize))
        .collect();
    *out.mate_reference_sequence_id_mut() = index(r.mate_reference_index);
    *out.mate_alignment_start_mut() = position(r.mate_alignment_start);
    *out.template_length_mut() = r.inferred_insert_size;
    *out.sequence_mut() = r.read_bases.clone().into();
    *out.quality_scores_mut() = r.base_qualities.clone().into();
    let data = out.data_mut();
    data.clear();
    for (tag, v) in r.tags.iter() {
        let name = tag.name();
        let v = value(v).map_err(|e| format!("{}{}: {e}", name[0] as char, name[1] as char))?;
        data.insert(name.into(), v);
    }
    Ok(())
}
