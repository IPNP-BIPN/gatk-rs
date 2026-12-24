//! `SplitCRAM`, ported from `org.broadinstitute.hellbender.tools.SplitCRAM` (GATK 4.6.2.0).
//!
//! A CRAM cut into shards without a single record being decoded. The tool walks containers, reads
//! the record count each one declares in its header, and starts a new output once the count
//! reaches a threshold. What is here is where the cuts fall, what the outputs are called, and
//! [`rewritten`], the bytes `Container.write` gives a container that was read: its blocks keep
//! their compressed bytes, and its headers do not.
//!
//! # The threshold is a minimum
//!
//! ```java
//! while (cramContainerIterator.hasNext() && (records < shardRecords)) {
//!     final Container container = cramContainerIterator.next();
//!     container.write(cramHeader.getCRAMVersion(), os);
//!     records += container.getContainerHeader().getNumberOfRecords();
//! }
//! ```
//!
//! The test comes before the container is read and the count is added after, so a shard overshoots
//! by up to one whole container. The test being strict, a threshold exactly the size of a container
//! still gives one container per shard: the first container takes the running count to the
//! threshold and the loop stops. One above it takes a second container.
//!
//! # `--shard-max-output-count` does not limit anything above one
//!
//! ```java
//! while (cramContainerIterator.hasNext()) {
//!     int shardOuputCount = 0;
//!     ...
//!     shardOuputCount++;
//!     if ( shardMaxOutputCount != 0 && shardOuputCount >= shardMaxOutputCount ) { break; }
//! }
//! ```
//!
//! The counter is declared inside the outer loop, so every shard resets it and it is always one
//! when tested. Only the value 1 ever stops the run: 2 and 3 leave every shard standing, which is
//! what the golden shows over a five-container input. [`plan`] keeps the reset where the reference
//! put it rather than repairing it.
//!
//! # The name is a format string, checked before anything is read
//!
//! `onStartup` refuses a template that `%[0-9]*d` cannot find anywhere in it, and does so with a
//! bare `IllegalArgumentException` rather than a `UserException`. So `%04d` passes, and a width
//! carrying a flag such as `%-4d` does not.

use htsjdk_cram::block::ContentType;
use htsjdk_cram::compression_header::{crc32, raw_block};
use htsjdk_cram::file::{ContainerWalk, DeferredBlock};
use htsjdk_cram::varint::{write_unsigned_itf8, write_unsigned_ltf8};

/// `SplitCRAM.DEFAULT_SHARD_RECORDS`.
pub const DEFAULT_SHARD_RECORDS: i64 = 10_000_000;

/// The default `--output`, relative to the working directory.
pub const DEFAULT_TEMPLATE: &str = "output_%04d.cram";

/// What the run refuses, which it does before opening the input.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SplitError {
    TemplateMissingFormatter { template: String },
}

impl SplitError {
    pub fn java_class(&self) -> &str {
        "java.lang.IllegalArgumentException"
    }

    pub fn message(&self) -> String {
        match self {
            SplitError::TemplateMissingFormatter { template } => {
                format!("output template missing a %d enumerator formatter: {template}")
            }
        }
    }
}

/// One `%[0-9]*d` found in a template: where it is, and the width it asks for.
struct Formatter {
    start: usize,
    end: usize,
    width: usize,
    zero_padded: bool,
}

/// `SplitCRAM.numeratorFormat.matcher(template).find()`, which is a search rather than a match, so
/// the formatter can be anywhere in the name.
fn find_formatter(template: &str) -> Option<Formatter> {
    let bytes = template.as_bytes();
    for start in 0..bytes.len() {
        if bytes[start] != b'%' {
            continue;
        }
        let mut end = start + 1;
        while end < bytes.len() && bytes[end].is_ascii_digit() {
            end += 1;
        }
        if end < bytes.len() && bytes[end] == b'd' {
            let digits = &template[start + 1..end];
            return Some(Formatter {
                start,
                end: end + 1,
                width: digits.parse().unwrap_or(0),
                zero_padded: digits.starts_with('0'),
            });
        }
    }
    None
}

/// `onStartup`'s check.
pub fn accepts_template(template: &str) -> bool {
    find_formatter(template).is_some()
}

/// `String.format(cramOutputTemplate, shard)` for the one conversion the check allows.
pub fn format_name(template: &str, shard: i32) -> Option<String> {
    let formatter = find_formatter(template)?;
    let digits = shard.to_string();
    let padded = if digits.len() >= formatter.width {
        digits
    } else {
        let fill = if formatter.zero_padded { '0' } else { ' ' };
        let mut padded = String::new();
        for _ in digits.len()..formatter.width {
            padded.push(fill);
        }
        padded.push_str(&digits);
        padded
    };
    Some(format!(
        "{}{padded}{}",
        &template[..formatter.start],
        &template[formatter.end..]
    ))
}

/// One output: its name, and the record count of every container that went into it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Shard {
    pub name: String,
    pub containers: Vec<i32>,
}

impl Shard {
    /// What the inner loop counted, which is what decided the cut after it.
    pub fn records(&self) -> i64 {
        self.containers.iter().map(|count| *count as i64).sum()
    }
}

/// Where a container goes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Place {
    /// The first of the shard of this number.
    Opens(i32),
    /// The shard the one before it went to.
    Continues,
    /// Nowhere: the run ended with the shard before it.
    Nowhere,
}

/// `doWork`'s two loops, asked about one container at a time.
///
/// shortcut: a threshold of zero or less, with which the reference writes empty shards until the
/// disk is full, is a threshold of one here; nothing to upgrade unless it learns to refuse it.
pub struct Cuts {
    shard_records: i64,
    max_output_count: i32,
    shard: i32,
    records: i64,
}

impl Cuts {
    /// `max_output_count` is `--shard-max-output-count`, where 0 is off and, through the reset
    /// above, every value over 1 is off as well.
    pub fn new(shard_records: i64, max_output_count: i32) -> Self {
        Cuts {
            shard_records,
            max_output_count,
            shard: 0,
            records: 0,
        }
    }

    /// Where the next container goes, which declares `records` records.
    pub fn place(&mut self, records: i32) -> Place {
        let full = self.records >= self.shard_records.max(1);
        let place = if self.shard > 0 && !full {
            Place::Continues
        } else if self.shard > 0 && self.max_output_count != 0 && self.max_output_count <= 1 {
            return Place::Nowhere;
        } else {
            self.shard += 1;
            self.records = 0;
            Place::Opens(self.shard - 1)
        };
        self.records += i64::from(records);
        place
    }
}

/// `doWork`: the containers of one CRAM grouped into shards.
///
/// `containers` is the record count each container declares, in file order.
pub fn plan(
    containers: &[i32],
    shard_records: i64,
    max_output_count: i32,
    template: &str,
) -> Result<Vec<Shard>, SplitError> {
    if !accepts_template(template) {
        return Err(SplitError::TemplateMissingFormatter {
            template: template.to_string(),
        });
    }
    // An empty CRAM never enters the outer loop, so it produces no shard rather than an empty one.
    let mut shards: Vec<Shard> = Vec::new();
    let mut cuts = Cuts::new(shard_records, max_output_count);
    for count in containers {
        match cuts.place(*count) {
            Place::Opens(shard) => shards.push(Shard {
                name: format_name(template, shard).expect("the template was checked"),
                containers: vec![*count],
            }),
            Place::Continues => shards
                .last_mut()
                .expect("one is open")
                .containers
                .push(*count),
            Place::Nowhere => break,
        }
    }
    Ok(shards)
}

/// `Container.write` of a container `htsjdk_cram::file::read_container_deferred` read from
/// `bytes`, whose `blocks` it left compressed there.
///
/// The compression header is written again as an uncompressed block, its maps in htsjdk's order;
/// each slice header again, naming its external blocks by ascending content id, the order they are
/// then written in behind the core block; and the container header again, for the size and the
/// landmarks this makes. For a file htsjdk wrote that is the bytes that were read, and for one
/// samtools wrote it is not.
pub fn rewritten(
    container: &ContainerWalk,
    blocks: &[DeferredBlock],
    bytes: &[u8],
    major: u8,
) -> Vec<u8> {
    let itf8 = |out: &mut Vec<u8>, value: i32| out.extend_from_slice(&write_unsigned_itf8(value).0);
    let mut body = container
        .compression_header
        .as_ref()
        .map(|header| header.write_block(major))
        .unwrap_or_default();
    let mut landmarks = Vec::with_capacity(container.slices.len());
    let mut blocks = blocks.iter();
    for slice in &container.slices {
        landmarks.push(body.len() as i32);
        let mut kept: Vec<_> = slice.blocks.iter().zip(blocks.by_ref()).collect();
        kept.sort_by_key(|(block, _)| (block.content_type != ContentType::Core, block.content_id));
        let mut header = slice.header.clone();
        header.content_ids = kept
            .iter()
            .filter(|(block, _)| block.content_type != ContentType::Core)
            .map(|(block, _)| block.content_id)
            .collect();
        header.tags = rewritten_tags(&header.tags);
        body.extend(raw_block(
            ContentType::MappedSlice,
            &header.write(major),
            major,
        ));
        for (block, at) in kept {
            let content = &bytes[at.range.clone()];
            let start = body.len();
            body.extend([at.method as u8, block.content_type as u8]);
            itf8(&mut body, block.content_id);
            itf8(&mut body, content.len() as i32);
            itf8(&mut body, at.uncompressed_size);
            let unchanged = bytes[..at.range.start].ends_with(&body[start..]);
            body.extend_from_slice(content);
            if major >= 3 {
                // The checksum that was read covers the same bytes, and the reader compared it.
                match bytes.get(at.range.end..at.range.end + 4) {
                    Some(checksum) if unchanged => body.extend_from_slice(checksum),
                    _ => body.extend(crc32(&body[start..]).to_le_bytes()),
                }
            }
        }
    }

    // `ContainerHeader.write`.
    let header = &container.header;
    let mut out = (body.len() as i32).to_le_bytes().to_vec();
    itf8(&mut out, header.reference_context_id);
    itf8(&mut out, header.alignment_start);
    itf8(&mut out, header.alignment_span);
    itf8(&mut out, header.record_count);
    out.extend_from_slice(&write_unsigned_ltf8(header.global_record_counter).0);
    out.extend_from_slice(&write_unsigned_ltf8(header.base_count).0);
    itf8(&mut out, header.block_count);
    itf8(&mut out, landmarks.len() as i32);
    for landmark in landmarks {
        itf8(&mut out, landmark);
    }
    if major >= 3 {
        out.extend(crc32(&out).to_le_bytes());
    }
    out.extend_from_slice(&body);
    out
}

/// A slice's tags, which the reference decodes and encodes again. Bytes it could not have decoded
/// stay as they are.
fn rewritten_tags(tags: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(tags.len());
    let written = htsjdk_bam::tag::Tags::read(tags).is_ok_and(|read| {
        let mut tags = read.decoded().into_owned().into_iter();
        tags.all(|(tag, value)| htsjdk_bam::tag::write_tag(&mut out, tag, &value).is_ok())
    });
    if written {
        out
    } else {
        tags.to_vec()
    }
}
