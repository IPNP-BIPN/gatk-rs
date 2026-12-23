//! The Feature-file branch of `-L`, ported from `IntervalUtils.featureFileToIntervals` and the
//! codec resolution `FeatureManager.isFeatureFile` performs (GATK 4.6.2.0).
//!
//! This fills the seam [`crate::interval_args::NoFeatureSources`] was standing in for. The
//! `interval-file` suite has measured the answer since it was written; what was missing was a
//! codec to produce it.
//!
//! # A Feature file is recognised by codec, not by extension
//!
//! `FeatureManager` asks every registered codec's `canDecode`, and a codec answers on the path.
//! `BEDCodec.canDecode` strips one block-compressed extension and then tests for `.bed`, so
//! `regions.BED.gz` is a Feature file and `regions.bed.gz.gz` is not. `IntervalListCodec.canDecode`
//! strips nothing, so `.interval_list.bgz` is not one either. Nothing looks inside the file, which
//! is why a `.list` whose contents are BED is **not** a Feature file and reaches the interval
//! reader instead, where it fails as a malformed locus. That row is in the golden.
//!
//! # The coordinates come from the codec, not from a conversion here
//!
//! ```text
//! chr1  0  10        the BED line
//! chr1:1-10          the interval -L produces
//! ```
//!
//! The +1 is `BEDCodec`'s `StartOffset.ONE`, applied while decoding. This module does not shift
//! anything: `createGenomeLoc(feature, true)` takes the feature's own start and end. A port that
//! converted here as well would be off by one, and a port that converted here *instead* would
//! agree until someone constructed the codec at `StartOffset.ZERO`. `IntervalListCodec` needs no
//! shift at all: its file is 1-based already.
//!
//! # One of the three codecs opens the file
//!
//! `BEDCodec` and `IntervalListCodec` answer `canDecode` on the path; `VCFCodec` reads the first
//! eighteen bytes and looks for `##fileformat=VCFv4`. So the extension decides for two of the
//! three and the contents decide for the other, and a `.list` holding a VCF body is a Feature file
//! while a `.list` holding a BED body is not. Both rows are in the golden.
//!
//! # An interval list validates against two dictionaries, not one
//!
//! `IntervalListCodec.readActualHeader` reads the file's **own** `@SQ` lines and decodes every
//! record against those, and only then does `createGenomeLoc` check the result against the
//! **reference** dictionary. The two are different checks with different outcomes: a contig the
//! file does not declare is dropped and the file still loads, while a contig the file declares and
//! the reference does not kills the argument. A port with one dictionary cannot produce both.

use std::path::Path;

use htsjdk_bam::header::SamHeader;
use htsjdk_tribble::bed::{self, StartOffset};
use htsjdk_tribble::{interval_list, vcf};
use htsjdk_vcf::genotype_parse::{parse_genotypes, GenotypeContext};

use crate::feature_reader::{self, has_block_compressed_extension};
use crate::interval::SimpleInterval;
use crate::interval_args::{FeatureIntervals, IntervalArgumentError};

/// The codecs this port registers, which is the subset of GATK's that reads intervals.
///
/// BED, interval list and VCF. GATK registers more (BCF, gVCF variants, table codecs), and none of
/// them produce intervals for `-L` in a way this suite reaches.
pub struct RegisteredCodecs;

impl RegisteredCodecs {
    /// `IntervalUtils.featureFileToIntervals` over a BED body: one interval per feature, in file
    /// order.
    ///
    /// A line the codec answers `null` for (blank, header, or fewer than two fields) contributes
    /// nothing, because the reference's iterator skips nulls rather than stopping.
    pub fn bed_intervals(
        &self,
        text: &str,
        header: &SamHeader,
        path_hint: &str,
    ) -> Result<Vec<SimpleInterval>, IntervalArgumentError> {
        let mut intervals: Vec<SimpleInterval> = Vec::new();
        for line in text.lines() {
            let decoded = bed::decode(line, StartOffset::One).map_err(|error| {
                refused(path_hint, line, error.class(), &error.message(), &intervals)
            })?;
            let Some(feature) = decoded else {
                continue;
            };
            // `createGenomeLoc(feature, true)` validates against the dictionary, so a contig the
            // header does not hold is refused here and not silently kept.
            intervals.push(crate::interval::parse_interval(
                &format!("{}:{}-{}", feature.contig, feature.start, feature.end),
                header,
            )?);
        }
        Ok(intervals)
    }

    /// The same over an `.interval_list`, whose codec carries a dictionary of its own.
    ///
    /// The dictionary is the file's `@SQ` lines, read by `readActualHeader` before the first
    /// record, so a file with no `@SQ` at all decodes every record to `null` and loads as no
    /// intervals rather than as an error.
    pub fn interval_list_intervals(
        &self,
        text: &str,
        reference: &SamHeader,
        path_hint: &str,
    ) -> Result<Vec<SimpleInterval>, IntervalArgumentError> {
        let file_dictionary = htsjdk_bam::reader::parse_header_text(text);
        let mut intervals: Vec<SimpleInterval> = Vec::new();
        for line in text.lines() {
            let decoded = interval_list::decode(line, Some(&file_dictionary)).map_err(|error| {
                refused(path_hint, line, error.class(), &error.message(), &intervals)
            })?;
            let Some(record) = decoded else {
                continue;
            };
            intervals.push(crate::interval::parse_interval(
                &format!("{}:{}-{}", record.contig, record.start, record.end),
                reference,
            )?);
        }
        Ok(intervals)
    }
}

/// What `featureFileToIntervals` throws of the feature file `path` where its codec refuses `line`
/// with `class` and `message`, after the features `read`.
///
/// ```java
/// catch (final IllegalArgumentException e) { throw new UserException.MalformedFile(...); }
/// ```
///
/// Only `IllegalArgumentException` is caught. A `TribbleException`, which is what a wrong field
/// count raises, is neither an `IllegalArgumentException` nor a `UserException`, so it leaves the
/// engine as itself: the same malformed file produces two different exception classes depending on
/// which of its lines is wrong. A `NumberFormatException` never comes this far: htsjdk's reader
/// turns it into a `TribbleException`.
fn refused(
    path: &str,
    line: &str,
    class: &'static str,
    message: &str,
    read: &[SimpleInterval],
) -> IntervalArgumentError {
    let last = (read.last()).map(|last| (&last.contig[..], last.start.into(), last.end.into()));
    let place = feature_reader::place_after(last);
    let (class, message) = feature_reader::unread(Some(path), line, class, message, &place);
    if class == "java.lang.IllegalArgumentException" {
        return IntervalArgumentError::FeatureFileMalformed(format!(
            "File file://{} is malformed: Failure while loading intervals from file. caused by \
             {message}",
            absolute(path)
        ));
    }
    IntervalArgumentError::FeatureCodecRefused { class, message }
}

/// `Path.toAbsolutePath`, which keeps the path's `.` and `..` as they were.
fn absolute(path: &str) -> String {
    if Path::new(path).is_absolute() {
        return path.to_string();
    }
    let cwd = std::env::current_dir().unwrap_or_default();
    format!("{}/{path}", cwd.display())
}

/// Which codec claims a path, asked in the reference's own order.
///
/// `FeatureManager` asks every registered codec and takes the first that answers, and the two
/// path-based codecs are asked without opening anything. The VCF one needs the bytes, so it is
/// asked last here, which changes nothing: a `.bed` path and a VCF body cannot both be true of a
/// file the other two claim, since neither of them looks inside.
enum Claimed {
    Bed,
    IntervalList,
    Vcf,
}

impl RegisteredCodecs {
    /// `IntervalUtils.featureFileToIntervals` over a VCF: one interval per record, `getStart()` to
    /// `getEnd()`.
    ///
    /// `getEnd()` is the `END` INFO attribute when the record carries one, and the reference
    /// allele's span otherwise, so a symbolic deletion contributes the interval it declares rather
    /// than one base. The record decoder is htsjdk's and already oracle-backed; this only turns
    /// each decoded record into a locus.
    pub fn vcf_intervals(
        &self,
        text: &str,
        reference: &SamHeader,
        path_hint: &str,
    ) -> Result<Vec<SimpleInterval>, IntervalArgumentError> {
        let mut end = 0;
        for line in text.split_inclusive('\n') {
            end += line.len();
            if line.starts_with("#CHROM") {
                break;
            }
        }
        // A file whose magic matched and whose header the codec refuses. The engine never gets a
        // reader, so this is a GATKException rather than the codec's own exception: a malformed
        // header and a malformed record in the same file are two classes.
        let file = feature_reader::read_vcf(&text[..end]).map_err(|_| {
            IntervalArgumentError::FeatureSourceFailed(format!(
                "Error initializing feature reader for path {path_hint}"
            ))
        })?;
        let (header, version) = (&file.header, file.codec_version);
        // `parseVCFLine` parses the genotypes at the read when the samples are not in order, and
        // nothing here ever looks at them.
        let parsed = header.samples.windows(2).any(|pair| {
            htsjdk_vcf::genotype_type::compare_sample_names(&pair[0], &pair[1])
                == std::cmp::Ordering::Greater
        });
        let mut intervals: Vec<SimpleInterval> = Vec::new();
        // Built once rather than by `decode_line` for every line.
        let info_types = htsjdk_vcf::record_parse::InfoTypes::new(header);
        let mut number = text[..end].lines().count();
        for line in text[end..].lines() {
            let decoded =
                feature_reader::decode_line_with(line, header, &info_types, number, version);
            let decoded = decoded.and_then(|decoded| {
                let Some(decoded) = decoded else {
                    return Ok(None);
                };
                let variant = decoded.variant;
                if let Some(block) = decoded.genotype_block.filter(|_| parsed) {
                    let context = GenotypeContext {
                        line,
                        header,
                        version,
                        contig: &variant.contig,
                        pos: variant.start,
                        line_number: number + 1,
                    };
                    parse_genotypes(&block, &variant.alleles, &context)?;
                }
                Ok(Some(variant))
            });
            let Some(variant) = decoded.map_err(|error| {
                refused(path_hint, line, error.class(), error.message(), &intervals)
            })?
            else {
                continue;
            };
            number += 1;
            intervals.push(crate::interval::parse_interval(
                &format!("{}:{}-{}", variant.contig, variant.start, variant.stop),
                reference,
            )?);
        }
        Ok(intervals)
    }
}

impl FeatureIntervals for RegisteredCodecs {
    fn intervals_from_feature_file(
        &self,
        path: &Path,
        header: &SamHeader,
    ) -> Option<Result<Vec<SimpleInterval>, IntervalArgumentError>> {
        // `canDecode` is asked before the file is opened, exactly as `FeatureManager` asks it, so
        // a path no codec claims never becomes a read attempt. The codecs are asked in turn and
        // the first to answer wins, which is safe here because their extensions are disjoint.
        let name = path.to_string_lossy().to_string();
        let claimed = if bed::can_decode(&name) {
            Claimed::Bed
        } else if interval_list::can_decode(&name) {
            Claimed::IntervalList
        } else {
            // The VCF codec reads the file to answer, and a path it cannot open answers `false`
            // through a caught IOException rather than raising, so an unreadable file is simply
            // not a Feature file and falls through to the branch that reports it.
            let Ok(bytes) = std::fs::read(path) else {
                return None;
            };
            if !vcf::can_decode(&bytes) {
                return None;
            }
            Claimed::Vcf
        };
        // `FeatureDataSource` refuses a block compressed file with no tabix index beside it.
        if has_block_compressed_extension(&name) && !Path::new(&format!("{name}.tbi")).exists() {
            return Some(Err(IntervalArgumentError::MissingIndex(format!(
                "An index is required but was not found for file {name}:{}. Support for unindexed \
                 block-compressed files has been temporarily disabled. Try running \
                 IndexFeatureFile on the input.",
                absolute(&name)
            ))));
        }
        let text = match read_feature_text(path, &name) {
            Some(text) => text,
            None => return Some(Err(IntervalArgumentError::IntervalFileMissing(name))),
        };
        Some(match claimed {
            Claimed::Bed => self.bed_intervals(&text, header, &name),
            Claimed::IntervalList => self.interval_list_intervals(&text, header, &name),
            Claimed::Vcf => self.vcf_intervals(&text, header, &name),
        })
    }
}

/// The decompressed text of a Feature file, as Tribble's reader opens it: through a
/// `BlockCompressedInputStream` when the path carries one of `IOUtil.BLOCK_COMPRESSED_EXTENSIONS`,
/// and as it is otherwise. `None` for a file that cannot be read, or one the extension calls
/// block compressed and that is not BGZF.
fn read_feature_text(path: &Path, name: &str) -> Option<String> {
    if !has_block_compressed_extension(name) {
        return std::fs::read_to_string(path).ok();
    }
    let bytes = std::fs::read(path).ok()?;
    let inflated = htsjdk_bgzf::read::decompress_all(&bytes).ok()?;
    String::from_utf8(inflated).ok()
}
