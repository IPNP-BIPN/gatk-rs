//! `BwaSparkEngine.ReadAligner`: one partition of reads through BWA-MEM and back into records.
//!
//! GATK calls BWA through `gatk-bwamem-jni` and builds each record itself in
//! `BwaMemAlignmentUtils.applyAlignment`. Here the aligning is `bwa-mem4`, which answers with SAM,
//! so the alignment's own fields are read from its lines and what `applyAlignment` takes from the
//! input (the name, the bases as stored, the qualities, the read group) comes from the input.
//! Measured against the JNI on 6000 paired and 6205 single-end records, those fields agree
//! exactly, except that `bwa-mem4` adds an `MC` tag the JNI has no field for.
//!
//! The batch is the partition, as the JNI's is: `-K` is set past anything a partition can hold,
//! because a batch's insert-size statistics decide the pairs in it.

use std::io::{BufRead, BufReader, Write};

use clap::Parser;
use htsjdk_bam::cigar::Cigar;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue, Tags};

/// `bwa-mem4 index`, whose arguments its own binary parses as a subcommand.
#[derive(Parser)]
struct IndexCommand {
    #[command(flatten)]
    args: bwa_mem4::cmd_index::IndexArgs,
}

/// `bwa-mem4 mem`, the same way.
#[derive(Parser)]
struct MemCommand {
    #[command(flatten)]
    args: bwa_mem4::cmd_mem::MemArgs,
}

/// The contigs an image holds, in its order.
pub fn image_contigs(image: &[u8]) -> Result<Vec<String>, String> {
    let fasta = fasta_from_image(image)?;
    Ok(String::from_utf8_lossy(&fasta)
        .lines()
        .filter_map(|line| line.strip_prefix('>').map(str::to_string))
        .collect())
}

/// `FmIndex` and `BntSeq` read a prefix on disk, and the image is the only thing naming the contigs.
pub fn fasta_from_image(image: &[u8]) -> Result<Vec<u8>, String> {
    let bad = || "not a BWA-MEM index image".to_string();
    let read64 = |at: usize| -> Result<u64, String> {
        image
            .get(at..at + 8)
            .map(|b| u64::from_le_bytes(b.try_into().expect("eight bytes")))
            .ok_or_else(bad)
    };
    let read32 = |at: usize| -> Result<u32, String> {
        image
            .get(at..at + 4)
            .map(|b| u32::from_le_bytes(b.try_into().expect("four bytes")))
            .ok_or_else(bad)
    };
    let bwt_size = read64(56)? as usize;
    let n_sa = read64(1104)? as usize;
    let bns = crate::bwa_index_image::BWT_STRUCT_BYTES
        .checked_add(bwt_size.checked_mul(4).ok_or_else(bad)?)
        .and_then(|at| at.checked_add(n_sa.checked_mul(8)?))
        .ok_or_else(bad)?;
    let l_pac = read64(bns)? as usize;
    let n_seqs = read32(bns + 8)? as usize;
    let n_holes = read32(bns + 24)? as usize;
    let holes = bns + crate::bwa_index_image::BNS_STRUCT_BYTES;
    let anns = holes + n_holes * crate::bwa_index_image::AMB_STRUCT_BYTES;
    let mut text = anns + n_seqs * crate::bwa_index_image::ANN_STRUCT_BYTES;
    let mut names = Vec::with_capacity(n_seqs);
    for _ in 0..n_seqs {
        let end_of = |from: usize| {
            image
                .get(from..)
                .and_then(|rest| rest.iter().position(|&byte| byte == 0))
                .map(|length| from + length)
                .ok_or_else(bad)
        };
        let name_end = end_of(text)?;
        names.push(image[text..name_end].to_vec());
        text = end_of(name_end + 1)? + 1;
    }
    let pac = image.get(text..text + l_pac / 4 + 1).ok_or_else(bad)?;
    let mut bases: Vec<u8> = (0..l_pac)
        .map(|i| b"ACGT"[usize::from(pac[i >> 2] >> ((!i & 3) << 1) & 3)])
        .collect();
    // A hole goes back to being a hole, so that the index's own `lrand48` fills it again.
    for hole in 0..n_holes {
        let at = holes + hole * crate::bwa_index_image::AMB_STRUCT_BYTES;
        let offset = read64(at)? as usize;
        let length = read32(at + 8)? as usize;
        bases
            .get_mut(offset..offset + length)
            .ok_or_else(bad)?
            .fill(b'N');
    }
    let mut fasta = Vec::with_capacity(l_pac + n_seqs * 32);
    for (index, name) in names.iter().enumerate() {
        let at = anns + index * crate::bwa_index_image::ANN_STRUCT_BYTES;
        let offset = read64(at)? as usize;
        let length = read32(at + 8)? as usize;
        fasta.push(b'>');
        fasta.extend_from_slice(name);
        fasta.push(b'\n');
        fasta.extend_from_slice(bases.get(offset..offset + length).ok_or_else(bad)?);
        fasta.push(b'\n');
    }
    Ok(fasta)
}

/// Where a header has each of its contigs, by name.
type Contigs = std::rc::Rc<std::collections::HashMap<String, i32>>;

/// The index of an image and how `bwa mem` is asked to use it: `options` are the aligner's setters as
/// it spells them, and `header` names the contigs of the answers. The index is built once, when the
/// first batch that holds a read is aligned.
pub struct Bwa<'a> {
    image: &'a [u8],
    options: &'a [String],
    threads: usize,
    contigs: Contigs,
    index: Option<tempfile::TempDir>,
}

impl<'a> Bwa<'a> {
    pub fn new(
        image: &'a [u8],
        options: &'a [String],
        threads: usize,
        header: &SamHeader,
    ) -> Bwa<'a> {
        let mut contigs = std::collections::HashMap::new();
        for (sequence, index) in header.sequences.iter().zip(0..) {
            contigs.entry(sequence.name.clone()).or_insert(index);
        }
        Bwa {
            image,
            options,
            threads,
            contigs: contigs.into(),
            index: None,
        }
    }

    fn index(&mut self) -> Result<std::path::PathBuf, String> {
        const FASTA: &str = "reference.fa";
        if let Some(directory) = &self.index {
            return Ok(directory.path().join(FASTA));
        }
        let directory = tempfile::tempdir().map_err(|error| error.to_string())?;
        let fasta = directory.path().join(FASTA);
        std::fs::write(&fasta, fasta_from_image(self.image)?).map_err(|error| error.to_string())?;
        let index = IndexCommand::try_parse_from(["index", &*fasta.to_string_lossy()])
            .map_err(|error| error.to_string())?;
        bwa_mem4::cmd_index::run(index.args).map_err(|error| error.to_string())?;
        self.index = Some(directory);
        Ok(fasta)
    }
}

/// The reads `BwaMemAligner.alignSeqs` takes in one call, on their way to BWA through a file.
pub struct Batch {
    directory: tempfile::TempDir,
    reads: std::io::BufWriter<std::fs::File>,
    count: usize,
    paired: bool,
}

impl Batch {
    pub fn new(paired: bool) -> Result<Batch, String> {
        let directory = tempfile::tempdir().map_err(|error| error.to_string())?;
        let reads = std::fs::File::create(directory.path().join("reads.fa"))
            .map_err(|error| error.to_string())?;
        Ok(Batch {
            directory,
            reads: std::io::BufWriter::new(reads),
            count: 0,
            paired,
        })
    }

    /// How many reads the batch holds.
    pub fn count(&self) -> usize {
        self.count
    }

    /// Adds a read by its position: a real name could lose a `/1` to BWA's reader, and a pair's two
    /// reads need one name. The qualities stay behind, since BWA looks at none.
    pub fn push(&mut self, read: &BamRecord) -> Result<(), String> {
        let name = if self.paired {
            self.count / 2 * 2
        } else {
            self.count
        };
        self.count += 1;
        writeln!(self.reads, ">{name}")
            .and_then(|()| self.reads.write_all(&read.read_bases))
            .and_then(|()| self.reads.write_all(b"\n"))
            .map_err(|error| error.to_string())
    }

    /// `alignSeqs` itself.
    pub fn align(mut self, bwa: &mut Bwa) -> Result<Answers, String> {
        if self.count > 0 {
            self.reads.flush().map_err(|error| error.to_string())?;
            let path = |name: &str| self.directory.path().join(name).display().to_string();
            let (reads, sam) = (path("reads.fa"), path(SAM));
            let index = bwa.index()?.display().to_string();
            let threads = bwa.threads.max(1).to_string();
            let mut argv = vec!["mem", "-v", "0", "-t", &threads];
            argv.extend(["-K", "1000000000000", "-o", &sam]);
            if self.paired {
                argv.push("-p");
            }
            argv.extend(bwa.options.iter().map(String::as_str));
            argv.extend([index.as_str(), reads.as_str()]);
            let argv: Vec<String> = argv.into_iter().map(str::to_string).collect();
            let mem = MemCommand::try_parse_from(&argv).map_err(|error| error.to_string())?;
            bwa_mem4::cmd_mem::run(mem.args, &argv).map_err(|error| error.to_string())?;
            std::fs::remove_file(reads).map_err(|error| error.to_string())?;
        }
        Ok(Answers {
            directory: self.directory,
            lines: None,
            line: String::new(),
            contigs: bwa.contigs.clone(),
            count: self.count,
            paired: self.paired,
            read: 0,
            next: None,
        })
    }
}

/// The file of a batch's directory BWA writes.
const SAM: &str = "out.sam";

/// What BWA said of each read of a batch, in the reads' order, read back as it is asked for.
pub struct Answers {
    directory: tempfile::TempDir,
    /// Open from the first line asked for: a tool may hold more batches than it may open files.
    lines: Option<BufReader<std::fs::File>>,
    line: String,
    contigs: Contigs,
    count: usize,
    paired: bool,
    /// The read whose lines come next.
    read: usize,
    /// The first line of a later read, taken to see where the lines of the one before end.
    next: Option<(usize, BamRecord)>,
}

impl Answers {
    /// The next line that is a record's, or `false` past the last.
    fn advance(&mut self) -> Result<bool, String> {
        if self.count == 0 {
            return Ok(false);
        }
        if self.lines.is_none() {
            let sam = std::fs::File::open(self.directory.path().join(SAM));
            self.lines = Some(BufReader::new(sam.map_err(|error| error.to_string())?));
        }
        let lines = self.lines.as_mut().expect("just opened");
        loop {
            self.line.clear();
            let length = lines.read_line(&mut self.line);
            if length.map_err(|error| error.to_string())? == 0 {
                return Ok(false);
            }
            if !self.line.starts_with('@') {
                self.line.truncate(self.line.trim_end_matches('\n').len());
                return Ok(true);
            }
        }
    }

    /// The contigs the reads' primary lines landed on, by where the header has them, in the order
    /// they first come up. Asked before the first read is, and a refusal if a line names another.
    pub fn used_contigs(&mut self) -> Result<Vec<i32>, String> {
        let mut used = Vec::new();
        let mut seen = std::collections::HashSet::new();
        while self.advance()? {
            let mut fields = self.line.split('\t').skip(1);
            let flags: u16 = (fields.next().and_then(|flags| flags.parse().ok()))
                .ok_or("BWA answered with a line of no flags")?;
            let Some(index) = self.contig(fields.next())? else {
                continue;
            };
            if flags & (0x4 | 0x100 | 0x800) == 0 && seen.insert(index) {
                used.push(index);
            }
        }
        self.lines = None;
        Ok(used)
    }

    /// `applyAlignment` looks the contig up by its name, whatever the header holds.
    fn contig(&self, name: Option<&str>) -> Result<Option<i32>, String> {
        match name {
            None | Some("*") => Ok(None),
            Some(name) => self.contigs.get(name).copied().map(Some).ok_or_else(|| {
                format!("Reference index for '{name}' not found in sequence dictionary.")
            }),
        }
    }

    fn parse(&self) -> Result<(usize, BamRecord), String> {
        let mut fields: Vec<&str> = self.line.split('\t').collect();
        self.contig(fields.get(2).copied())?;
        // A read of no bases is answered with nothing between the tabs.
        for field in [9, 10] {
            if let Some(value) = fields.get_mut(field).filter(|value| value.is_empty()) {
                *value = "*";
            }
        }
        let record = htsjdk_bam::text_parse::parse_line(&fields.join("\t"), |name| {
            self.contigs.get(name).copied()
        })
        .map_err(|error| format!("{error:?}"))?;
        Ok((record_index(&record, self.paired)?, record))
    }

    /// The lines of the next read. BWA answers in the order it was asked.
    pub fn next_read(&mut self) -> Result<Vec<BamRecord>, String> {
        let mut lines = Vec::new();
        loop {
            let (index, line) = match self.next.take() {
                Some(next) => next,
                None if self.advance()? => self.parse()?,
                None => break,
            };
            if index >= self.count || index < self.read {
                return Err(format!(
                    "BWA answered for read {index} of {} in the place of {}",
                    self.count, self.read
                ));
            }
            if index > self.read {
                self.next = Some((index, line));
                break;
            }
            lines.push(line);
        }
        self.read += 1;
        Ok(lines)
    }

    /// `PSBwaAligner.apply` on the read the next lines are of: its primary line and nothing else,
    /// with no `AS` or `XS` on one that stayed unmapped.
    pub fn primary(&mut self, read: BamRecord) -> Result<BamRecord, String> {
        let primary = self
            .next_read()?
            .into_iter()
            .find(|line| line.flags & (0x100 | 0x800) == 0);
        Ok(match primary {
            Some(line) => apply_alignment(&read, line, false),
            None => read,
        })
    }

    /// `ReadAligner.apply` on the read the next lines are of: every one of them.
    pub fn every(&mut self, read: &BamRecord) -> Result<Vec<BamRecord>, String> {
        let lines = self.next_read()?.into_iter();
        Ok(lines
            .map(|line| apply_alignment(read, line, true))
            .collect())
    }
}

/// `ReadAligner.apply`'s look at a pair before BWA sees it: the refusal, if the two names differ.
pub fn pair_refusal(first: &BamRecord, second: &BamRecord) -> Option<String> {
    (first.read_name != second.read_name).then(|| {
        format!(
            "Read pair has varying template name: {} .vs {}",
            first.read_name, second.read_name
        )
    })
}

/// `ReadAligner.apply` handed an odd number of reads to pair.
pub const ODD_READS: &str =
    "We're supposed to be aligning paired reads, but there are an odd number of them.";

/// `PSBwaFilter.apply`: the reads no line of which is a good enough match to the host. `keeps` is
/// `HostAlignmentReadFilter.test` over a line's CIGAR and `NM`.
pub fn host_filter(
    reads: Vec<BamRecord>,
    image: &[u8],
    header: &SamHeader,
    min_seed_length: i32,
    keeps: impl Fn(&BamRecord) -> bool,
    threads: usize,
) -> Result<Vec<BamRecord>, String> {
    let options = [
        "-h".to_string(),
        "0,0".to_string(),
        "-k".to_string(),
        min_seed_length.to_string(),
        "-T".to_string(),
        "0".to_string(),
    ];
    let mut batch = Batch::new(false)?;
    for read in &reads {
        batch.push(read)?;
    }
    let mut answers = batch.align(&mut Bwa::new(image, &options, threads, header))?;
    let mut kept = Vec::new();
    for read in reads {
        let lines = answers.next_read()?;
        if lines
            .iter()
            .all(|line| line.cigar.is_empty() || keeps(line))
        {
            kept.push(read);
        }
    }
    Ok(kept)
}

/// Which input read a line answers: the names handed to BWA are positions. A pair's name is its
/// first read's, and the flag says which.
fn record_index(record: &BamRecord, paired: bool) -> Result<usize, String> {
    let position: usize = record.read_name.parse().map_err(|_| {
        format!(
            "BWA answered for a read it was not asked about: {}",
            record.read_name
        )
    })?;
    Ok(if paired && record.flags & 0x80 != 0 {
        position + 1
    } else {
        position
    })
}

/// `applyAlignment` over one line: the bases and qualities are the input's, turned round for a
/// reverse strand and cut to what a supplementary line's hard clips leave.
fn apply_alignment(read: &BamRecord, alignment: BamRecord, generic: bool) -> BamRecord {
    const REVERSE: u16 = 0x10;
    const SECONDARY: u16 = 0x100;
    let mut bases = read.read_bases.clone();
    let mut qualities = read.base_qualities.clone();
    if alignment.flags & REVERSE != 0 && alignment.flags & SECONDARY == 0 {
        bases.reverse();
        for base in &mut bases {
            *base = match *base {
                b'A' | b'a' => b'T',
                b'C' | b'c' => b'G',
                b'G' | b'g' => b'C',
                b'T' | b't' => b'A',
                other => other,
            };
        }
        qualities.reverse();
    }
    let (start, length) = (
        leading_hard_clip(&alignment.cigar),
        alignment.read_bases.len(),
    );
    if alignment.read_bases.len() != bases.len() {
        bases = bases[start..start + length].to_vec();
        if !qualities.is_empty() {
            qualities = qualities[start..start + length].to_vec();
        }
    }
    // `createSATags` builds the list BWA wrote, and the record takes it last.
    let mut tags = Tags::new();
    if alignment.cigar.is_empty() {
        if generic {
            tags.insert(Tag::new(b"AS"), TagValue::Int(0));
            tags.insert(Tag::new(b"XS"), TagValue::Int(0));
        }
    } else {
        for name in [b"NM", b"AS", b"XS", b"MD", b"XA"] {
            if let Some(value) = alignment.tags.get(Tag::new(name)) {
                tags.insert(Tag::new(name), value.clone());
            }
        }
    }
    if let Some(group) = read.tags.get(Tag::new(b"RG")) {
        tags.insert(Tag::new(b"RG"), group.clone());
    }
    // `BwaMemAlignmentUtils.makeSAMRecords` writes it, which the PathSeq aligner does not go through.
    if generic {
        if let Some(value) = alignment.tags.get(Tag::new(b"SA")) {
            tags.insert(Tag::new(b"SA"), value.clone());
        }
    }
    BamRecord {
        read_name: read.read_name.clone(),
        read_bases: bases,
        base_qualities: qualities,
        tags,
        ..alignment
    }
}

fn leading_hard_clip(cigar: &Cigar) -> usize {
    match cigar.elements.first() {
        Some(element) if element.op.to_char() == b'H' => element.length as usize,
        _ => 0,
    }
}

/// What `BwaMemAlignment` says of one line of a contig, with the JNI's fields as `alignSeqs` fills
/// them in. `ref_id` is -1 on the one line of a contig that did not align.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ContigAlignment {
    pub ref_id: i32,
    pub start: i64,
    pub reverse: bool,
    pub supplementary: bool,
    pub mapq: u32,
    pub cigar: String,
    pub mismatches: i32,
    pub score: i32,
    pub suboptimal: i32,
    pub md: String,
    pub xa: Option<String>,
}

/// `BwaMemAligner` after `setIntraCtgOptions` and `setZDropOption`, for `FindBreakpointEvidenceSpark`.
///
/// `setIntraCtgOptions` writes its fields into the C struct through a `ByteBuffer`, and libbwa fills
/// its scoring matrix only once, when the options are initialized. So a mismatch still costs what
/// the matrix says, 4, while `b` is 9 for what reads it directly, the MAPQ's identity and the
/// near-tie window. `bwa mem -B 9` refills the matrix and could not give this, which is why this is
/// the library and not the command.
pub struct ContigAligner {
    fm: bwa_index::FmIndex,
    bns: bwa_index::BntSeq,
    options: bwa_mem4_core::MemOpt,
    _directory: tempfile::TempDir,
}

impl ContigAligner {
    pub fn from_image(image: &[u8], z_dropoff: i32) -> Result<ContigAligner, String> {
        let directory = tempfile::tempdir().map_err(|error| error.to_string())?;
        let fasta = directory.path().join("reference.fa");
        std::fs::write(&fasta, fasta_from_image(image)?).map_err(|error| error.to_string())?;
        let index = IndexCommand::try_parse_from(["index", &*fasta.to_string_lossy()])
            .map_err(|error| error.to_string())?;
        bwa_mem4::cmd_index::run(index.args).map_err(|error| error.to_string())?;
        let fm = bwa_index::FmIndex::load(&fasta).map_err(|error| error.to_string())?;
        let bns = bwa_index::BntSeq::load(&fasta).map_err(|error| error.to_string())?;
        let options = bwa_mem4_core::MemOpt {
            o_del: 16,
            o_ins: 16,
            b: 9,
            pen_clip5: 5,
            pen_clip3: 5,
            zdrop: z_dropoff,
            ..bwa_mem4_core::MemOpt::default()
        };
        Ok(ContigAligner {
            fm,
            bns,
            options,
            _directory: directory,
        })
    }

    /// `alignSeqs` of one assembly's contigs. A contig's number in the call breaks a score tie in
    /// `mem_mark_primary_se`, so the call has to be one assembly's, as it is in the reference.
    pub fn align(&self, contigs: &[Vec<u8>]) -> Vec<Vec<ContigAlignment>> {
        let (fm, bns, options) = (&self.fm, &self.bns, &self.options);
        contigs
            .iter()
            .enumerate()
            .map(|(id, contig)| {
                let codes: Vec<u8> = contig
                    .iter()
                    .map(|&base| bwa_mem4_core::dna::nt4(base))
                    .collect();
                let length = codes.len() as i32;
                let found = bwa_mem4_mem::align_read(fm, bns, options, &codes);
                let mut regions = bwa_mem4_mem::mem_sort_dedup_patch(fm, options, &codes, found);
                bwa_mem4_mem::stamp_is_alt(bns, &mut regions);
                bwa_mem4_mem::mem_mark_primary_se(options, &mut regions, id as u64);
                let alternates =
                    bwa_mem4_mem::alt::mem_gen_alt(fm, bns, options, &regions, length, &codes);
                let mut lines: Vec<ContigAlignment> = Vec::new();
                for (region, xa) in regions.iter().zip(alternates) {
                    if region.score < options.t || region.secondary >= 0 {
                        continue;
                    }
                    let aln = bwa_mem4_mem::reg2aln(fm, bns, options, length, &codes, region);
                    let mut mapq = bwa_mem4_mem::mem_approx_mapq_se(options, region);
                    if let Some(first) = lines.first() {
                        if !region.is_alt && mapq > first.mapq {
                            mapq = first.mapq;
                        }
                    }
                    lines.push(ContigAlignment {
                        ref_id: aln.rid,
                        start: aln.pos,
                        reverse: aln.is_rev,
                        supplementary: !lines.is_empty(),
                        mapq,
                        cigar: bwa_mem4_mem::cigar_string(&aln.cigar),
                        mismatches: aln.nm,
                        score: aln.score,
                        suboptimal: aln.sub,
                        md: aln.md,
                        xa,
                    });
                }
                if lines.is_empty() {
                    lines.push(ContigAlignment {
                        ref_id: -1,
                        start: -1,
                        reverse: false,
                        supplementary: false,
                        mapq: 0,
                        cigar: String::new(),
                        mismatches: 0,
                        score: 0,
                        suboptimal: 0,
                        md: String::new(),
                        xa: None,
                    });
                }
                lines
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two batches through one index: a read of no bases first, among and after the others, one that
    /// aligns nowhere, and a contig the header does not name.
    #[test]
    fn the_answers_come_back_in_the_order_of_the_reads() {
        let mut state = 7u32;
        let mut random = |length: usize| -> Vec<u8> {
            (0..length)
                .map(|_| {
                    state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
                    b"ACGT"[(state >> 16) as usize & 3]
                })
                .collect()
        };
        let contigs = [random(2_000), random(2_000)];
        let elsewhere = random(100);
        let mut fasta = Vec::new();
        for (name, bases) in ["one", "two"].iter().zip(&contigs) {
            fasta.extend_from_slice(format!(">{name}\n").as_bytes());
            fasta.extend_from_slice(bases);
            fasta.push(b'\n');
        }
        let image = crate::bwa_index_image::build_image(&fasta).expect("an image");
        let named = |names: &[&str]| SamHeader {
            sequences: (names.iter())
                .map(|name| htsjdk_bam::header::SequenceRecord::new(*name, 2_000))
                .collect(),
            ..SamHeader::default()
        };
        let read = |bases: &[u8]| BamRecord {
            read_bases: bases.to_vec(),
            base_qualities: vec![30; bases.len()],
            ..BamRecord::default()
        };
        let reads = [
            read(b""),
            read(&contigs[1][500..600]),
            read(b""),
            read(&elsewhere),
            read(&contigs[0][100..200]),
            read(b""),
        ];
        // The header has the contigs the other way round.
        let header = named(&["two", "one"]);
        let mut bwa = Bwa::new(&image, &[], 2, &header);
        for paired in [false, true] {
            let mut batch = Batch::new(paired).unwrap();
            reads.iter().for_each(|read| batch.push(read).unwrap());
            assert_eq!(batch.count(), 6);
            let mut answers = batch.align(&mut bwa).unwrap();
            assert_eq!(answers.used_contigs().unwrap(), [0, 1]);
            let places: Vec<(i32, i32)> = (reads.iter())
                .map(|read| answers.primary(read.clone()).unwrap())
                .map(|read| match read.flags & 0x4 {
                    0 => (read.reference_index, read.alignment_start),
                    _ => (-1, 0),
                })
                .collect();
            let none = (-1, 0);
            assert_eq!(places, [none, (0, 501), none, none, (1, 101), none]);
        }
        let empty = Batch::new(false).unwrap().align(&mut bwa).unwrap();
        assert_eq!(empty.count, 0);
        let mut batch = Batch::new(false).unwrap();
        batch.push(&reads[1]).unwrap();
        let mut answers = batch
            .align(&mut Bwa::new(&image, &[], 1, &named(&["one"])))
            .unwrap();
        assert!(answers.used_contigs().unwrap_err().contains("'two'"));
    }
}
