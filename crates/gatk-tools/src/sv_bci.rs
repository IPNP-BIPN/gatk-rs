//! Reading `BlockCompressedIntervalStream` (`.bci`) files of one-sample SV evidence, as GATK 4.7.0.0
//! does (`org.broadinstitute.hellbender.utils.io.BlockCompressedIntervalStream.Reader` and the
//! `*BCICodec`s).
//!
//! A `.bci` is BGZF whose payload is a `DataOutputStream`: the header (class name, version, sample
//! names, dictionary, strings as `writeUTF`), then the records, then a block index. The last block
//! is an empty gzip block carrying, at byte 22, the virtual file pointer of the index: the records
//! are what lies between the header and that pointer.
//!
//! Each record names its sample and contigs by their index in the header's lists, and a depth record
//! holds one count per sample.

use crate::print_read_counts::DepthEvidence;
use crate::sv_evidence_text::{Evidence, Kind};

/// `BlockCompressedIntervalStream.FILE_POINTER_OFFSET`.
const FILE_POINTER_OFFSET: usize = 22;

/// What a `.bci` holds.
#[derive(Debug, Clone, PartialEq)]
pub struct Bci<R = Evidence> {
    pub class_name: String,
    pub version: String,
    pub samples: Vec<String>,
    /// The header's dictionary, `(name, length)` in order.
    pub dictionary: Vec<(String, i32)>,
    pub records: Vec<R>,
}

/// A big-endian `DataInputStream` over a slice.
struct Data<'a> {
    bytes: &'a [u8],
    at: usize,
}

impl Data<'_> {
    fn take(&mut self, n: usize) -> Result<&[u8], String> {
        let slice = self
            .bytes
            .get(self.at..self.at + n)
            .ok_or_else(|| "java.io.EOFException".to_string())?;
        self.at += n;
        Ok(slice)
    }
    fn int(&mut self) -> Result<i32, String> {
        Ok(i32::from_be_bytes(
            self.take(4)?.try_into().expect("four bytes"),
        ))
    }
    fn double(&mut self) -> Result<f64, String> {
        Ok(f64::from_be_bytes(
            self.take(8)?.try_into().expect("eight bytes"),
        ))
    }
    fn boolean(&mut self) -> Result<bool, String> {
        Ok(self.take(1)?[0] != 0)
    }
    /// `readUTF`: a two-byte length, then modified UTF-8.
    // shortcut: decoded as UTF-8, which differs from modified UTF-8 only for NUL and characters
    // outside the BMP; upgrade if a sample name carries either.
    fn utf(&mut self) -> Result<String, String> {
        let length = u16::from_be_bytes(self.take(2)?.try_into().expect("two bytes")) as usize;
        Ok(String::from_utf8_lossy(self.take(length)?).into_owned())
    }
}

/// Each block's compressed address and where its data starts once inflated.
type BlockStarts = Vec<(u64, usize)>;

/// The BGZF blocks inflated, with each block's compressed address and uncompressed start.
fn inflate(bytes: &[u8]) -> Result<(Vec<u8>, BlockStarts), String> {
    let mut data = Vec::new();
    let mut starts = Vec::new();
    let mut at = 0usize;
    while at < bytes.len() {
        let size = bytes
            .get(at + 16..at + 18)
            .map(|b| u16::from_le_bytes([b[0], b[1]]) as usize + 1)
            .ok_or_else(|| "a truncated BGZF block".to_string())?;
        let block = bytes
            .get(at..at + size)
            .ok_or_else(|| "a truncated BGZF block".to_string())?;
        starts.push((at as u64, data.len()));
        // The terminator carries the index pointer in its extra field and no data.
        if at + size < bytes.len() {
            data.extend(
                gatk_engine::bgzf::decompress_all(block).map_err(|error| error.to_string())?,
            );
        }
        at += size;
    }
    Ok((data, starts))
}

/// Why a `.bci` could not be read.
#[derive(Debug, Clone, PartialEq)]
pub enum BciError {
    /// The codec's `UserException`: a header version other than 1.0.
    WrongVersion(String),
    /// Anything else, which the port does not word as GATK does.
    Malformed(String),
}

/// An index into the header's samples or contigs, as the name it stands for.
type Name<'a> = &'a dyn Fn(i32) -> Result<String, String>;

/// Reads a `.bci` of `kind`.
pub fn read(bytes: &[u8], kind: Kind) -> Result<Bci, BciError> {
    read_any(bytes, |input, sample, contig| {
        Ok(match kind {
            Kind::Baf => {
                let sample = sample(input.int()?)?;
                Evidence::Baf {
                    contig: contig(input.int()?)?,
                    position: input.int()?,
                    value: input.double()?,
                    sample,
                }
            }
            Kind::Split => {
                let sample = sample(input.int()?)?;
                Evidence::Split {
                    contig: contig(input.int()?)?,
                    position: input.int()?,
                    count: input.int()?,
                    right: input.boolean()?,
                    sample,
                }
            }
            Kind::Pair => {
                let sample = sample(input.int()?)?;
                Evidence::Pair {
                    contig: contig(input.int()?)?,
                    start: input.int()?,
                    start_strand: input.boolean()?,
                    end_contig: contig(input.int()?)?,
                    end: input.int()?,
                    end_strand: input.boolean()?,
                    sample,
                }
            }
        })
    })
    .map_err(BciError::Malformed)?
}

/// Reads a `.rd.bci`, whose records name no sample: they hold one count for each.
pub fn read_depth(bytes: &[u8]) -> Result<Bci<DepthEvidence>, BciError> {
    read_any(bytes, |input, _, contig| {
        Ok(DepthEvidence {
            contig: contig(input.int()?)?,
            start: input.int()?,
            end: input.int()?,
            counts: (0..input.int()?)
                .map(|_| input.int())
                .collect::<Result<_, _>>()?,
        })
    })
    .map_err(BciError::Malformed)?
}

fn read_any<R>(
    bytes: &[u8],
    record: impl Fn(&mut Data, Name, Name) -> Result<R, String>,
) -> Result<Result<Bci<R>, BciError>, String> {
    let tail = bytes
        .len()
        .checked_sub(40)
        .map(|start| &bytes[start..])
        .ok_or_else(|| "unable to read final bgzip block".to_string())?;
    let pointer = u64::from_le_bytes(
        tail[FILE_POINTER_OFFSET..FILE_POINTER_OFFSET + 8]
            .try_into()
            .expect("eight bytes"),
    );
    let (data, starts) = inflate(bytes)?;
    let index_at = starts
        .iter()
        .find(|(address, _)| *address == pointer >> 16)
        .map(|(_, start)| start + (pointer & 0xffff) as usize)
        .ok_or_else(|| "the index pointer names no block".to_string())?;

    let mut input = Data {
        bytes: &data[..index_at],
        at: 0,
    };
    let class_name = input.utf()?;
    let version = input.utf()?;
    let samples = (0..input.int()?)
        .map(|_| input.utf())
        .collect::<Result<Vec<_>, _>>()?;
    let mut dictionary = Vec::new();
    for _ in 0..input.int()? {
        let length = input.int()?;
        dictionary.push((input.utf()?, length));
    }
    if version != "1.0" {
        // Every codec's message says `baf.bci`, whatever it reads: broadinstitute/gatk#9644.
        return Ok(Err(BciError::WrongVersion(format!(
            "baf.bci file has wrong version: expected 1.0 but found {version}"
        ))));
    }
    let sample = |index: i32| {
        samples
            .get(index as usize)
            .cloned()
            .ok_or_else(|| format!("java.lang.IndexOutOfBoundsException: {index}"))
    };
    let contig = |index: i32| {
        dictionary
            .get(index as usize)
            .map(|(name, _)| name.clone())
            .ok_or_else(|| "java.lang.NullPointerException".to_string())
    };
    let mut records = Vec::new();
    while input.at < input.bytes.len() {
        records.push(record(&mut input, &sample, &contig)?);
    }
    Ok(Ok(Bci {
        class_name,
        version,
        samples,
        dictionary,
        records,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn utf(out: &mut Vec<u8>, text: &str) {
        out.extend((text.len() as u16).to_be_bytes());
        out.extend(text.as_bytes());
    }

    /// One payload in its own BGZF block, without the writer's terminator.
    fn block(payload: &[u8]) -> Vec<u8> {
        let mut writer = gatk_engine::bgzf::writer(Vec::new(), 5);
        writer.write_all(payload).expect("written");
        let mut bytes = writer.finish().expect("finished");
        bytes.truncate(bytes.len() - gatk_engine::bgzf::EOF_BLOCK.len());
        bytes
    }

    /// A header and its records as a whole file.
    fn file(payload: &[u8]) -> Vec<u8> {
        let data = block(payload);
        // The index, which the records must stop before: an empty one.
        let index = block(&0i32.to_be_bytes());
        // The terminator: an empty block of 40 bytes, the index's virtual pointer at byte 22.
        let mut terminator = vec![0u8; 40];
        terminator[16] = 39;
        let pointer = (data.len() as u64) << 16;
        terminator[22..30].copy_from_slice(&pointer.to_le_bytes());
        [data, index, terminator].concat()
    }

    #[test]
    fn a_baf_bci_reads_its_header_and_records_up_to_the_index() {
        let mut payload = Vec::new();
        utf(&mut payload, "BafEvidence");
        utf(&mut payload, "1.0");
        payload.extend(2i32.to_be_bytes());
        utf(&mut payload, "s1");
        utf(&mut payload, "s2");
        payload.extend(1i32.to_be_bytes());
        payload.extend(1000i32.to_be_bytes());
        utf(&mut payload, "chr1");
        for (sample, position, value) in [(1i32, 5i32, 0.25f64), (0, 9, 0.5)] {
            payload.extend(sample.to_be_bytes());
            payload.extend(0i32.to_be_bytes());
            payload.extend(position.to_be_bytes());
            payload.extend(value.to_be_bytes());
        }
        let bci = read(&file(&payload), Kind::Baf).expect("a .bci");
        assert_eq!(bci.samples, vec!["s1".to_string(), "s2".to_string()]);
        assert_eq!(bci.dictionary, vec![("chr1".to_string(), 1000)]);
        assert_eq!(
            bci.records,
            vec![
                Evidence::Baf {
                    contig: "chr1".to_string(),
                    position: 5,
                    value: 0.25,
                    sample: "s2".to_string()
                },
                Evidence::Baf {
                    contig: "chr1".to_string(),
                    position: 9,
                    value: 0.5,
                    sample: "s1".to_string()
                },
            ]
        );
    }

    #[test]
    fn a_depth_bci_holds_a_count_for_each_sample() {
        let mut payload = Vec::new();
        utf(&mut payload, "DepthEvidence");
        utf(&mut payload, "1.0");
        payload.extend(2i32.to_be_bytes());
        utf(&mut payload, "s1");
        utf(&mut payload, "s2");
        payload.extend(1i32.to_be_bytes());
        payload.extend(1000i32.to_be_bytes());
        utf(&mut payload, "chr1");
        // Contig, one-based start, end, the number of counts, the counts.
        for number in [0i32, 101, 200, 2, 7, 9] {
            payload.extend(number.to_be_bytes());
        }
        let bci = read_depth(&file(&payload)).expect("a .bci");
        assert_eq!(bci.samples, ["s1", "s2"]);
        assert_eq!(
            bci.records,
            [DepthEvidence {
                contig: "chr1".to_string(),
                start: 101,
                end: 200,
                counts: vec![7, 9],
            }]
        );
    }
}
