//! `org.broadinstitute.hellbender.utils.reference.TwoBitReference` (GATK 4.7.0.0): a UCSC `.2bit`
//! reference queried by interval, upper-cased, as `ReferenceTwoBitSparkSource` hands it to a tool.
//!
//! The packed bases stay in the file, where GATK holds the whole of it in memory.

use std::fs::File;
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::path::Path;

const SIGNATURE: u32 = 0x1A41_2743;

struct Sequence {
    name: String,
    size: u32,
    /// The runs of `N`, zero-based and half-open.
    n_blocks: Vec<(u32, u32)>,
    /// Where the packed bases start in the file.
    bases: u64,
}

pub struct TwoBitReference {
    file: File,
    sequences: Vec<Sequence>,
}

impl TwoBitReference {
    pub fn open(path: &Path) -> Result<TwoBitReference, String> {
        let io = |error: std::io::Error| format!("{}: {error}", path.display());
        let malformed = |reason: String| format!("File {} is malformed: {reason}", path.display());
        let mut input = BufReader::new(File::open(path).map_err(io)?);
        let mut word = [0u8; 4];
        input.read_exact(&mut word).map_err(io)?;
        let big_endian = match (u32::from_le_bytes(word), u32::from_be_bytes(word)) {
            (SIGNATURE, _) => false,
            (_, SIGNATURE) => true,
            _ => {
                return Err(malformed(format!(
                    "File does not start with the required 2bit signature value {SIGNATURE}"
                )))
            }
        };
        let number = |input: &mut BufReader<File>| {
            let mut word = [0u8; 4];
            input.read_exact(&mut word).map_err(io)?;
            Ok::<u32, String>(if big_endian {
                u32::from_be_bytes(word)
            } else {
                u32::from_le_bytes(word)
            })
        };
        let version = number(&mut input)?;
        if version != 0 {
            return Err(format!(
                "{}: File is version {version}, but we only support version 0",
                path.display()
            ));
        }
        let count = number(&mut input)?;
        number(&mut input)?; // reserved
        let mut index = Vec::new();
        for _ in 0..count {
            let mut length = [0u8; 1];
            input.read_exact(&mut length).map_err(io)?;
            let mut name = vec![0u8; usize::from(length[0])];
            input.read_exact(&mut name).map_err(io)?;
            index.push((
                String::from_utf8_lossy(&name).into_owned(),
                number(&mut input)?,
            ));
        }
        let mut sequences = Vec::with_capacity(index.len());
        for (name, offset) in index {
            input.seek(SeekFrom::Start(u64::from(offset))).map_err(io)?;
            let size = number(&mut input)?;
            let mut blocks = || {
                let count = number(&mut input)?;
                let mut column = || {
                    (0..count)
                        .map(|_| number(&mut input))
                        .collect::<Result<Vec<u32>, String>>()
                };
                let (starts, sizes) = (column()?, column()?);
                Ok::<Vec<(u32, u32)>, String>(
                    starts
                        .into_iter()
                        .zip(sizes)
                        .map(|(start, size)| (start, start.saturating_add(size)))
                        .collect(),
                )
            };
            let n_blocks = blocks()?;
            blocks()?; // the soft-masked runs, which come back upper-cased
            number(&mut input)?; // reserved
            let bases = input.stream_position().map_err(io)?;
            sequences.push(Sequence {
                name,
                size,
                n_blocks,
                bases,
            });
        }
        Ok(TwoBitReference {
            file: input.into_inner(),
            sequences,
        })
    }

    /// `ReferenceTwoBitSparkSource.getReferenceBases`: the bases of `[start, end]`, 1-based and
    /// inclusive, cropped at the contig's end.
    pub fn query(&mut self, contig: &str, start: i32, end: i32) -> Result<Vec<u8>, String> {
        let sequence = self
            .sequences
            .iter()
            .find(|sequence| sequence.name == contig)
            .ok_or_else(|| format!("Contig {contig} not found in reference dictionary"))?;
        let stop = u32::try_from(end).unwrap_or(0).min(sequence.size);
        if start < 1 || start as u32 > stop {
            return Err(format!(
                "Invalid interval. Contig:{contig} start:{start} end:{stop}"
            ));
        }
        let first = start as u32 - 1;
        let mut packed = vec![0u8; ((stop - 1) / 4 - first / 4 + 1) as usize];
        self.file
            .seek(SeekFrom::Start(sequence.bases + u64::from(first / 4)))
            .and_then(|_| self.file.read_exact(&mut packed))
            .map_err(|error| error.to_string())?;
        let mut bases: Vec<u8> = (first..stop)
            .map(|at| {
                let byte = packed[(at / 4 - first / 4) as usize];
                b"TCAG"[usize::from((byte >> (6 - 2 * (at % 4))) & 3)]
            })
            .collect();
        for &(from, to) in &sequence.n_blocks {
            if from < stop && to > first {
                bases[(from.max(first) - first) as usize..(to.min(stop) - first) as usize]
                    .fill(b'N');
            }
        }
        Ok(bases)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_two_bit_file_reads_in_either_byte_order() {
        // One contig `c` of nine bases, TCAGNNGAC, its last three soft-masked.
        for bytes in [u32::to_le_bytes, u32::to_be_bytes] {
            let mut file: Vec<u8> = [SIGNATURE, 0, 1, 0]
                .iter()
                .flat_map(|n| bytes(*n))
                .collect();
            file.extend([1, b'c']);
            file.extend(bytes(22));
            file.extend([9, 1, 4, 2, 1, 6, 3, 0].iter().flat_map(|n| bytes(*n)));
            file.extend([0b0001_1011, 0b0000_1110, 0b0100_0000]);
            let path = std::env::temp_dir().join(format!("gatk-{}.2bit", std::process::id()));
            std::fs::write(&path, &file).unwrap();
            let mut reference = TwoBitReference::open(&path).unwrap();
            assert_eq!(reference.query("c", 1, 9).unwrap(), b"TCAGNNGAC");
            assert_eq!(reference.query("c", 4, 7).unwrap(), b"GNNG");
            assert_eq!(
                reference.query("c", 9, 40).unwrap(),
                b"C",
                "cropped at the end"
            );
            assert!(reference.query("c", 10, 12).is_err());
            assert!(reference.query("d", 1, 1).is_err());
            std::fs::remove_file(&path).unwrap();
        }
    }
}
