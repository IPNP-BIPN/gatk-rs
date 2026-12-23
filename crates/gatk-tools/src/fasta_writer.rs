//! `FastaReferenceWriter` with its FASTA written as it is made.
//!
//! htsjdk-rs's writer ([`htsjdk_bam::fasta_writer`]) hands its FASTA back whole at the close, so a
//! tool that rewrites a genome held the genome. This one passes the bases on and keeps the index and
//! the dictionary alone.

use std::io::Write;

use htsjdk_bam::fasta_writer::{is_iupac, FastaOutputs, FastaReferenceWriter, FastaWriterError};
use md5::{Digest, Md5};

use crate::fasta_reference_maker::MakerError;

pub struct FastaWriter<W> {
    out: W,
    /// The bytes given to `out`.
    written: u64,
    bases_per_line: usize,
    /// htsjdk-rs's writer, given one base a sequence: every refusal but that of a base is its own.
    checks: FastaReferenceWriter,
    open: Option<Sequence>,
    index: String,
    dictionary: String,
}

struct Sequence {
    name: String,
    /// Where its first base is in the FASTA.
    offset: u64,
    bases: u64,
    digest: Md5,
    /// The first base it may not hold, refused once the sequence is whole: the tools collect a
    /// sequence before they write it.
    refused: Option<u8>,
}

impl<W: Write> FastaWriter<W> {
    pub fn new(out: W, bases_per_line: usize) -> Result<Self, MakerError> {
        Ok(FastaWriter {
            out,
            written: 0,
            bases_per_line,
            checks: FastaReferenceWriter::new(bases_per_line, false).map_err(MakerError::Writer)?,
            open: None,
            index: String::new(),
            dictionary: "@HD\tVN:1.6\n".to_string(),
        })
    }

    fn put(&mut self, bytes: &[u8]) -> Result<(), MakerError> {
        self.written += bytes.len() as u64;
        self.out
            .write_all(bytes)
            .map_err(|error| MakerError::Output(error.to_string()))
    }

    /// `startSequence(name, description, basesPerLine)`.
    pub fn start(&mut self, name: &str, description: &str) -> Result<(), MakerError> {
        self.end_sequence()?;
        self.checks
            .start_sequence_with(name, description, self.bases_per_line)
            .map_err(MakerError::Writer)?;
        let separator = if description.is_empty() { "" } else { " " };
        self.put(format!(">{name}{separator}{description}\n").as_bytes())?;
        self.open = Some(Sequence {
            name: name.to_string(),
            offset: self.written,
            bases: 0,
            digest: Md5::new(),
            refused: None,
        });
        Ok(())
    }

    /// `appendBases(bases)`, to the sequence last started.
    pub fn append(&mut self, bases: &[u8]) -> Result<(), MakerError> {
        let sequence = self.open.as_mut().expect("a sequence is started");
        if sequence.refused.is_none() {
            sequence.refused = bases.iter().copied().find(|base| !is_iupac(*base));
        }
        sequence.digest.update(bases.to_ascii_uppercase());
        let mut column = (sequence.bases % self.bases_per_line as u64) as usize;
        let mut line_is_full = sequence.bases > 0 && column == 0;
        sequence.bases += bases.len() as u64;
        let mut rest = bases;
        while !rest.is_empty() {
            if line_is_full {
                self.put(b"\n")?;
            }
            let (line, after) = rest.split_at(rest.len().min(self.bases_per_line - column));
            self.put(line)?;
            rest = after;
            column = 0;
            line_is_full = true;
        }
        Ok(())
    }

    /// `closeSequence`.
    fn end_sequence(&mut self) -> Result<(), MakerError> {
        let Some(sequence) = self.open.take() else {
            return Ok(());
        };
        if let Some(base) = sequence.refused {
            return Err(MakerError::Writer(FastaWriterError::InvalidBase(base)));
        }
        if sequence.bases > 0 {
            self.checks.append_bases(b"N").map_err(MakerError::Writer)?;
        }
        self.put(b"\n")?;
        let (name, bases) = (&sequence.name, sequence.bases);
        let (offset, width) = (sequence.offset, self.bases_per_line);
        self.index.push_str(&format!(
            "{name}\t{bases}\t{offset}\t{width}\t{}\n",
            width + 1
        ));
        self.dictionary
            .push_str(&format!("@SQ\tSN:{name}\tLN:{bases}\tM5:"));
        for byte in sequence.digest.finalize() {
            self.dictionary.push_str(&format!("{byte:02x}"));
        }
        self.dictionary.push('\n');
        Ok(())
    }

    /// `close`: the index and the dictionary, `fasta` being what `out` was given.
    pub fn close(mut self) -> Result<FastaOutputs, MakerError> {
        self.end_sequence()?;
        self.checks.close().map_err(MakerError::Writer)?;
        self.out
            .flush()
            .map_err(|error| MakerError::Output(error.to_string()))?;
        Ok(FastaOutputs {
            fasta: Vec::new(),
            index: self.index,
            dictionary: self.dictionary,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Sequences given in pieces of any size come out as htsjdk-rs's writer has them.
    #[test]
    fn it_writes_what_the_whole_writer_does() {
        let bases: Vec<u8> = (0..61).map(|i| b"ACGTNacgtn"[i * 7 % 10]).collect();
        for width in [1, 5, 60, 61, 100] {
            for piece in [1, 4, 5, 61] {
                let mut whole = FastaReferenceWriter::new(width, true).unwrap();
                let mut fasta = Vec::new();
                let mut writer = FastaWriter::new(&mut fasta, width).unwrap();
                for (name, description, bases) in [
                    ("1", "chr1:1-61", &bases[..]),
                    ("2", "", &bases[..60]),
                    ("3", "x", &bases[..1]),
                ] {
                    whole.start_sequence_with(name, description, width).unwrap();
                    whole.append_bases(bases).unwrap();
                    writer.start(name, description).unwrap();
                    for piece in bases.chunks(piece) {
                        writer.append(piece).unwrap();
                    }
                }
                let mut outputs = writer.close().unwrap();
                outputs.fasta = fasta;
                assert_eq!(outputs, whole.close().unwrap(), "{width} {piece}");
            }
        }
    }

    #[test]
    fn it_refuses_what_the_whole_writer_does() {
        let refused = |sequences: &[(&str, &[u8])]| {
            let mut writer = FastaWriter::new(Vec::new(), 10).unwrap();
            let written = sequences.iter().try_for_each(|(name, bases)| {
                writer.start(name, "")?;
                writer.append(bases)
            });
            match written.and_then(|()| writer.close().map(drop)) {
                Err(MakerError::Writer(error)) => error,
                other => panic!("{other:?}"),
            }
        };
        assert_eq!(refused(&[]), FastaWriterError::NoSequences);
        assert_eq!(refused(&[("1", b"")]), FastaWriterError::NoBaseAdded);
        assert_eq!(
            refused(&[("1", b"A "), ("2", b"A")]),
            FastaWriterError::InvalidBase(b' ')
        );
        assert_eq!(
            refused(&[("1", b"A"), ("1", b"A")]),
            FastaWriterError::DuplicateName("1".to_string())
        );
    }
}
