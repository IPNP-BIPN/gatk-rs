//! A reference block read from its line of a GVCF as the values it holds, without its record.
//!
//! `ReblockGVCF.apply` is handed a `VariantContext` for every line, and nearly every line of a GVCF
//! that HaplotypeCaller wrote is a block like this one: 98 in 100 of the first eight megabases of
//! NA12878's chr20, which have a million lines.
//!
//! ```text
//! chr20  60001  .  T  <NON_REF>  .  .  END=60008  GT:DP:GQ:MIN_DP:PL  0/0:9:27:8:0,27,360
//! ```
//!
//! What the walker, the buffer and the combiner ask of its record is little: the contig, the start,
//! the end, the first base, and of its genotype the GQ, the DP and the PLs. The record around them
//! is two alleles, a map, a list, a genotype and their strings, made for each line and dropped a
//! few lines later, and making them took more than half of the tool's time.
//!
//! So such a line is read into a [`RefBlock`], and what goes through the tool is a [`GvcfLine`]: a
//! block's values, or a record.
//!
//! # Which lines
//!
//! Nothing may be lost by not decoding a line: neither a value that is used later nor a refusal.
//! [`RefBlock::of_line`] therefore knows one shape, column by column, and answers `None` for every
//! other line, which is then decoded as it always was. In that shape the ID, QUAL and FILTER are
//! missing, the INFO is an `END` and nothing else, the FORMAT is the one HaplotypeCaller writes, and
//! each number is written as Java prints it. An allele in lower case, a `PASS`, a phased genotype, a
//! missing DP or a second sample are all "another line".
//!
//! `MIN_DP` is checked and not kept: `HomRefBlock` takes a block's `MIN_DP` from the `DP`s of the
//! records merged into it, and never looks at theirs.
//!
//! # Reading this file without reading Rust
//!
//! - `Arc<str>` is a string shared by all who hold it, freed with the last of them: Java's
//!   `String` reference. The blocks of a contig share one name.
//! - `enum GvcfLine { Block(..), Record(..) }` is one of the two, and `match` asks which: Java's
//!   sealed interface with two records.
//! - `text.strip_prefix(x)?` is what follows `x`, or it leaves the function with `None` when `text`
//!   does not start with it. A line is read by taking one piece after the other off its front.

use std::sync::Arc;

use htsjdk_vcf::allele::Allele;
use htsjdk_vcf::variant::{Value, VariantContext};

use crate::genotyping_engine::EngineError;
use crate::multi_variant::Located;

use super::{
    is_hom_ref_reblocking, is_non_ref, move_start, put_attribute, BlockCombiner, HomRefBlock,
    Ready, ReferenceBase,
};

/// A reference block of a diploid sample with the values HaplotypeCaller writes of one, and nothing
/// more to it.
#[derive(Debug, Clone)]
pub struct RefBlock {
    pub(super) contig: Arc<str>,
    start: i64,
    /// `END`, which a trim may move.
    stop: i64,
    /// The reference base at its start.
    base: u8,
    dp: i32,
    pub gq: i32,
    /// Of `0/0`, `0/<NON_REF>` and `<NON_REF>/<NON_REF>`. The first is 0.
    pl: [i32; 3],
}

/// The value of `text` when it is an `int` from 0 written as Java prints it: digits alone, the
/// first of them not a 0 unless it is the only one.
///
/// `Integer.valueOf` also reads `+7` and `007`, which would be written back as `7`. Whoever keeps
/// the text of a line instead of its values has to know that the two are the same.
pub fn number(text: &str) -> Option<i32> {
    let (value, rest) = leading_number(text)?;
    rest.is_empty().then_some(value)
}

/// The [`number`] that `text` starts with, and what follows its digits.
fn leading_number(text: &str) -> Option<(i32, &str)> {
    let (mut value, mut digits) = (0i32, 0);
    for byte in text.bytes().take_while(u8::is_ascii_digit) {
        value = value.checked_mul(10)?.checked_add((byte - b'0').into())?;
        digits += 1;
    }
    let printed = digits == 1 || digits > 1 && !text.starts_with('0');
    printed.then(|| (value, &text[digits..]))
}

impl RefBlock {
    /// The block of a GVCF's line. `None` for a line that has to be decoded to tell what it holds;
    /// decoding any other refuses nothing.
    ///
    /// The columns after the contig are compared as text and not split first, so a line of another
    /// shape is left at the first byte that differs. What the text fixes is what the record would say:
    ///
    /// - `<NON_REF>` as the only ALT is `ReblockGVCF.isHomRefBlock`'s test;
    /// - `:0,` is the first PL, the one the combiner's `isHomRef` looks at. It is also the smallest,
    ///   which leaves the block's GQ to be the smaller of the other two;
    /// - `.` as ID, QUAL and FILTER are what the written block shows of its first record.
    ///
    /// `contig` is the name of the last block read, which this one shares when it is on the same
    /// contig, as all but a few are.
    pub fn of_line(line: &str, contig: &mut Arc<str>) -> Option<RefBlock> {
        // CHROM, POS, ID and REF: one base, in upper case, as the codec keeps it.
        let (name, rest) = line.split_once('\t')?;
        let (start, rest) = leading_number(rest)?;
        let rest = rest.strip_prefix("\t.\t")?;
        // The test of the base is on the next line: a letter of these five is one byte long.
        let base = *rest.as_bytes().first()?;
        let rest = rest.strip_prefix(['A', 'C', 'G', 'T', 'N'])?;
        // ALT, QUAL, FILTER and INFO.
        let (stop, rest) = leading_number(rest.strip_prefix("\t<NON_REF>\t.\t.\tEND=")?)?;
        // FORMAT and the only sample, field by field. `rest` ends up empty only when no other sample
        // and no further field follows.
        let (dp, rest) = leading_number(rest.strip_prefix("\tGT:DP:GQ:MIN_DP:PL\t0/0:")?)?;
        let (gq, rest) = leading_number(rest.strip_prefix(':')?)?;
        let (_, rest) = leading_number(rest.strip_prefix(':')?)?;
        let (second, rest) = leading_number(rest.strip_prefix(":0,")?)?;
        let (third, rest) = leading_number(rest.strip_prefix(',')?)?;
        // The codec has its own words for a line that ends before it starts.
        if !rest.is_empty() || name.is_empty() || stop < start {
            return None;
        }
        // The name is copied when the contig changes. `clone` below only counts one more holder.
        if **contig != *name {
            *contig = Arc::from(name);
        }
        Some(RefBlock {
            contig: contig.clone(),
            start: start.into(),
            stop: stop.into(),
            base,
            dp,
            gq,
            pl: [0, second, third],
        })
    }
}

/// A line of a GVCF: its record, or its values when that is all there is to it.
///
/// A record is boxed, that is, held through a pointer: it is much larger than a block's values, and
/// an `enum` takes the room of the larger of its two.
#[derive(Debug, Clone)]
pub enum GvcfLine {
    Block(RefBlock),
    Record(Box<VariantContext>),
}

impl From<VariantContext> for GvcfLine {
    fn from(record: VariantContext) -> Self {
        GvcfLine::Record(Box::new(record))
    }
}

impl Located for GvcfLine {
    fn contig(&self) -> &str {
        match self {
            GvcfLine::Block(block) => &block.contig,
            GvcfLine::Record(record) => &record.contig,
        }
    }

    fn start(&self) -> i64 {
        match self {
            GvcfLine::Block(block) => block.start,
            GvcfLine::Record(record) => record.start,
        }
    }

    fn end(&self) -> i64 {
        match self {
            GvcfLine::Block(block) => block.stop,
            GvcfLine::Record(record) => record.stop,
        }
    }
}

/// What the reblocking buffer asks of a line and does to it. The two arms of each `match` do the same,
/// one to a block's values and the other to its record.
impl GvcfLine {
    /// [`is_hom_ref_reblocking`] of its genotype.
    pub(super) fn is_hom_ref(&self) -> bool {
        match self {
            GvcfLine::Block(_) => true,
            GvcfLine::Record(record) => is_hom_ref_reblocking(&record.genotypes[0]),
        }
    }

    /// `ReblockGVCF.isHomRefBlock(vc)`: one ALT and it is `<NON_REF>`.
    pub(super) fn is_block(&self) -> bool {
        match self {
            GvcfLine::Block(_) => true,
            GvcfLine::Record(vc) => vc.alleles.len() == 2 && is_non_ref(&vc.alleles[1]),
        }
    }

    /// [`move_start`] of its record.
    ///
    /// The record's alleles and its genotype's are replaced by the reference base of the new start. A
    /// block keeps that base once, and its `0/0` follows it.
    pub(super) fn move_start(&mut self, new_start: i64, reference: &mut dyn ReferenceBase) {
        match self {
            GvcfLine::Block(block) => {
                block.base = reference.base(&block.contig, new_start);
                block.start = new_start;
            }
            GvcfLine::Record(record) => move_start(record, new_start, reference),
        }
    }

    /// `builder.attribute(END_KEY, ..)` and `builder.stop(..)`. A record says its end twice, and the
    /// block that takes it in reads the attribute; a line's values have the one `stop`.
    pub(super) fn move_end(&mut self, new_stop: i64) {
        match self {
            GvcfLine::Block(block) => block.stop = new_stop,
            GvcfLine::Record(record) => {
                put_attribute(record, "END", Value::Int(new_stop));
                record.stop = new_stop;
            }
        }
    }
}

impl BlockCombiner {
    /// [`BlockCombiner::submit`] of a block's record, without building it: `submit`'s hom-ref path
    /// and `addHomRefSite`, from its values. The sample's name has to be known before.
    ///
    /// The combiner is a `ReblockingGVCFBlockCombiner`, which drops a block for its GQ before
    /// `super.addHomRefSite` looks at the variant that may cover it:
    ///
    /// ```java
    /// if (dropLowQuals && (!genotype.hasGQ() || genotype.getGQ() < rgqThreshold || genotype.getGQ() == 0)) {
    ///     return null;
    /// } else if (isHomRef(g)) {
    ///     if (!genotype.hasPL()) {
    ///         ..
    ///     }
    ///     return super.addHomRefSite(vcBuilder.make(), genotype);
    /// ```
    ///
    /// A block dropped so leaves the mark of that variant alone, hence the order of the two tests. A
    /// line without PLs is no [`RefBlock`], so there is nothing here for the inner `if`.
    ///
    /// Before that comes `submit`'s own first step, which holds for a dropped block as well: the open
    /// block is written as soon as a record that does not touch it arrives.
    ///
    /// ```java
    /// if (currentBlock != null && !currentBlock.isContiguous(vc)) {
    ///     // we've made a non-contiguous step (across interval, onto another chr), so finalize
    ///     emitCurrentBlock();
    /// }
    /// ```
    pub(super) fn submit_block(&mut self, next: &RefBlock) -> Result<(), EngineError> {
        if (self.current_block.as_ref())
            .is_some_and(|block| !block.is_next_to(&next.contig, next.start, next.stop))
        {
            self.emit_current_block();
        }
        let dropped = (self.reblocking).is_some_and(|options| options.drops(Some(next.gq)));
        if dropped || self.is_covered(&next.contig, next.start, next.stop) {
            return Ok(());
        }
        let ploidy = next.pl.len() - 1;
        if self.can_merge_values(Some(next.gq), ploidy, Some(next.pl.len())) {
            let block = self.current_block.as_mut();
            let (gq, pl, dp) = (Some(next.gq), Some(&next.pl[..]), Some(next.dp));
            return (block.expect("a block to merge into"))
                .add_values(next.start, next.stop, ploidy, gq, pl, None, dp);
        }
        // Made before the old one is closed: a refusal leaves that one open, as in the Java.
        let bounds = self.band(next.gq, &next.contig, next.start)?;
        let place = (&*next.contig, next.start, next.stop);
        let reference = Allele::create(&[next.base], true).expect("a reference base");
        let block = HomRefBlock::of_values(place, reference, bounds, next.dp, &next.pl)?;
        let done = self.current_block.replace(block);
        self.to_output.extend(done.map(Ready::Block));
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::super::{parse_partitions, ReblockingOptions};
    use super::*;

    #[test]
    fn a_number_is_read_only_as_java_prints_it() {
        let read = ["0", "7", "2147483647"].map(number);
        assert_eq!(read, [Some(0), Some(7), Some(i32::MAX)]);
        let left = ["", "+7", "-7", "07", "7 ", "2147483648"].map(number);
        assert_eq!(left, [None; 6]);
    }

    const BLOCK: &str =
        "1\t10\t.\tA\t<NON_REF>\t.\t.\tEND=12\tGT:DP:GQ:MIN_DP:PL\t0/0:7:30:5:0,30,400";

    #[test]
    fn a_plain_blocks_line_is_read_as_its_record_is() {
        let header = "##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n\
                      #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n";
        let mut contig = "".into();
        for line in [
            BLOCK,
            "HLA-A*01:01\t999999999\t.\tN\t<NON_REF>\t.\t.\tEND=999999999\tGT:DP:GQ:MIN_DP:PL\t0/0:0:0:0:0,0,0",
            "1\t1\t.\tT\t<NON_REF>\t.\t.\tEND=1\tGT:DP:GQ:MIN_DP:PL\t0/0:250:99:9:0,120,1800",
        ] {
            let block = RefBlock::of_line(line, &mut contig).expect(line);
            let vcf = htsjdk_vcf::reader::read_vcf(&format!("{header}{line}\n")).expect(line);
            let [record] = &vcf.records[..] else {
                panic!("one record of {line}")
            };
            let genotype = &record.genotypes[0];
            assert_eq!(*block.contig, *record.contig);
            assert_eq!((block.start, block.stop), (record.start, record.stop));
            assert_eq!(record.alleles[0].display_string(), char::from(block.base).to_string());
            assert_eq!((Some(block.dp), Some(block.gq)), (genotype.dp, genotype.gq));
            assert_eq!(genotype.pl.as_deref(), Some(&block.pl[..]));
        }
    }

    /// Blocks that end before, at and after the end of the deletion they start in.
    #[test]
    fn a_block_inside_a_deletion_is_dropped_line_or_record() {
        let options = ReblockingOptions {
            drop_low_quals: false,
            allow_missing_hom_ref_data: false,
            rgq_threshold: 0.0,
        };
        for (stop, kept) in [(13, 0), (14, 0), (15, 1)] {
            let line = BLOCK.replace("END=12", &format!("END={stop}"));
            let vcf = htsjdk_vcf::reader::read_vcf(&format!(
                "##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n\
                 #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n\
                 1\t9\t.\tACGTAC\tA,<NON_REF>\t500\t.\t.\tGT:DP:GQ:PL\t\
                 0/1:18:99:500,0,500,520,520,900\n{line}\n"
            ));
            let [deletion, record] = vcf.expect(&line).records.try_into().expect("two records");
            let bands = parse_partitions(&[20, 60]).unwrap();
            let mut of_record = BlockCombiner::new(bands, false, Some(options));
            of_record.submit(deletion).unwrap();
            let mut of_line = of_record.clone();
            of_record.submit(record).unwrap();
            let block = RefBlock::of_line(&line, &mut "".into()).expect(&line);
            of_line.submit_block(&block).unwrap();
            for combiner in [&mut of_record, &mut of_line] {
                combiner.emit_current_block();
                assert_eq!(combiner.to_output.len(), 1 + kept, "to {stop}");
            }
            assert_eq!(of_line.drain(), of_record.drain());
        }
    }

    #[test]
    fn a_line_with_more_or_less_to_it_is_left_to_be_decoded() {
        for (part, other) in [
            ("1\t", "\t"),
            ("\t10\t", "\t010\t"),
            ("\t10\t", "\t+10\t"),
            ("\t.\tA", "\trs1\tA"),
            ("\tA\t", "\ta\t"),
            ("\tA\t", "\tAC\t"),
            ("\tA\t", "\t*\t"),
            ("\t<NON_REF>", "\tC,<NON_REF>"),
            ("\t<NON_REF>", "\tC"),
            ("\t.\t.\tEND", "\t30\t.\tEND"),
            ("\t.\t.\tEND", "\t.\tPASS\tEND"),
            ("END=12", "."),
            ("END=12", "END=9"),
            ("END=12", "END=2147483648"),
            ("END=12", "END=12;DP=7"),
            ("GT:DP:GQ:MIN_DP:PL", "GT:DP:GQ:MIN_DP:PP"),
            ("0/0", "./."),
            ("0/0", "0|0"),
            ("0/0", "0/0/0"),
            (":7:", ":.:"),
            (":30:", ":-1:"),
            (":5:", "::"),
            (":0,30", ":3,30"),
            (",400", ""),
            (",400", ",400,500"),
            (",400", ",400:1"),
            (",400", ",400\t0/0:7:30:5:0,30,400"),
        ] {
            assert_eq!(BLOCK.matches(part).count(), 1, "{part}");
            let line = BLOCK.replace(part, other);
            assert!(RefBlock::of_line(&line, &mut "".into()).is_none(), "{line}");
        }
    }
}
