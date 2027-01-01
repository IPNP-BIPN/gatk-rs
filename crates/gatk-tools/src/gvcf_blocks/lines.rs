//! A finished block written straight as its line of the GVCF, without the record in between.
//!
//! The reference makes a record of every block and leaves the line to htsjdk. `GVCFWriter` and
//! `GVCFBlock` (GATK 4.7.0.0):
//!
//! ```java
//! void output() {
//!     if (gvcfBlockCombiner.hasFinalizedItems()) {
//!         gvcfBlockCombiner.consumeFinalizedItems().forEach(underlyingWriter::add);
//!     }
//! }
//!
//! public VariantContext toVariantContext(String sampleName, final boolean floorBlocks) {
//!     final VariantContextBuilder vcb = new VariantContextBuilder(getStartingVC());
//!     vcb.attributes(new LinkedHashMap<>(2)); // clear the attributes
//!     vcb.stop(getEnd());
//!     vcb.attribute(VCFConstants.END_KEY, getEnd());
//!     final Genotype genotype = createHomRefGenotype(sampleName, floorBlocks);
//!
//!     return vcb.genotypes(genotype).make();
//! }
//! ```
//!
//! What a block's record holds is known before it is made: one `END`, and a genotype of five
//! fields, which `VCFEncoder` writes as `GT:DP:GQ:MIN_DP:PL` whatever order they were set in.
//! Making it takes a copy of the site, a list and a genotype, which the encoder then takes apart
//! again. A GVCF is nearly all blocks, and doing this took a tenth of the port's CPU for one.
//!
//! So a block's values go into its line here. Only the blocks every GVCF is full of have this
//! short way: one with an ID, a QUAL, a FILTER or posteriors, or without PLs, and any block under
//! `--floor-blocks`, still becomes its record, and the encoder writes that. The same goes for a
//! header that would make the encoder refuse a field or leave the genotype out.
//!
//! `tests/gvcf_blocks_sites.rs` holds the lines to the encoder's.

use htsjdk_vcf::header::VcfHeader;
use htsjdk_vcf::variant::VariantContext;

use super::{median_dp, BlockCombiner, HomRefBlock, Ready, MAX_GENOTYPE_QUAL, MIN_DP_FORMAT_KEY};

/// Adds a record's line to those there, its newline included, or refuses it.
///
/// It stands for the `VCFEncoder` of the reference's `underlyingWriter`. `&dyn Fn(..)` is a
/// borrowed function object, Java's parameter of a functional interface type, and `Sync` says that
/// several threads may call it at once.
pub type AddLine<'l, E> = &'l (dyn Fn(VariantContext, &mut String) -> Result<(), E> + Sync);

/// How the records of a file become its lines, for a [`BlockCombiner`].
///
/// `E` is whatever `add` refuses a record with; this file only passes it on.
pub struct RecordLines<'l, E> {
    add: AddLine<'l, E>,
    /// The sample the file's blocks are of, none when it has sites only, if the encoder writes them
    /// as [`HomRefBlock::write_line`] does. The outer `None` is a file whose blocks all become
    /// records first.
    blocks: Option<Option<&'l str>>,
}

impl<'l, E> RecordLines<'l, E> {
    /// `add` writes what `VcfEncoder` does for `header`.
    ///
    /// The encoder refuses a field the header does not declare ("Key .. found in VariantContext
    /// field .. at .. but this key isn't defined in the VCFHeader."), so a header that lacks one of
    /// a block's fields has no short way: the refusal is left to the encoder, which words it.
    pub fn new(header: &'l VcfHeader, add: AddLine<'l, E>) -> Self {
        let declared = header.has_info_line("END")
            && (["GT", "DP", "GQ", MIN_DP_FORMAT_KEY, "PL"].iter())
                .all(|key| header.has_format_line(key));
        // The encoder writes a column for each of the header's samples, `./.` where the record has
        // no genotype for it. A block has one genotype, so a file of several samples is left to it.
        let blocks = match header.samples.as_slice() {
            [] => Some(None),
            [sample] => Some(Some(sample.as_str())),
            _ => None,
        };
        RecordLines {
            add,
            blocks: blocks.filter(|_| declared),
        }
    }

    /// The same without the short way: `add` is given every record, a block's too.
    ///
    /// For a caller whose `add` looks at a record before it encodes it. Under
    /// `--variant-output-filtering` the reference's writer is an `IntervalFilteringVcfWriter`, whose
    /// `add` passes on the records that `mode.test(detector, vc)` lets through.
    ///
    /// `..self` is every field not named here, as `self` has it.
    pub fn each_added(self) -> Self {
        RecordLines {
            blocks: None,
            ..self
        }
    }
}

impl HomRefBlock {
    /// The line `VcfEncoder` writes of [`Self::into_variant_context`]'s record, its newline
    /// included, after what `out` holds. `false`, with nothing written, for a block with more to it
    /// than one of the reference model's.
    ///
    /// The genotype is that of `HomRefBlock.createHomRefGenotype`, without `--floor-blocks`:
    ///
    /// ```java
    /// if (minPLs != null) {
    ///     gb.PL(minPLs);
    /// }
    /// gb.GQ(getMinGQ());
    /// if (!DPs.isEmpty()) {
    ///     gb.attribute(GATKVCFConstants.MIN_DP_FORMAT_KEY, getMinDP());
    /// }
    /// ..
    /// if (!DPs.isEmpty()) {
    ///     gb.DP(getMedianDP());
    /// }
    /// ```
    fn write_line(&self, genotype: bool, out: &mut String) -> bool {
        use std::fmt::Write as _;
        let site = &self.starting;
        // PLs, no posteriors, and a depth to take the smallest of. `let .. else` binds all three or
        // leaves by the `else`.
        let (Some(pls), None, Some(min_dp)) = (&self.min_pls, &self.min_pps, self.dps.iter().min())
        else {
            return false;
        };
        // A block keeps the ID, QUAL and FILTER of its first record. A GQ of -1 is none to the
        // encoder, which then leaves the key out.
        let plain = site.id == "." && !site.has_log10_p_error() && site.filters.is_none();
        if !plain || self.ploidy == 0 || self.min_gq < 0 {
            return false;
        }
        let (contig, start, end) = (&site.contig, site.start, self.end);
        let reference = self.reference.display_string();
        // Writing to a `String` never fails.
        let _ = write!(
            out,
            "{contig}\t{start}\t.\t{reference}\t<NON_REF>\t.\t.\tEND={end}"
        );
        if genotype {
            out.push_str("\tGT:DP:GQ:MIN_DP:PL\t0");
            (1..self.ploidy).for_each(|_| out.push_str("/0"));
            // `GQAccessor`: `Math.min(g.getGQ(), VCFConstants.MAX_GENOTYPE_QUAL)`, as it is written.
            let gq = self.min_gq.min(MAX_GENOTYPE_QUAL);
            let _ = write!(out, ":{}:{gq}:{min_dp}", median_dp(&self.dps));
            for (index, pl) in pls.iter().enumerate() {
                out.push(if index == 0 { ':' } else { ',' });
                let _ = write!(out, "{pl}");
            }
        }
        out.push('\n');
        true
    }
}

impl BlockCombiner {
    /// [`Self::drain`], the records' lines added to `out`, up to the first that is refused.
    ///
    /// The queue is emptied even then, as the Java's is: `consumeFinalizedItems` clears it before
    /// the writer sees the first record.
    pub fn drain_lines<E>(
        &mut self,
        lines: &RecordLines<'_, E>,
        out: &mut String,
    ) -> Result<(), E> {
        let ready = std::mem::take(&mut self.to_output);
        (ready.into_iter()).try_for_each(|one| self.write_line(one, lines, out))
    }

    /// One finished item's line: a block's from its values when [`HomRefBlock::write_line`] can,
    /// anything else through its record.
    pub(super) fn write_line<E>(
        &self,
        ready: Ready,
        lines: &RecordLines<'_, E>,
        out: &mut String,
    ) -> Result<(), E> {
        if let (Ready::Block(block), Some(sample), false) =
            (&ready, lines.blocks, self.floor_blocks)
        {
            // The genotype is of the combiner's sample. Under another name the encoder would find
            // none for the column, and write `./.`.
            let its_own = sample.is_none_or(|name| Some(name) == self.sample_name.as_deref());
            if its_own && block.write_line(sample.is_some(), out) {
                return Ok(());
            }
        }
        (lines.add)(self.record(ready), out)
    }
}
