# A library first, and GATK's rules on top of it

This note replaces `when-a-dependency-is-cheaper-than-a-port.md`, which ruled that no third-party
implementation of a file format may sit on the read or write path. htsjdk-rs decision 0056 retires
htsjdk-rs: gatk-rs moves to established Rust libraries, and nothing of htsjdk-rs is moved here.

## The rule

- **Files are read and written by a library.** noodles first (0.121.0: bam, sam, bgzf, cram, csi,
  tabix, vcf, bcf, fasta, core), flate2 for deflate. No format code is ported, from htsjdk or from
  anywhere else.
- **gatk-rs writes only what is GATK's.** The behaviour of GATK's own classes, written in idiomatic
  Rust from GATK's code and the format specifications, applied to the library's records. The FASTA
  rule below is the first example.
- **A library's defect is fixed in the library.** An issue first, one at a time, then a pull
  request. Not a patched copy here.
- **Own code where no library does the job, or where a measurement asks for it.** If the GIAB
  measurement shows that one of htsjdk's reading rules changes a call, the rule is proposed to
  noodles first, and written here only if that fails.

What this gives up, and how a result is judged instead, is set out in htsjdk-rs decision 0056: the
output is no longer promised identical to GATK Java where an htsjdk rule decided it. It is judged by
GIAB truth, and by the oracle suites with each divergence listed and traced to its rule.

## The FASTA rule, applied on top of noodles-fasta

What a GATK tool sees when it queries the reference is not what the file holds.
`CachingIndexedFastaSequenceFile` defaults to `preserveCase = false` and `preserveIUPAC = false`.
Measured in `crates/gatk-engine/tests/data/reference_query.txt.gz`:

| in the file | what the reference returns |
|---|---|
| `acgtNNNNacgt` | `ACGTNNNNACGT` |
| `ACGTRYKMSWBD` | `ACGTNNNNNNNN` |

Roughly half of the human reference is soft-masked, so a reader that returns the file's bases
differs from GATK at every soft-masked or ambiguous position. noodles-fasta returns the file's
bases. Three rules go on top of it:

1. **Case and IUPAC.** Upper-case every base, then replace `N R Y M K W S B D H V` with `N`
   (`StringUtil.toUpperCase` then `BaseUtils.convertIUPACtoN`). This is
   `gatk_engine::reference::upper_case_and_flatten_iupac`, a few lines that stay.
2. **The bounds are GATK's.** A query with `start > stop + 1` is refused. `start == stop + 1` is
   legal and returns no bases. A query past the end of a contig is refused by the `.fai`'s length
   column, not by the file's length. These are checked before noodles is asked.
3. **The `.fai`'s arithmetic decides where the bases are.** GATK seeks: the first base's offset is
   `offset + (position / line_bases) * line_width + position % line_bases`, and each line boundary
   crossed is a jump of `line_width - line_bases` bytes. Nothing looks for a newline, so a CRLF
   file is read right only because its `.fai` says the terminator is two bytes, and a `.fai` that
   disagrees with its own file returns whatever bytes the arithmetic points at, a line terminator
   among the bases included (htsjdk-rs's first hand-written `.fai` showed it). gatk-rs keeps that
   arithmetic: it takes the `.fai` records from noodles-fasta's index reader, and reads the bytes
   they point at itself. It does not use noodles-fasta's `query`, which seeks to the first base the
   same way but then reads lines and strips their terminators. The two agree on a `.fai` that
   matches its file and differ on one that does not. That comparison is read from noodles-fasta
   0.70's code, not measured.

The measurement that pins these rules stays: `reference_query.txt.gz` in gatk-engine, and the
`indexed-fasta` queries until they move into gatk-rs's own goldens.

## BGZF

`gatk_engine::bgzf` is noodles-bgzf 0.54 with flate2 underneath. It carries three things noodles
does not hand out, each marked `shortcut:` with the issue it waits on: the 28-byte terminator block
(`pub(crate)` in noodles), htsjdk's `checkTermination` (CheckTerminatorBlock, GatherBamFiles and
AddCommentsToBam answer from it), and a refusal of a partial block header after the last block,
which noodles reads as a clean end of stream. `--use-jdk-deflater` is still accepted and changes
nothing: every block is flate2's. Compressed bytes therefore differ from GATK's; goldens compare
the inflated bytes, and an index by what its virtual offsets point at in its own file
(`gatk_corpus::by_content`).

Measured on NA12878 chr20 (968 MB BAM, 7.39 GB inflated), load 8 to 10: noodles-bgzf inflates at
about half the port's speed (1.07 s against 0.52 s on 8 threads; rapidgzip-core 0.74 s; noodles with
its `libdeflate` feature 1.05 s) and deflates level 2 at about half too (0.33 s against 0.17 s for
1 GB on 8 threads). It stays: BGZF is a small share of a tool's time, and the speed is a noodles
issue to raise, not code to keep here.

## The `.bai` and the record filter

`crates/gatk-engine/src/reads.rs` keeps what decides which records come back, because each of
those is GATK's or htsjdk's query behaviour as GATK uses it: `regionToBins`, the linear-index
minimum offset, `optimizeChunkList`, the merging of abutting intervals and the stateful record
filter that places an unmapped read with its mate's coordinate. The index itself is parsed by the
library. Whether noodles-csi's query returns the same records as that code is measured in the pull
request that moves `reads.rs` onto it.

## CRAM

A CRAM is read by noodles-cram a container at a time, with htsjdk's rules on top in
`crates/gatk-cli/src/runners_cram_decode.rs`: `MD` and `NM` made where a record carries none, the
mates of a slice joined, an unmapped read's mapping quality of zero, the bases of a BAM. A container
that needs a rule not written there is decoded by htsjdk-cram: one of several references, an
embedded reference or none, reads without bases, scores of some bases only, a `cF` or hexadecimal
tag, a template of three reads, an insertion that ends the slice. So is one that noodles refuses, so
that the refusals stay htsjdk's. CRAM 2.1 and every CRAM output are htsjdk-cram's.

Of two reads that start together, noodles gives the positive template length to the one that ends
first, as htslib does; htsjdk 5.0.0, which GATK 4.7.0.0 reads with, to the first of the pair. noodles
does not say which lengths it made, so the flags that say it are read from the slice's `CF` and `MF`
series. htsjdk has htslib's rule since samtools/htsjdk#1843, so that part goes when GATK takes it.

Measured on NA12878 chr20 (303 MB CRAM 3.1, 1,772 containers, 17.7 million reads): every record as
htsjdk-cram's, and FlagStat at 307 G instructions against 525 G. The same comparison over the 226
CRAMs of htsjdk's and GATK's test resources: 256 containers decoded here, none different.

htsjdk-cram decodes neither LZMA blocks nor bzip2 inside the arithmetic codec; GATK reads both. A
container decoded here may have LZMA blocks (`0903_comp_lzma.cram`), one left to htsjdk-cram may
not: hts-specs' two `level-4.cram`, whose reference is embedded, are still refused.

## Pinning

Each noodles crate is pinned to its minor version (`noodles = "0.121.0"` is `^0.121.0`), and
`Cargo.lock` holds the exact release. The old rule, exact `=` pins, existed because a byte-identity
claim cannot float. A content claim can float within a minor version: noodles is at 0.x, where a
minor release is the breaking one, so `^0.121.0` admits patch releases only.

Each new noodles release is its own pull request, with the full suites, and the pull request names
every behaviour change the suites saw. Example: noodles-vcf 0.98 reads a missing allele inside an
ALT list (`A,.`) as `None`, where 0.97 kept the text `.`.

## STATUS.md and the README

The old note said that taking a dependency for CRAM would drop the status to bio-identical in
`docs/STATUS.md`. That now happens format by format: the pull request that moves a format onto
noodles updates `docs/STATUS.md` for every tool whose goldens then differ from the oracle, and
names the rule behind each difference. The README and `docs/VALIDATION.md` stop promising byte
identity when the last htsjdk-rs crate leaves `Cargo.lock`.

## Licence

noodles is MIT and flate2 is MIT or Apache 2.0, both compatible with gatk-rs's Apache 2.0.
`tools/audit/provenance.py` audits ported symbols, which a dependency is not. A dependency is
recorded where it is declared: its `Cargo.toml` line carries a comment saying what it does here.
