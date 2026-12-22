/*
 * PrintFileDiagnostics' reports, taken from the reference.
 *
 * An index or a CRAM printed as text. Which analyzer runs is decided by the file's NAME, and the
 * BAI branch is the one with a format of its own: `TextualBAMIndexWriter`, which no other tool
 * reaches.
 *
 * Thirteen behaviours this is built to catch.
 *
 *   - THE ANALYZER IS CHOSEN BY THE EXTENSION and nothing else, and anything unrecognised is a
 *     RuntimeException naming the raw argument rather than the resolved path;
 *   - THE BAI BRANCH READS AN EXISTING .bai AND REWRITES IT AS TEXT, so its input is an index and
 *     never a BAM;
 *   - EVERY REFERENCE IS PRINTED, including one with no bins at all, which gets its own two-line
 *     shape AND ITS OWN SPACING: `n_bin=0` and `n_intv=0` with NO SPACE after the `=`, where every
 *     other line writes `n_bin= 4` with one;
 *   - THE BIN COUNT INCLUDES THE METADATA BIN, `n_bin` being the real bins plus one whenever
 *     metadata is present, though that bin is printed separately and out of numeric order;
 *   - EVERY BIN IS PRINTED WITH ITS RANGE SUMMARY, which is the ladder `GenomicIndexUtil` builds,
 *     and every chunk with its offsets IN HEXADECIMAL, lower case and unpadded;
 *   - THE METADATA BIN IS ALWAYS 37450 AND ALWAYS CLAIMS TWO CHUNKS, one of which is the aligned
 *     and unaligned counts rather than a file offset;
 *   - THE LINEAR INDEX PRINTS ONLY ITS NON-ZERO ENTRIES, so the numbers in the left column skip;
 *   - THE NO-COORDINATE COUNT IS THE LAST LINE, and it is printed even when it is zero;
 *   - THE CRAI BRANCH PRINTS A HEADER LINE AND ONE LINE PER ENTRY, which is
 *     `CRAIEntry.toString`, a different shape from the file it read;
 *   - THE CRAM BRANCH DESCRIBES EVERY CONTAINER, SLICE AND BLOCK, and sums the compressed blocks per
 *     data series and per tag, in the order each was first met;
 *   - `--count-limit` COUNTS CONTAINERS, the end-of-file one included, and the totals are those of
 *     the containers printed;
 *   - A CRAM CUT SHORT LEAVES THE REPORT OF THE CONTAINERS BEFORE THE CUT, with no totals;
 *   - AND A CONTAINER IS CHECKED AS IT IS READ, so a block given twice, a reference index below -2 or
 *     a compressed header is refused though the report would show none of its content.
 *
 * Output:
 *
 *     fixture\t<label>\t<the input file, base64>
 *     report\t<label>=<the whole report, escaped>
 *     error\t<label>\t<exception class>:<message>
 *     partial\t<label>=<what a refused run left in the report>
 *
 * Usage: PrintFileDiagnosticsDump
 */

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.cram.build.CramIO;
import htsjdk.samtools.cram.common.CRAMVersion;
import htsjdk.samtools.cram.compression.GZIPExternalCompressor;
import htsjdk.samtools.cram.io.CramInt;
import htsjdk.samtools.cram.io.ITF8;
import htsjdk.samtools.cram.structure.AlignmentContext;
import htsjdk.samtools.cram.structure.Container;
import htsjdk.samtools.cram.structure.ContainerHeader;
import htsjdk.samtools.cram.structure.block.Block;
import htsjdk.samtools.cram.structure.block.BlockContentType;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import htsjdk.samtools.util.zip.DeflaterFactory;
import org.broadinstitute.hellbender.tools.PrintFileDiagnostics;

import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.zip.CRC32;

public class PrintFileDiagnosticsDump {

    public static void main(final String[] args) throws Exception {
        BlockCompressedOutputStream.setDefaultDeflaterFactory(new DeflaterFactory());

        final Path dir = Path.of("print-file-diagnostics-dump").toAbsolutePath();
        PrintReadsDump.emptyDirectory(dir);
        Files.createDirectories(dir);

        System.out.println("# PrintFileDiagnosticsDump: an index printed as text");

        // A BAM over two contigs, one of which holds no reads at all, with unmapped reads at the
        // end so the no-coordinate count is not zero.
        final Path bam = dir.resolve("reads.bam");
        buildBam(bam);
        final Path bai = dir.resolve("reads.bai");
        System.out.printf("fixture\tbai\t%s%n", RecordTransformDump.base64(bai));

        // A .crai written by hand, which is a gzipped table of six numbers per line.
        final Path crai = dir.resolve("reads.cram.crai");
        Files.write(crai, gzipped("0\t100\t50\t1000\t200\t300\n0\t200\t50\t1300\t200\t300\n"
                + "1\t10\t20\t1600\t200\t300\n"));
        System.out.printf("fixture\tcrai\t%s%n", RecordTransformDump.base64(crai));

        // And a file whose extension no analyzer claims.
        final Path other = dir.resolve("notes.txt");
        Files.writeString(other, "not an index\n", StandardCharsets.UTF_8);

        run(dir, "bai", bai);
        run(dir, "crai", crai);
        run(dir, "unsupported", other);

        // Containers of one contig, of two, and of unmapped reads, two slices to a container, with
        // tags of three types.
        final Path cram = dir.resolve("reads.cram");
        buildCram(dir, cram);
        System.out.printf("fixture\tcram\t%s%n", RecordTransformDump.base64(cram));
        run(dir, "cram", cram);
        run(dir, "cram-limit", cram, "--count-limit", "2");
        run(dir, "cram-none", cram, "--count-limit", "0");

        // The same file with its end missing, one with a changed byte, and one that is no CRAM.
        final byte[] bytes = Files.readAllBytes(cram);
        // The cuts fall before a block, in a block's checksum, in its content and in the file header.
        final Path cut = dir.resolve("cut.cram");
        for (final int length : new int[] {bytes.length * 3 / 4, bytes.length / 2, bytes.length / 4, 100}) {
            Files.write(cut, Arrays.copyOf(bytes, length));
            run(dir, "cram-cut-" + length, cut);
        }
        final Path changed = dir.resolve("changed.cram");
        final byte[] wrong = bytes.clone();
        wrong[bytes.length * 3 / 4] ^= 1;
        Files.write(changed, wrong);
        run(dir, "cram-changed", changed);
        final Path text = dir.resolve("text.cram");
        Files.writeString(text, "not a cram\n", StandardCharsets.UTF_8);
        run(dir, "cram-text", text);
        run(dir, "cram-absent", dir.resolve("absent.cram"));

        // Containers no writer makes. The last is one an end-of-file container only looks like.
        for (final String what : List.of("container-context", "slice-context", "core-twice",
                "external-twice", "embedded-absent", "tag-type", "tag-cut", "encodings-gzipped",
                "slice-gzipped", "core-id", "eof-start")) {
            final Path made = dir.resolve(what + ".cram");
            Files.write(made, malformed(bytes, what));
            System.out.printf("fixture\t%s\t%s%n", what, RecordTransformDump.base64(made));
            run(dir, what, made);
        }
    }

    /** `cram` down to the first slice of its first container, with one thing changed. */
    static byte[] malformed(final byte[] cram, final String what) throws Exception {
        final ByteArrayInputStream in = new ByteArrayInputStream(cram);
        final CRAMVersion version = CramIO.readCramHeader(in).getCRAMVersion();
        Container.readSAMFileHeaderContainer(version, in, "");
        final ByteArrayOutputStream out = new ByteArrayOutputStream();
        out.write(cram, 0, cram.length - in.available());

        ContainerHeader header = new ContainerHeader(version, in);
        final byte[] encodings = Block.read(version, in).getRawContent();
        byte[] slice = Block.read(version, in).getRawContent();
        final List<Block> data = new ArrayList<>();
        for (Block block = Block.read(version, in); block.getContentType() != BlockContentType.MAPPED_SLICE;
                block = Block.read(version, in)) {
            data.add(block);
        }
        final byte[] core = data.get(0).getCompressedContent();
        // The slice header ends with the embedded reference's id, -1 in five bytes, and the MD5.
        final int embedded = slice.length - 16 - 5;
        AlignmentContext context = header.getAlignmentContext();
        int records = header.getNumberOfRecords();
        switch (what) {
            case "container-context" -> context = AlignmentContext.UNMAPPED_UNPLACED_CONTEXT;
            // The slice is on the first reference, one byte.
            case "slice-context" -> slice = joined(ITF8.writeUnsignedITF8(-3), from(slice, 1));
            case "core-twice" -> data.set(data.size() - 1, data.get(0));
            case "external-twice" -> data.set(2, data.get(1));
            case "embedded-absent" -> slice = joined(Arrays.copyOf(slice, embedded),
                    joined(ITF8.writeUnsignedITF8(99), from(slice, slice.length - 16)));
            case "tag-type" -> slice = joined(slice, new byte[] {'X', 'Y', 'Q', 0});
            case "tag-cut" -> slice = joined(slice, new byte[] {'X', 'Y', 'i', 0});
            case "eof-start" -> {
                context = new AlignmentContext(context.getReferenceContext(), CramIO.EOF_ALIGNMENT_START, 0);
                records = 0;
            }
            default -> { }
        }

        final ByteArrayOutputStream blocks = new ByteArrayOutputStream();
        block(blocks, what.equals("encodings-gzipped"), BlockContentType.COMPRESSION_HEADER, 0, encodings);
        final int landmark = blocks.size();
        block(blocks, what.equals("slice-gzipped"), BlockContentType.MAPPED_SLICE, 0, slice);
        block(blocks, false, BlockContentType.CORE, what.equals("core-id") ? 7 : 0, core);
        for (final Block block : data.subList(1, data.size())) {
            block.write(version, blocks);
        }
        header = new ContainerHeader(context, 2 + data.size(), records, 0, 0);
        header.setLandmarks(List.of(landmark));
        header.setContainerBlocksByteSize(blocks.size());
        final byte[] head;
        try (final ByteArrayOutputStream bytes = new ByteArrayOutputStream()) {
            header.write(version, bytes);
            head = bytes.toByteArray();
        }
        if (what.equals("container-context")) {
            // After the size, -1 in five bytes: its last one becomes -3's.
            head[4 + 4] = (byte) 0xfd;
        }
        out.write(head);
        blocks.writeTo(out);
        CramIO.writeCramEOF(version, out);
        return out.toByteArray();
    }

    /** A block as `Block.write` lays it out, which cannot be asked for a compressed header or a core block's id. */
    static void block(final ByteArrayOutputStream out, final boolean gzipped, final BlockContentType type,
                      final int id, final byte[] content) throws Exception {
        final byte[] stored = gzipped ? new GZIPExternalCompressor().compress(content, null) : content;
        final ByteArrayOutputStream block = new ByteArrayOutputStream();
        block.write(gzipped ? 1 : 0);
        block.write(type.getContentTypeId());
        ITF8.writeUnsignedITF8(id, block);
        ITF8.writeUnsignedITF8(stored.length, block);
        ITF8.writeUnsignedITF8(content.length, block);
        block.write(stored);
        final CRC32 checksum = new CRC32();
        checksum.update(block.toByteArray());
        CramInt.writeInt32((int) checksum.getValue(), block);
        block.writeTo(out);
    }

    static byte[] from(final byte[] bytes, final int start) {
        return Arrays.copyOfRange(bytes, start, bytes.length);
    }

    static byte[] joined(final byte[] first, final byte[] second) {
        final byte[] both = Arrays.copyOf(first, first.length + second.length);
        System.arraycopy(second, 0, both, first.length, second.length);
        return both;
    }

    static void buildCram(final Path dir, final Path file) throws Exception {
        final Path dict = MultiFeatureWalkerDump.writeDictionary(dir, "diagnostics",
                List.of("chr1", "chr2"));
        final SAMFileHeader header = CRAMIssue8768DetectorDump.readHeader(dict);
        try (final java.io.OutputStream out = Files.newOutputStream(file)) {
            final htsjdk.samtools.CRAMContainerStreamWriter writer = CRAMIssue8768DetectorDump.writer(
                    file, dir.resolve("diagnostics.fasta"), header, out, 3, 2);
            writer.writeHeader();
            for (int index = 0; index < 15; index++) {
                final SAMRecord record = CRAMIssue8768DetectorDump.read(header, "read" + index,
                        index < 8 ? "chr1" : "chr2", 1 + 7 * (index % 8), CRAMIssue8768DetectorDump.MATCHING);
                record.setAttribute("XI", index);
                record.setAttribute("XZ", "text" + index);
                if (index % 2 == 0) {
                    record.setAttribute("XB", new byte[] {1, 2, (byte) index});
                }
                if (index > 11) {
                    record.setReadUnmappedFlag(true);
                    record.setReferenceIndex(SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX);
                    record.setAlignmentStart(SAMRecord.NO_ALIGNMENT_START);
                    record.setCigarString("*");
                    record.setMappingQuality(0);
                }
                writer.writeAlignment(record);
            }
            writer.finish(true);
        }
    }

    static byte[] gzipped(final String text) throws Exception {
        final java.io.ByteArrayOutputStream bytes = new java.io.ByteArrayOutputStream();
        try (java.util.zip.GZIPOutputStream out = new java.util.zip.GZIPOutputStream(bytes)) {
            out.write(text.getBytes(StandardCharsets.UTF_8));
        }
        return bytes.toByteArray();
    }

    static void run(final Path dir, final String label, final Path input, final String... more)
            throws Exception {
        final Path out = dir.resolve("report-" + label + ".txt");
        final List<String> arguments = new java.util.ArrayList<>(
                List.of("-I", input.toString(), "-O", out.toString()));
        arguments.addAll(Arrays.asList(more));
        try {
            new PrintFileDiagnostics().instanceMain(arguments.toArray(new String[0]));
        } catch (final Exception | AssertionError e) {
            System.out.printf("error\t%s\t%s:%s%n", label, e.getClass().getName(),
                    ReferenceQueryDump.escape(masked(String.valueOf(e.getMessage()), dir)));
            if (Files.exists(out)) {
                System.out.printf("partial\t%s=%s%n", label,
                        ReferenceQueryDump.escape(masked(Files.readString(out), dir)));
            }
            return;
        }
        if (Files.exists(out)) {
            System.out.printf("report\t%s=%s%n", label,
                    ReferenceQueryDump.escape(masked(Files.readString(out), dir)));
        }
    }

    /** A coordinate-sorted BAM with an index beside it, over two contigs. */
    static void buildBam(final Path file) {
        final SAMFileHeader header = new SAMFileHeader();
        header.setSequenceDictionary(new SAMSequenceDictionary(List.of(
                new SAMSequenceRecord("chr1", 100000),
                // A contig no read is on, so its index content is empty.
                new SAMSequenceRecord("chr2", 100000),
                new SAMSequenceRecord("chr3", 100000))));
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        try (SAMFileWriter writer = new SAMFileWriterFactory()
                .setCreateIndex(true)
                .makeBAMWriter(header, true, file.toFile())) {
            // Reads far apart, so the linear index has holes and the bins differ.
            for (final int start : new int[] {100, 20000, 60000}) {
                writer.addAlignment(read(header, "chr1", start));
            }
            writer.addAlignment(read(header, "chr3", 500));
            for (int i = 0; i < 2; i++) {
                final SAMRecord unmapped = new SAMRecord(header);
                unmapped.setReadName("u" + i);
                unmapped.setReadUnmappedFlag(true);
                unmapped.setReferenceIndex(SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX);
                unmapped.setAlignmentStart(SAMRecord.NO_ALIGNMENT_START);
                unmapped.setReadBases(bases());
                unmapped.setBaseQualities(qualities());
                writer.addAlignment(unmapped);
            }
        }
    }

    static SAMRecord read(final SAMFileHeader header, final String contig, final int start) {
        final SAMRecord record = new SAMRecord(header);
        record.setReadName(contig + "-" + start);
        record.setReferenceName(contig);
        record.setAlignmentStart(start);
        record.setCigarString("100M");
        record.setReadBases(bases());
        record.setBaseQualities(qualities());
        record.setMappingQuality(60);
        return record;
    }

    static byte[] bases() {
        final byte[] bases = new byte[100];
        Arrays.fill(bases, (byte) 'A');
        return bases;
    }

    static byte[] qualities() {
        final byte[] qualities = new byte[100];
        Arrays.fill(qualities, (byte) 30);
        return qualities;
    }

    static String masked(final String text, final Path dir) {
        return text.replace(dir.toString(), "<dir>");
    }
}
