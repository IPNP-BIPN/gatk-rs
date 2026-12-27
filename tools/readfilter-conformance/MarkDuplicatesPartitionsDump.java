/*
 * What MarkDuplicatesSpark marks of a BAM that Spark reads in several partitions.
 *
 * A file whose own header says that the names come together has the first name of each partition given to
 * the partition before it (ReadsSparkSource.putReadsWithTheSameNameInTheSamePartition). With
 * --treat-unsorted-as-querygroup-ordered nothing does so for a header that says nothing: a name that a
 * cut falls in is two templates, and the reads of one do not know what the other's were marked.
 *
 * Rows:
 *   file <name>=<base64>
 *   run <label>\t<argv, tab-separated, escaped>
 *   read <label>\t<name> <flags> <contig>:<start> <DT>, of each read of the output in its order
 *   metrics <label>\t<a line of the metrics file that is no comment, escaped>
 *   error <label>\t<class:message, escaped>
 *
 * Usage: MarkDuplicatesPartitionsDump
 */
import htsjdk.samtools.BamFileIoUtils;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMReadGroupRecord;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.SAMTextHeaderCodec;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.util.BufferedLineReader;
import org.broadinstitute.hellbender.Main;

import java.io.File;
import java.io.IOException;
import java.io.StringWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Base64;
import java.util.Comparator;
import java.util.List;
import java.util.Random;

public class MarkDuplicatesPartitionsDump {

    static final Path DIR = Path.of("mark-duplicates-partitions-dump");
    static final int READ = 200;
    static final Random RANDOM = new Random(31);
    static final String TREAT = "--treat-unsorted-as-querygroup-ordered";

    public static void main(final String[] args) throws Exception {
        if (Files.exists(DIR)) {
            try (final var files = Files.walk(DIR)) {
                files.sorted(Comparator.reverseOrder()).map(Path::toFile).forEach(File::delete);
            }
        }
        Files.createDirectories(DIR.resolve("in"));
        final List<SAMRecord> reads = templates(900);
        final String[] headers = {"none", "unsorted", "unknown", "grouped", "queryname"};
        for (final String header : headers) {
            write(header, header, reads);
        }
        // A name that comes back further down, which the header denies.
        final List<SAMRecord> back = new ArrayList<>(reads);
        final SAMRecord again = reads.get(0).deepCopy();
        back.add(back.size() - 20, again);
        write("back-none", "none", back);
        write("back-grouped", "grouped", back);
        // One name over whole blocks, all but its first two reads secondary.
        final List<SAMRecord> long_ = new ArrayList<>(reads.subList(0, 300));
        for (int i = 0; i < 900; i++) {
            final SAMRecord more = long_.get(299).deepCopy();
            more.setSecondaryAlignment(true);
            more.setAlignmentStart(1 + RANDOM.nextInt(4000));
            more.setReadUnmappedFlag(false);
            more.setCigarString(READ + "M");
            more.setReferenceName("chr1");
            long_.add(more);
        }
        long_.addAll(reads.subList(300, reads.size()));
        write("long-none", "none", long_);
        write("long-grouped", "grouped", long_);
        // A contig more in front of the others, which moves the index of both under the merged header.
        write("other-contigs", "other-contigs", reads.subList(0, 700));
        try (final var files = Files.walk(DIR.resolve("in"))) {
            for (final Path file : files.filter(Files::isRegularFile).sorted().toList()) {
                System.out.println("file " + DIR.resolve("in").relativize(file) + "="
                        + Base64.getEncoder().encodeToString(Files.readAllBytes(file)));
            }
        }

        for (final String header : headers) {
            for (final String size : new String[] {"0", "150000", "60000", "20000"}) {
                run(header + "-treated-" + size, size, List.of(header), TREAT, "true");
            }
            run(header + "-20000", "20000", List.of(header));
        }
        for (final String file : new String[] {"back-none", "back-grouped", "long-none", "long-grouped"}) {
            for (final String size : new String[] {"0", "60000", "20000"}) {
                run(file + "-" + size, size, List.of(file), TREAT, "true");
            }
        }
        final String size = "20000";
        final List<String> none = List.of("none");
        run("remove-all", size, none, TREAT, "true", "--remove-all-duplicates", "true");
        run("remove-sequencing", size, none, TREAT, "true", "--remove-sequencing-duplicates", "true");
        run("tag-all", size, none, TREAT, "true", "--duplicate-tagging-policy", "All");
        run("tag-optical", size, none, TREAT, "true", "--duplicate-tagging-policy", "OpticalOnly");
        run("unmapped-mates", size, none, TREAT, "true", "--do-not-mark-unmapped-mates", "true");
        run("by-bases", size, none, TREAT, "true", "--duplicate-scoring-strategy", "TOTAL_MAPPED_REFERENCE_LENGTH");
        run("filtered", size, none, TREAT, "true", "-RF", "MappedReadFilter");
        run("few", size, none, TREAT, "true", "-RF", "ReadNameReadFilter", "--read-name",
                reads.get(1500).getReadName());
        run("nothing", size, none, TREAT, "true", "-RF", "ReadNameReadFilter", "--read-name", "no-such-read");
        run("reducers", size, none, TREAT, "true", "--num-reducers", "3");
        run("nio", size, none, TREAT, "true", "--use-nio", "true");
        run("two-treated", size, List.of("none", "back-none"), TREAT, "true");
        run("two-mixed", size, List.of("none", "grouped"), TREAT, "true");
        run("two-grouped", size, List.of("queryname", "grouped"));
        run("two-any-order", size, List.of("none", "grouped"), TREAT, "true",
                "--allow-multiple-sort-orders-in-input", "true");
        run("two-dictionaries", size, List.of("grouped", "other-contigs"));
        run("two-dictionaries-whole", "0", List.of("grouped", "other-contigs"));
    }

    static void run(final String label, final String size, final List<String> inputs, final String... rest)
            throws Exception {
        final Path folder = DIR.resolve("out").resolve(label);
        Files.createDirectories(folder);
        final Path bam = folder.resolve("out.bam");
        final Path metrics = folder.resolve("metrics.txt");
        final List<String> argv = new ArrayList<>(List.of("MarkDuplicatesSpark"));
        for (final String input : inputs) {
            argv.addAll(List.of("-I", DIR.resolve("in/" + input + ".bam").toString()));
        }
        argv.addAll(List.of("-O", bam.toString(), "-M", metrics.toString(), "--bam-partition-size", size));
        argv.addAll(Arrays.asList(rest));
        argv.addAll(List.of("--spark-master", "local[1]"));
        System.out.println("run " + label + "\t" + escape(String.join("\t", argv)));
        final var out = System.out;
        String failure = null;
        try {
            System.setOut(new java.io.PrintStream(java.io.OutputStream.nullOutputStream()));
            new Main().instanceMain(argv.toArray(new String[0]));
        } catch (final Throwable e) {
            Throwable cause = e;
            while (cause.getCause() != null && cause.getCause() != cause) {
                cause = cause.getCause();
            }
            failure = e.getClass().getName() + ":" + cause.getMessage();
        } finally {
            System.setOut(out);
        }
        if (failure != null) {
            System.out.println("error " + label + "\t" + escape(failure));
            return;
        }
        try (final SamReader reader = SamReaderFactory.makeDefault().open(bam)) {
            for (final SAMRecord read : reader) {
                System.out.println("read " + label + "\t" + read.getReadName() + " " + read.getFlags() + " "
                        + read.getReferenceName() + ":" + read.getAlignmentStart() + " " + read.getAttribute("DT"));
            }
        }
        for (final String line : Files.readAllLines(metrics)) {
            if (!line.startsWith("#")) {
                System.out.println("metrics " + label + "\t" + escape(line));
            }
        }
    }

    /** Reads by template: pairs, pairs with an unmapped mate, lone reads, unmapped pairs, and what adds to them. */
    static List<SAMRecord> templates(final int count) {
        final List<SAMRecord> reads = new ArrayList<>();
        final SAMFileHeader header = header("none");
        for (int i = 0; i < count; i++) {
            final int kind = RANDOM.nextInt(10);
            // Few places, so that most templates have a duplicate, and few tiles, for the optical ones.
            final int start = 100 + 50 * RANDOM.nextInt(30);
            final String name = String.format("M:1:F:1:%d:%d:%d", 1101 + RANDOM.nextInt(2), 1000 + RANDOM.nextInt(300),
                    10000 + i);
            final String contig = RANDOM.nextInt(4) == 0 ? "chr2" : "chr1";
            final SAMRecord first = read(header, name, contig, start, false);
            if (kind == 0) {
                reads.add(first);
                continue;
            }
            final SAMRecord second = read(header, name, contig, start + 150 + 50 * RANDOM.nextInt(2), true);
            first.setReadPairedFlag(true);
            second.setReadPairedFlag(true);
            first.setFirstOfPairFlag(true);
            second.setSecondOfPairFlag(true);
            if (kind <= 4) {
                unmap(second);
                second.setReferenceName(contig);
                second.setAlignmentStart(start);
            } else if (kind == 5) {
                unmap(first);
                unmap(second);
            }
            htsjdk.samtools.SamPairUtil.setMateInfo(first, second, false);
            final boolean swapped = RANDOM.nextInt(3) == 0;
            reads.add(swapped ? second : first);
            if (kind >= 8) {
                final SAMRecord more = first.deepCopy();
                more.setSupplementaryAlignmentFlag(true);
                more.setAlignmentStart(1 + RANDOM.nextInt(4000));
                reads.add(more);
            }
            reads.add(swapped ? first : second);
        }
        return reads;
    }

    static void unmap(final SAMRecord read) {
        read.setReadUnmappedFlag(true);
        read.setReadNegativeStrandFlag(false);
        read.setCigarString("*");
        read.setMappingQuality(0);
        read.setReferenceName("*");
        read.setAlignmentStart(0);
    }

    static SAMRecord read(final SAMFileHeader header, final String name, final String contig, final int start,
            final boolean reverse) {
        final SAMRecord read = new SAMRecord(header);
        read.setReadName(name);
        read.setReferenceName(contig);
        read.setAlignmentStart(start);
        read.setReadNegativeStrandFlag(reverse);
        read.setMappingQuality(60);
        read.setCigarString(READ + "M");
        final byte[] bases = new byte[READ];
        final byte[] qualities = new byte[READ];
        for (int i = 0; i < READ; i++) {
            bases[i] = (byte) "ACGT".charAt(RANDOM.nextInt(4));
            qualities[i] = (byte) (10 + RANDOM.nextInt(30));
        }
        read.setReadBases(bases);
        read.setBaseQualities(qualities);
        read.setAttribute("RG", RANDOM.nextInt(5) == 0 ? "g2" : "g1");
        return read;
    }

    static SAMFileHeader header(final String said) {
        final SAMFileHeader header = new SAMFileHeader();
        if (said.equals("other-contigs")) {
            header.addSequence(new SAMSequenceRecord("chr0", 3000));
        }
        header.addSequence(new SAMSequenceRecord("chr1", 8000));
        header.addSequence(new SAMSequenceRecord("chr2", 5000));
        for (final String id : new String[] {"g1", "g2"}) {
            final SAMReadGroupRecord group = new SAMReadGroupRecord(id);
            group.setSample("s");
            group.setLibrary("l" + id);
            header.addReadGroup(group);
        }
        switch (said) {
            case "unsorted" -> header.setSortOrder(SAMFileHeader.SortOrder.unsorted);
            case "unknown" -> header.setSortOrder(SAMFileHeader.SortOrder.unknown);
            case "queryname" -> header.setSortOrder(SAMFileHeader.SortOrder.queryname);
            case "grouped", "other-contigs" -> header.setGroupOrder(SAMFileHeader.GroupOrder.query);
            default -> { }
        }
        return header;
    }

    static void write(final String name, final String said, final List<SAMRecord> reads) throws IOException {
        final SAMFileHeader header = header(said);
        try (final SAMFileWriter writer = new SAMFileWriterFactory().setCreateIndex(false)
                .makeBAMWriter(header, true, DIR.resolve("in/" + name + ".bam"))) {
            writer.setSortOrderChecking(false);
            for (final SAMRecord read : reads) {
                final SAMRecord own = read.deepCopy();
                own.setHeader(header);
                writer.addAlignment(own);
            }
        }
        if (said.equals("none")) {
            withoutOrder(DIR.resolve("in/" + name + ".bam"));
        }
    }

    /** Takes the order out of a header, which htsjdk's writer always gives one. */
    static void withoutOrder(final Path bam) throws IOException {
        final SAMTextHeaderCodec codec = new SAMTextHeaderCodec();
        final StringWriter text = new StringWriter();
        codec.encode(text, SamReaderFactory.makeDefault().getFileHeader(bam));
        final String none = text.toString().replaceFirst("\tSO:[a-z]+", "");
        final Path with = bam.resolveSibling("with-order.bam");
        Files.move(bam, with);
        BamFileIoUtils.reheaderBamFile(codec.decode(BufferedLineReader.fromString(none), null), with, bam, false, false);
        Files.delete(with);
    }

    static String escape(final String text) {
        return text.replace("\\", "\\\\").replace("\t", "\\t").replace("\n", "\\n").replace("\r", "\\r");
    }
}
