/*
 * The files that Spark tools which sort nothing write of a BAM they read in several partitions.
 *
 * ReadsSparkSink leaves the reads in the partitions they came in: each is a part file of
 * --sharded-output, or a run of blocks of the one BAM, whose first read the splitting index points at.
 * Each part's writer checks the order of its own reads alone.
 *
 * Rows:
 *   file <name>=<base64>
 *   run <label>\t<argv, tab-separated, escaped>
 *   out <label>\t<path>=<base64>
 *   error <label>\t<class:message, escaped>
 *
 * Usage: SparkOutputPartitionsDump
 */
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMReadGroupRecord;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import org.broadinstitute.hellbender.Main;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Base64;
import java.util.Comparator;
import java.util.List;
import java.util.Random;

public class SparkOutputPartitionsDump {

    static final Path DIR = Path.of("spark-output-partitions-dump");
    static final int LENGTH = 6000;
    static final int READ = 100;
    static final int READS = 1500;
    static final Random RANDOM = new Random(37);

    public static void main(final String[] args) throws Exception {
        if (Files.exists(DIR)) {
            try (final var files = Files.walk(DIR)) {
                files.sorted(Comparator.reverseOrder()).map(Path::toFile).forEach(File::delete);
            }
        }
        Files.createDirectories(DIR.resolve("in"));
        fixture();
        try (final var files = Files.walk(DIR.resolve("in"))) {
            for (final Path file : files.filter(Files::isRegularFile).sorted().toList()) {
                System.out.println("file " + DIR.resolve("in").relativize(file) + "="
                        + Base64.getEncoder().encodeToString(Files.readAllBytes(file)));
            }
        }

        final String print = "PrintReadsSpark";
        // "back" says it is sorted, and is but for one place; "duplicate" says an order Spark sorts nothing by.
        for (final String input : new String[] {"sorted", "none", "back", "duplicate"}) {
            for (final String size : new String[] {"0", "20000", "7000"}) {
                run(input + "-single-" + size, print, input, size);
                run(input + "-sharded-" + size, print, input, size, "--sharded-output", "true");
            }
        }
        final String size = "7000";
        for (final String sharded : new String[] {"false", "true"}) {
            final String of = sharded.equals("true") ? "sharded-" : "single-";
            run(of + "interval", print, "sorted", size, "--sharded-output", sharded, "-L", "chr1:2000-3000");
            run(of + "no-read", print, "sorted", size, "--sharded-output", sharded, "-L", "chr2");
            run(of + "unmapped", print, "sorted", size, "--sharded-output", sharded, "-L", "unmapped");
            run(of + "some", print, "none", size, "--sharded-output", sharded, "-RF", "ReadNameReadFilter",
                    "--read-name", "r700");
            run(of + "strand", print, "none", size, "--sharded-output", sharded, "-RF", "ReadStrandFilter",
                    "--keep-reverse-strand-only", "true");
            run(of + "reducers", print, "none", size, "--sharded-output", sharded, "--num-reducers", "2");
            run(of + "granularity", print, "none", size, "--sharded-output", sharded,
                    "--splitting-index-granularity", "100");
            run(of + "names", "ExtractOriginalAlignmentRecordsByNameSpark", "none", size, "--sharded-output",
                    sharded, "--read-name-file", DIR.resolve("in/names.txt").toString());
            run(of + "recalibrated", "BQSRPipelineSpark", "none", size, "--sharded-output", sharded,
                    "-R", DIR.resolve("in/ref.fasta").toString(),
                    "--known-sites", DIR.resolve("in/known.vcf").toString());
        }
    }

    static void run(final String label, final String tool, final String input, final String size,
            final String... rest) throws Exception {
        final Path folder = DIR.resolve("out").resolve(label);
        Files.createDirectories(folder);
        final List<String> argv = new ArrayList<>(List.of(tool,
                "-I", DIR.resolve("in/" + input + ".bam").toString(),
                "-O", folder.resolve("out.bam").toString(), "--bam-partition-size", size));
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
        try (final var files = Files.walk(folder)) {
            for (final Path file : files.filter(Files::isRegularFile).sorted().toList()) {
                // Hadoop's checksums.
                if (!file.getFileName().toString().endsWith(".crc")) {
                    System.out.println("out " + label + "\t" + folder.relativize(file) + "="
                            + Base64.getEncoder().encodeToString(Files.readAllBytes(file)));
                }
            }
        }
    }

    static void fixture() throws Exception {
        final String contig = bases(LENGTH);
        Files.writeString(DIR.resolve("in/ref.fasta"), ">chr1\n" + contig + "\n>chr2\n" + contig + "\n");
        Files.writeString(DIR.resolve("in/ref.fasta.fai"), "chr1\t" + LENGTH + "\t6\t" + LENGTH + "\t" + (LENGTH + 1)
                + "\nchr2\t" + LENGTH + "\t" + (LENGTH + 13) + "\t" + LENGTH + "\t" + (LENGTH + 1) + "\n");
        Files.writeString(DIR.resolve("in/ref.dict"),
                "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:" + LENGTH + "\n@SQ\tSN:chr2\tLN:" + LENGTH + "\n");
        Files.writeString(DIR.resolve("in/known.vcf"), "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=" + LENGTH
                + ">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t500\t.\t" + contig.charAt(499)
                + "\t" + (contig.charAt(499) == 'A' ? 'C' : 'A') + "\t50\t.\t.\n");
        ReferenceFilesDump.index(DIR.resolve("in/known.vcf"));
        Files.writeString(DIR.resolve("in/names.txt"), "r3\nr500\nr501\nr1100\nr1499\n");

        final List<SAMRecord> reads = new ArrayList<>();
        final SAMFileHeader header = header("sorted");
        for (int i = 0; i < READS; i++) {
            final SAMRecord read = new SAMRecord(header);
            read.setReadName("r" + i);
            read.setAttribute("RG", "g1");
            if (i < READS - 60) {
                final int start = 1 + i * (LENGTH - READ) / READS;
                read.setReferenceName("chr1");
                read.setAlignmentStart(start);
                read.setReadNegativeStrandFlag(i % 3 == 0);
                read.setMappingQuality(60);
                read.setCigarString(READ + "M");
                read.setReadBases(contig.substring(start - 1, start - 1 + READ).getBytes());
            } else {
                read.setReadUnmappedFlag(true);
                read.setReadBases(contig.substring(0, READ).getBytes());
            }
            final byte[] qualities = new byte[READ];
            Arrays.fill(qualities, (byte) (20 + RANDOM.nextInt(20)));
            read.setBaseQualities(qualities);
            reads.add(read);
        }
        write("sorted", reads, true);
        write("duplicate", reads, false);
        final List<SAMRecord> back = new ArrayList<>(reads.subList(700, READS - 60));
        back.addAll(reads.subList(0, 700));
        write("none", back, false);
        write("back", back, false);
    }

    static SAMFileHeader header(final String said) {
        final SAMFileHeader header = new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord("chr1", LENGTH));
        header.addSequence(new SAMSequenceRecord("chr2", LENGTH));
        final SAMReadGroupRecord group = new SAMReadGroupRecord("g1");
        group.setSample("s");
        group.setLibrary("l");
        group.setPlatform("ILLUMINA");
        header.addReadGroup(group);
        switch (said) {
            case "none" -> header.setSortOrder(SAMFileHeader.SortOrder.unsorted);
            case "duplicate" -> header.setSortOrder(SAMFileHeader.SortOrder.duplicate);
            default -> header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        }
        return header;
    }

    /** The file, whose writer checks no order. */
    static void write(final String name, final List<SAMRecord> reads, final boolean index) throws IOException {
        final SAMFileHeader header = header(name);
        final SAMFileWriterFactory factory = new SAMFileWriterFactory().setCreateIndex(index);
        try (final SAMFileWriter writer = factory.makeBAMWriter(header, true, DIR.resolve("in/" + name + ".bam"))) {
            writer.setSortOrderChecking(false);
            for (final SAMRecord read : reads) {
                writer.addAlignment(read);
            }
        }
        if (name.equals("none")) {
            MarkDuplicatesPartitionsDump.withoutOrder(DIR.resolve("in/none.bam"));
        }
    }

    static String bases(final int length) {
        final StringBuilder text = new StringBuilder();
        for (int i = 0; i < length; i++) {
            text.append("ACGT".charAt(RANDOM.nextInt(4)));
        }
        return text.toString();
    }

    static String escape(final String text) {
        return text.replace("\\", "\\\\").replace("\t", "\\t").replace("\n", "\\n").replace("\r", "\\r");
    }
}
