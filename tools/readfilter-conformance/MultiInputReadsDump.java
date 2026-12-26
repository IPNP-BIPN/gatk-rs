/*
 * More than one --input on a read walker: ReadsPathDataSource's SamFileHeaderMerger and
 * MergingSamRecordIterator, seen through ClipReads (which writes every read it is handed, unclipped
 * when no clipping is asked for) and CountReads.
 *
 * Two coordinate-sorted inputs whose headers collide:
 *   - read group rg1 differs (another sample), so the later input's is renamed, and its reads'
 *     RG with it;
 *   - rg2 is the same in both, so it collapses into one;
 *   - program bwa differs, so the later one is renamed, along with the PP of the program that
 *     follows it and its reads' PG;
 *   - a read of the second input names a read group its header lacks, so the merge drops its RG.
 * The records interleave. Two records at one position break the tie by name, two that compare
 * equal (same name, flags and position, other read groups) come out in the order the merging
 * priority queue gives them, and each input ends with an unplaced unmapped read.
 *
 * Cases: both orders of the inputs, an interval, and a program whose PP names no program, which the
 * merger refuses.
 *
 * Then inputs whose dictionaries differ. MergingSamRecordIterator orders those with a comparator of
 * its own, by a contig's place in the merged dictionary, and each input is asked only for the
 * intervals that end within its own contig of that name:
 *   - c12 and d23 share chr2, where a tie is decided by the mate's index in each input's own
 *     dictionary;
 *   - short has a shorter chr1 than c12;
 *   - d31 has chr3 before chr1, which c123 has the other way round;
 *   - stray holds a read with no contig whose mate has one, which that comparator places there.
 * And inputs in no common order, whose records come in an order of the Java machine's own, so they
 * are only counted; SO:unknown has no comparator, whatever word stands for it.
 *
 * Output:
 *
 *     sam\t<name>=<an input's SAM text, escaped>
 *     out\t<label>=<the output's SAM text, the dump's directory as <dir>, escaped>
 *     count\t<label>\t<CountReads' answer>
 *     error\t<label>\t<exception class>:<message, the dump's directory as <dir>>
 *
 * Usage: MultiInputReadsDump
 */

import org.broadinstitute.hellbender.tools.ClipReads;
import org.broadinstitute.hellbender.tools.CountReads;

import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;

import java.io.ByteArrayOutputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

public class MultiInputReadsDump {

    static final String READ = "\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII";

    public static void main(final String[] args) throws Exception {
        final Path dir = Path.of("multi-input-reads-dump").toAbsolutePath();
        PrintReadsDump.emptyDirectory(dir);
        Files.createDirectories(dir);
        System.out.println("# MultiInputReadsDump: more than one --input on a read walker");

        final String a = "@HD\tVN:1.6\tSO:coordinate\n"
                + "@SQ\tSN:chr1\tLN:1000\n"
                + "@RG\tID:rg1\tSM:tumor\tLB:l1\n"
                + "@RG\tID:rg2\tSM:tumor\tLB:l2\n"
                + "@PG\tID:bwa\tPN:bwa\tVN:1\n"
                + "@CO\tfirst input\n"
                + "b1\t0\tchr1\t100\t60" + READ + "\tRG:Z:rg1\tPG:Z:bwa\n"
                + "a2\t0\tchr1\t150\t60" + READ + "\tRG:Z:rg2\n"
                + "a3\t16\tchr1\t200\t60" + READ + "\tRG:Z:rg1\n"
                + "same\t0\tchr1\t400\t60" + READ + "\tRG:Z:rg1\n"
                + "a5\t0\tchr1\t500\t60" + READ + "\tRG:Z:rg2\tPG:Z:bwa\n"
                + "ua\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:rg1\n";
        final String b = "@HD\tVN:1.6\tSO:coordinate\n"
                + "@SQ\tSN:chr1\tLN:1000\n"
                + "@RG\tID:rg1\tSM:normal\tLB:l3\n"
                + "@RG\tID:rg2\tSM:tumor\tLB:l2\n"
                + "@PG\tID:bwa\tPN:bwa\tVN:2\n"
                + "@PG\tID:md\tPN:md\tPP:bwa\n"
                + "@CO\tsecond input\n"
                + "a1\t0\tchr1\t100\t60" + READ + "\tRG:Z:rg1\tPG:Z:md\n"
                + "b2\t16\tchr1\t150\t60" + READ + "\tRG:Z:rg2\n"
                + "b3\t0\tchr1\t250\t60" + READ + "\tRG:Z:rg9\n"
                + "same\t0\tchr1\t400\t60" + READ + "\tRG:Z:rg2\n"
                + "b5\t0\tchr1\t500\t60" + READ + "\tRG:Z:rg1\tPG:Z:bwa\n"
                + "ub\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:rg1\n";
        final String orphan = "@HD\tVN:1.6\tSO:coordinate\n"
                + "@SQ\tSN:chr1\tLN:1000\n"
                + "@RG\tID:rg5\tSM:other\n"
                + "@PG\tID:x\tPN:x\tPP:nothing\n"
                + "c1\t0\tchr1\t120\t60" + READ + "\tRG:Z:rg5\n";
        final Path bamA = bam(dir, "a", a);
        final Path bamB = bam(dir, "b", b);
        final Path bamOrphan = bam(dir, "orphan", orphan);

        clip(dir, "ab", List.of(bamA, bamB), List.of());
        clip(dir, "ba", List.of(bamB, bamA), List.of());
        clip(dir, "ab-interval", List.of(bamA, bamB), List.of("-L", "chr1:150-420"));
        clip(dir, "orphan", List.of(bamA, bamOrphan), List.of());
        count(dir, "ab", List.of(bamA, bamB), List.of());
        count(dir, "ab-interval", List.of(bamA, bamB), List.of("-L", "chr1:150-420"));

        final String group = "@RG\tID:g\tSM:s\n";
        final String chr1 = "@SQ\tSN:chr1\tLN:1000\n";
        final String chr2 = "@SQ\tSN:chr2\tLN:800\n";
        final String chr3 = "@SQ\tSN:chr3\tLN:600\n";
        final String sorted = "@HD\tVN:1.6\tSO:coordinate\n";
        final Path c12 = bam(dir, "c12", sorted + chr1 + chr2 + group
                + read("c1", 0, "chr1", 100, "*", 0) + read("c2", 65, "chr1", 300, "chr2", 200)
                + read("tie", 65, "chr2", 200, "chr1", 50) + read("c3", 16, "chr2", 250, "*", 0)
                + read("uc", 4, "*", 0, "*", 0));
        final Path d23 = bam(dir, "d23", sorted + chr2 + chr3 + group
                + read("d1", 0, "chr2", 100, "*", 0) + read("tie", 65, "chr2", 200, "chr3", 50)
                + read("d2", 65, "chr3", 40, "chr2", 100) + read("ud", 4, "*", 0, "*", 0));
        final Path c123 = bam(dir, "c123", sorted + chr1 + chr2 + chr3 + group
                + read("e1", 0, "chr1", 100, "*", 0) + read("e2", 0, "chr3", 100, "*", 0));
        final Path d31 = bam(dir, "d31", sorted + chr3 + chr1 + group + read("f1", 0, "chr3", 90, "*", 0));
        final Path shorter = bam(dir, "short", sorted + "@SQ\tSN:chr1\tLN:450\n" + group
                + read("s1", 0, "chr1", 110, "*", 0) + read("s2", 0, "chr1", 310, "*", 0));
        final Path stray = bam(dir, "stray", sorted + chr2 + group
                + read("g1", 0, "chr2", 300, "*", 0) + read("astray", 69, "*", 0, "chr2", 220));
        clip(dir, "contigs", List.of(c12, d23), List.of());
        clip(dir, "contigs-swapped", List.of(d23, c12), List.of());
        clip(dir, "contigs-three", List.of(d23, c123, c12), List.of());
        clip(dir, "contigs-interval", List.of(c12, d23), List.of("-L", "chr2:190-260", "-L", "chr3:1-45"));
        clip(dir, "contigs-unmapped", List.of(c12, d23), List.of("-L", "chr3", "-L", "unmapped"));
        clip(dir, "contigs-order", List.of(c123, d31), List.of());
        clip(dir, "lengths", List.of(c12, shorter), List.of());
        clip(dir, "lengths-interval", List.of(c12, shorter), List.of("-L", "chr1:290-460"));
        clip(dir, "stray", List.of(c12, stray), List.of());
        count(dir, "stray", List.of(c12, stray), List.of());

        final Path unsorted = bam(dir, "unsorted", "@HD\tVN:1.6\tSO:unsorted\n" + chr1 + chr2 + chr3 + group
                + read("h1", 0, "chr3", 90, "*", 0) + read("h2", 0, "chr1", 90, "*", 0));
        final Path unknown = bam(dir, "unknown", "@HD\tVN:1.6\tSO:unknown\n" + chr1 + chr2 + chr3 + group
                + read("i1", 0, "chr1", 90, "*", 0));
        final Path word = bam(dir, "word", "@HD\tVN:1.6\tSO:sorted\n" + chr1 + chr2 + chr3 + group
                + read("j1", 0, "chr1", 90, "*", 0));
        count(dir, "unsorted", List.of(c123, unsorted), List.of());
        count(dir, "unsorted-unknown", List.of(unsorted, unknown), List.of());
        count(dir, "unknown", List.of(unknown, unknown), List.of());
        count(dir, "unknown-word", List.of(unknown, word), List.of());
    }

    static String read(final String name, final int flag, final String contig, final int start,
            final String mate, final int mateStart) {
        return name + "\t" + flag + "\t" + contig + "\t" + start + "\t" + (contig.equals("*") ? 0 : 60) + "\t"
                + (contig.equals("*") ? "*" : "10M") + "\t" + mate + "\t" + mateStart
                + "\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:g\n";
    }

    static Path bam(final Path dir, final String name, final String sam) throws Exception {
        System.out.printf("sam\t%s=%s%n", name, ReferenceQueryDump.escape(sam));
        final Path samPath = Mutect2MitochondriaDump.writeSam(dir, name + ".sam", sam);
        final Path bam = dir.resolve(name + ".bam");
        try (SamReader reader = SamReaderFactory.makeDefault()
                     .validationStringency(htsjdk.samtools.ValidationStringency.SILENT).open(samPath);
             SAMFileWriter writer = new SAMFileWriterFactory().setCreateIndex(true)
                     .makeBAMWriter(reader.getFileHeader(), true, bam)) {
            for (final SAMRecord record : reader) {
                writer.addAlignment(record);
            }
        }
        return bam;
    }

    static List<String> inputs(final List<Path> bams) {
        final List<String> argv = new ArrayList<>();
        for (final Path bam : bams) {
            argv.add("-I");
            argv.add(bam.toString());
        }
        return argv;
    }

    static void error(final Path dir, final String label, final Throwable e) {
        Throwable cause = e;
        while (cause.getCause() != null) {
            cause = cause.getCause();
        }
        System.out.printf("error\t%s\t%s:%s%n", label, cause.getClass().getName(),
                ReferenceQueryDump.escape(String.valueOf(cause.getMessage()).replace(dir.toString(), "<dir>")));
    }

    static void clip(final Path dir, final String label, final List<Path> bams, final List<String> extra)
            throws Exception {
        final Path out = dir.resolve("out-" + label + ".bam");
        final List<String> argv = inputs(bams);
        argv.addAll(List.of("-O", out.toString()));
        argv.addAll(extra);
        try {
            new ClipReads().instanceMain(argv.toArray(new String[0]));
        } catch (final Exception | AssertionError e) {
            error(dir, label, e);
            return;
        }
        final ByteArrayOutputStream text = new ByteArrayOutputStream();
        try (SamReader reader = SamReaderFactory.makeDefault().open(out);
             SAMFileWriter writer = new SAMFileWriterFactory().makeSAMWriter(reader.getFileHeader(), true, text)) {
            for (final SAMRecord record : reader) {
                writer.addAlignment(record);
            }
        }
        System.out.printf("out\t%s=%s%n", label,
                ReferenceQueryDump.escape(text.toString().replace(dir.toString(), "<dir>")));
    }

    static void count(final Path dir, final String label, final List<Path> bams, final List<String> extra) {
        final List<String> argv = inputs(bams);
        argv.addAll(extra);
        try {
            final Object n = new CountReads().instanceMain(argv.toArray(new String[0]));
            System.out.printf("count\t%s\t%s%n", label, n);
        } catch (final Exception | AssertionError e) {
            error(dir, label, e);
        }
    }
}
