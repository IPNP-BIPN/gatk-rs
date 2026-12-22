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
