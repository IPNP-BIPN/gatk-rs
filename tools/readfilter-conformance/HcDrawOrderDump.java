/*
 * HaplotypeCaller's draws from the generator, in the order the reference makes them.
 *
 * GATK keeps one java.util.Random per JVM, which two things in HaplotypeCaller draw from: the
 * positional downsampler, once per read past the fiftieth at a start, and QualByDepth, once per
 * site whose QD is above 35. The downsampler draws when the traversal pulls a start's reads, lazily,
 * so its draws fall between the QD draws of the regions called before that start and after it.
 *
 * One sample over one random contig: a homozygous SNP every 150 bases, called at a QD above 35, so
 * each draws; and nine stacks of fifty-six to seventy reads at one start, three of them alternately
 * with and without a heterozygous SNP fifty bases in, so which reads the downsampler keeps moves
 * that SNP's depths. One read starts every two bases, alternating strand, except before four of the
 * stacks, where one read is left in the 88 bases before the stack.
 *
 * Three runs, in this order and in ONE JVM, the generator never reset: the whole contig; two
 * intervals with a stack in the gap between them; and one interval with a stack in the padding
 * after it, whose draws come once the loci run out.
 *
 * Output:
 *
 *     fasta\t<contig>=<the contig's bases>
 *     sam\tinput=<the SAM text the BAM was written from, escaped>
 *     out\t<label>=<the output VCF from its #CHROM line on, escaped>
 *     error\t<label>\t<exception class>:<message>
 *
 * Usage: HcDrawOrderDump
 */

import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCaller;

import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Random;
import java.util.Set;

public class HcDrawOrderDump {

    static final int READ_LENGTH = 100;
    static final String CONTIG = "chr1";
    static final int LENGTH = 4000;
    /** The homozygous SNPs. */
    static final int[] HOM = java.util.stream.IntStream.iterate(150, p -> p <= 3750, p -> p + 150).toArray();
    /**
     * The stacks: their start, how many reads, whether half carry a het SNP fifty bases in, and
     * whether the reads starting in the 88 bases before it are thinned to one, about 41 bases
     * before it. Their starts fall at different offsets from the SNPs before them, so the regions
     * ready just before a stack's draws are in turn active and inactive; the thinning puts the two
     * reads before a stack far apart, and its draws come once the first of them is taken in.
     */
    static final int[][] STACKS = {{520, 70, 1, 0}, {1000, 56, 0, 1}, {1240, 60, 0, 0},
            {1585, 64, 1, 0}, {1870, 58, 0, 1}, {2215, 62, 0, 1}, {2630, 66, 1, 0},
            {2990, 57, 0, 1}, {3330, 61, 0, 0}};

    public static void main(final String[] args) throws Exception {
        final Path dir = Path.of("hc-draw-order-dump").toAbsolutePath();
        PrintReadsDump.emptyDirectory(dir);
        Files.createDirectories(dir);

        System.out.println("# HcDrawOrderDump: HaplotypeCaller's draws in the reference's order");

        final Random random = new Random(20261217L);
        final StringBuilder bases = new StringBuilder();
        for (int i = 0; i < LENGTH; i++) {
            bases.append("ACGT".charAt(random.nextInt(4)));
        }
        final String reference = bases.toString();
        System.out.printf("fasta\t%s=%s%n", CONTIG, reference);
        final Path fasta = writeReference(dir, reference);

        final String sam = sam(reference);
        final Path samPath = dir.resolve("input.sam");
        Files.writeString(samPath, sam, StandardCharsets.UTF_8);
        final Path bam = dir.resolve("input.bam");
        try (SamReader reader = SamReaderFactory.makeDefault().open(samPath);
             SAMFileWriter writer = new SAMFileWriterFactory().setCreateIndex(true)
                     .makeBAMWriter(reader.getFileHeader(), true, bam)) {
            for (final SAMRecord record : reader) {
                writer.addAlignment(record);
            }
        }
        System.out.printf("sam\tinput=%s%n", ReferenceQueryDump.escape(sam));

        run(dir, "default", bam, fasta, List.of());
        // The 1585 stack in the gap between two intervals, then the 3330 stack in the padding
        // after the last interval: its draws are made once the loci run out.
        run(dir, "gap", bam, fasta, List.of("-L", "chr1:1-1500", "-L", "chr1:1700-4000"));
        run(dir, "tail", bam, fasta, List.of("-L", "chr1:1-3300"));
    }

    static char other(final char base) {
        return "CGTA".charAt("ACGT".indexOf(base));
    }

    /** The read at start, with the hom SNPs and, when given, the het SNP at het. */
    static String read(final String reference, final int start, final int het) {
        final Set<Integer> snps = new HashSet<>();
        for (final int position : HOM) {
            snps.add(position);
        }
        snps.add(het);
        final StringBuilder out = new StringBuilder();
        for (int position = start; position < start + READ_LENGTH; position++) {
            final char base = reference.charAt(position - 1);
            out.append(snps.contains(position) ? other(base) : base);
        }
        return out.toString();
    }

    static String quals(final int count) {
        final StringBuilder out = new StringBuilder();
        for (int i = 0; i < READ_LENGTH; i++) {
            out.append((char) (33 + 30 + (count * 7 + i) % 11));
        }
        return out.toString();
    }

    static String sam(final String reference) {
        final List<String[]> rows = new ArrayList<>();
        int count = 0;
        for (int start = 1; start + READ_LENGTH - 1 <= LENGTH; start += 2, count++) {
            if (thinned(start)) {
                continue;
            }
            rows.add(row(start, "r" + count, count % 2 == 0 ? 0 : 16, read(reference, start, -1), count));
        }
        for (final int[] stack : STACKS) {
            for (int i = 0; i < stack[1]; i++, count++) {
                final String bases = read(reference, stack[0], stack[2] == 1 && i % 2 == 0 ? stack[0] + 50 : -1);
                rows.add(row(stack[0], "s" + stack[0] + "_" + i, i % 3 == 0 ? 16 : 0, bases, count));
            }
        }
        rows.sort((a, b) -> Integer.compare(Integer.parseInt(a[0]), Integer.parseInt(b[0])));
        final StringBuilder out = new StringBuilder();
        out.append("@HD\tVN:1.6\tSO:coordinate\n");
        out.append("@SQ\tSN:").append(CONTIG).append("\tLN:").append(LENGTH).append("\n");
        out.append("@RG\tID:rg1\tSM:s1\n");
        for (final String[] row : rows) {
            out.append(row[1]).append("\n");
        }
        return out.toString();
    }

    static boolean thinned(final int start) {
        for (final int[] stack : STACKS) {
            if (stack[3] == 1 && start >= stack[0] - 88 && start < stack[0] && start != (stack[0] - 41 | 1)) {
                return true;
            }
        }
        return false;
    }

    static String[] row(final int start, final String name, final int flag, final String bases,
                        final int count) {
        return new String[]{String.valueOf(start), name + "\t" + flag + "\t" + CONTIG + "\t" + start
                + "\t60\t" + READ_LENGTH + "M\t*\t0\t0\t" + bases + "\t" + quals(count) + "\tRG:Z:rg1"};
    }

    static Path writeReference(final Path dir, final String reference) throws Exception {
        final Path fasta = dir.resolve("reference.fasta");
        final StringBuilder bases = new StringBuilder();
        bases.append(">").append(CONTIG).append("\n");
        for (int i = 0; i < LENGTH; i += 60) {
            bases.append(reference, i, Math.min(i + 60, LENGTH)).append("\n");
        }
        Files.writeString(fasta, bases.toString(), StandardCharsets.UTF_8);
        htsjdk.samtools.reference.FastaSequenceIndexCreator.create(fasta, true);
        final htsjdk.samtools.SAMFileHeader header = new htsjdk.samtools.SAMFileHeader();
        header.setSequenceDictionary(new htsjdk.samtools.SAMSequenceDictionary(
                List.of(new htsjdk.samtools.SAMSequenceRecord(CONTIG, LENGTH))));
        try (final java.io.Writer writer = Files.newBufferedWriter(dir.resolve("reference.dict"))) {
            new htsjdk.samtools.SAMTextHeaderCodec().encode(writer, header);
        }
        return fasta;
    }

    static void run(final Path dir, final String label, final Path bam, final Path fasta,
                    final List<String> extra) throws Exception {
        final Path out = dir.resolve("out-" + label + ".vcf");
        final List<String> argv = new ArrayList<>(List.of(
                "-I", bam.toString(),
                "-O", out.toString(),
                "-R", fasta.toString()));
        argv.addAll(extra);
        try {
            new HaplotypeCaller().instanceMain(argv.toArray(new String[0]));
        } catch (final Exception | AssertionError e) {
            Throwable cause = e;
            while (cause.getCause() != null) {
                cause = cause.getCause();
            }
            System.out.printf("error\t%s\t%s:%s%n", label, cause.getClass().getName(),
                    ReferenceQueryDump.escape(String.valueOf(cause.getMessage()).replace(dir.toString(), "<dir>")));
            return;
        }
        final StringBuilder body = new StringBuilder();
        boolean inBody = false;
        for (final String line : Files.readAllLines(out)) {
            inBody |= line.startsWith("#CHROM");
            if (inBody && !line.isEmpty()) {
                body.append(line).append("\n");
            }
        }
        System.out.printf("out\t%s=%s%n", label, ReferenceQueryDump.escape(body.toString()));
    }
}
