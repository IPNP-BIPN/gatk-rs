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
 * merger refuses. PrintReads and ApplyBQSR take the same two inputs: their own writers over the
 * merged header and records (ApplyBQSR's table, ApplyBqsrDump's, names the merged read groups).
 *
 * And one --read-index that belongs to ANOTHER BAM, through HaplotypeCaller: the two BAMs share
 * their header, so the other's chunks land in this one's record block, and the chr2 shard's seek
 * lands inside this one's first record, in its qualities, whose four bytes read as a length of 296
 * with fewer left in the file. htsjdk's BinaryCodec refuses that read with RuntimeEOFException. The
 * files it ran on are printed whole, so the port reads the same bytes. CollectAllelicCounts over
 * the two inputs, whose merged read groups name two samples, is refused by MetadataUtils. And a
 * .cram among several inputs with no reference is refused before any of them is opened.
 *
 * VariantAnnotator annotates two sites from the merged reads. A coordinate and a queryname input
 * merge to SO:unsorted, which PostProcessReadsForRSEM and TransferReadTags refuse by the header,
 * and SplitReads refuses any second input.
 *
 * Output:
 *
 *     sam\t<name>=<an input's SAM text, escaped>
 *     vcf\t<name>=<a VCF VariantAnnotator reads, escaped>
 *     out\t<label>=<the output's SAM or VCF text, the dump's directory as <dir>, escaped>
 *     count\t<label>\t<CountReads' answer>
 *     recal\t<name>=<the recalibration table ApplyBQSR reads, escaped>
 *     file\t<name>=<a file the foreign-index case reads, base64>
 *     error\t<label>\t<exception class>:<message, the dump's directory as <dir>>
 *
 * Usage: MultiInputReadsDump
 */

import org.broadinstitute.hellbender.tools.ClipReads;
import org.broadinstitute.hellbender.tools.CountReads;
import org.broadinstitute.hellbender.tools.PrintReads;
import org.broadinstitute.hellbender.tools.SplitReads;
import org.broadinstitute.hellbender.tools.copynumber.CollectAllelicCounts;
import org.broadinstitute.hellbender.tools.walkers.annotator.VariantAnnotator;
import org.broadinstitute.hellbender.tools.walkers.bqsr.ApplyBQSR;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCaller;
import org.broadinstitute.hellbender.tools.walkers.qc.PostProcessReadsForRSEM;
import org.broadinstitute.hellbender.tools.walkers.qc.TransferReadTags;

import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;

import java.io.ByteArrayOutputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Base64;
import java.util.List;
import java.util.Random;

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

        // PrintReads and ApplyBQSR over the same merge, written by their own writers.
        write(dir, "print-ab", new PrintReads(), List.of(bamA, bamB), List.of());
        write(dir, "print-ab-interval", new PrintReads(), List.of(bamA, bamB), List.of("-L", "chr1:150-420"));
        final Path recal = dir.resolve("recal.table");
        ApplyBqsrDump.writeRecalTable(recal, List.of("rg1", "rg1.1", "rg2"));
        System.out.printf("recal\t%s=%s%n", "recal.table", ReferenceQueryDump.escape(Files.readString(recal)));
        write(dir, "bqsr-ab", new ApplyBQSR(), List.of(bamA, bamB), List.of("--bqsr-recal-file", recal.toString()));

        foreignIndex(dir);
        allelic(dir, "allelic-ab", List.of(bamA, bamB));
        // A .cram among the inputs and no reference: makeSamReaderFactory refuses by the names
        // alone, before any input is opened, so a CRAM that is not there is not what is refused.
        write(dir, "print-cram-no-reference", new PrintReads(), List.of(bamA, dir.resolve("absent.cram")), List.of());

        annotate(dir, "va-ab", List.of(bamA, bamB));
        // A coordinate and a queryname input merge to SO:unsorted, which each of these refuses in
        // onTraversalStart before a record is read; SplitReads refuses any second input there.
        final Path bamQ = bam(dir, "q", "@HD\tVN:1.6\tSO:queryname\n"
                + "@SQ\tSN:chr1\tLN:1000\n"
                + "@RG\tID:rgq\tSM:tumor\n"
                + "q1\t0\tchr1\t300\t60" + READ + "\tRG:Z:rgq\n");
        refusal(dir, "rsem-aq", new PostProcessReadsForRSEM(), List.of(bamA, bamQ),
                List.of("-O", dir.resolve("out-rsem-aq.bam").toString()));
        refusal(dir, "transfer-aq", new TransferReadTags(), List.of(bamA, bamQ),
                List.of("-O", dir.resolve("out-transfer-aq.bam").toString(),
                        "--unmapped-sam", bamA.toString(), "--read-tags", "RG"));
        refusal(dir, "split-ab", new SplitReads(), List.of(bamA, bamB), List.of("-O", dir.toString()));
        refusal(dir, "split-aq", new SplitReads(), List.of(bamA, bamQ), List.of("-O", dir.toString()));
    }

    /**
     * VariantAnnotator over the two merged inputs: its reads context queries the merge, so the
     * normal sample's reads are those of the second input's rg1, renamed rg1.1.
     */
    static void annotate(final Path dir, final String label, final List<Path> bams) throws Exception {
        final String vcf = "##fileformat=VCFv4.2\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "##contig=<ID=chr1,length=1000>\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tnormal\ttumor\n"
                + "chr1\t105\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\t0/1\n"
                + "chr1\t405\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\t0/1\n";
        System.out.printf("vcf\t%s=%s%n", label, ReferenceQueryDump.escape(vcf));
        final Path variants = dir.resolve(label + ".vcf");
        Files.writeString(variants, vcf);
        final Path out = dir.resolve("out-" + label + ".vcf");
        final List<String> argv = inputs(bams);
        argv.addAll(List.of("-V", variants.toString(), "-O", out.toString(),
                "-A", "Coverage", "-A", "DepthPerAlleleBySample"));
        try {
            new VariantAnnotator().instanceMain(argv.toArray(new String[0]));
        } catch (final Exception | AssertionError e) {
            error(dir, label, e);
            return;
        }
        System.out.printf("out\t%s=%s%n", label,
                ReferenceQueryDump.escape(Files.readString(out).replace(dir.toString(), "<dir>")));
    }

    /** A tool over the inputs that is expected to refuse them. */
    static void refusal(final Path dir, final String label,
                        final org.broadinstitute.hellbender.cmdline.CommandLineProgram tool,
                        final List<Path> bams, final List<String> extra) {
        final List<String> argv = inputs(bams);
        argv.addAll(extra);
        try {
            tool.instanceMain(argv.toArray(new String[0]));
            System.out.printf("out\t%s=%s%n", label, "no refusal");
        } catch (final Exception | AssertionError e) {
            error(dir, label, e);
        }
    }

    /**
     * HaplotypeCaller over one BAM with the index of another that has the same header: the chr1
     * shard reads this BAM's only chr1 read from the other's chunk, which starts where both
     * BAMs' records do, and the chr2 shard seeks to where the other's chr2 read starts, which here
     * is inside the first record's qualities.
     */
    static void foreignIndex(final Path dir) throws Exception {
        final String header = "@HD\tVN:1.6\tSO:coordinate\n"
                + "@SQ\tSN:chr1\tLN:1000\n"
                + "@SQ\tSN:chr2\tLN:1000\n"
                + "@RG\tID:rg1\tSM:s1\n";
        // Qualities 30 30 40 1 0 0 then 30s: bytes 65..68 of the record block are 40 1 0 0, 296.
        final String quals = "??I\"!!" + "?".repeat(34);
        final String bases = "ACGTACGTAC".repeat(4);
        final String own = header
                + "x1\t0\tchr1\t100\t60\t40M\t*\t0\t0\t" + bases + "\t" + quals + "\tRG:Z:rg1\n";
        final String other = header
                + "y1\t0\tchr1\t100\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:rg1\n"
                + "y2\t0\tchr2\t100\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:rg1\n";
        final Path ownBam = bam(dir, "own", own);
        bam(dir, "other", other);
        final Random random = new Random(20261203L);
        final StringBuilder fasta = new StringBuilder();
        for (final String contig : List.of("chr1", "chr2")) {
            fasta.append(">").append(contig).append("\n");
            for (int line = 0; line < 1000 / 50; line++) {
                for (int i = 0; i < 50; i++) {
                    fasta.append("ACGT".charAt(random.nextInt(4)));
                }
                fasta.append("\n");
            }
        }
        final Path reference = dir.resolve("reference.fasta");
        Files.writeString(reference, fasta.toString());
        htsjdk.samtools.reference.FastaSequenceIndexCreator.create(reference, true);
        Files.writeString(dir.resolve("reference.dict"),
                "@HD\tVN:1.6\n" + header.substring(header.indexOf("@SQ"), header.indexOf("@RG")));
        for (final String name : List.of("own.bam", "other.bai", "reference.fasta", "reference.fasta.fai", "reference.dict")) {
            System.out.printf("file\t%s=%s%n", name, Base64.getEncoder().encodeToString(Files.readAllBytes(dir.resolve(name))));
        }
        final List<String> argv = new ArrayList<>(List.of(
                "-I", ownBam.toString(), "--read-index", dir.resolve("other.bai").toString(),
                "-R", reference.toString(), "-O", dir.resolve("foreign.vcf").toString()));
        try {
            new HaplotypeCaller().instanceMain(argv.toArray(new String[0]));
            System.out.printf("out\t%s=%s%n", "hc-foreign-index", "no refusal");
        } catch (final Exception | AssertionError e) {
            error(dir, "hc-foreign-index", e);
        }
    }

    /**
     * CollectAllelicCounts over the two merged inputs, against foreignIndex's reference: its
     * onTraversalStart asks MetadataUtils for THE sample, and the merged read groups name two.
     */
    static void allelic(final Path dir, final String label, final List<Path> bams) {
        final List<String> argv = inputs(bams);
        argv.addAll(List.of("-R", dir.resolve("reference.fasta").toString(), "-L", "chr1:100-200",
                "-O", dir.resolve("out-" + label + ".tsv").toString()));
        try {
            new CollectAllelicCounts().instanceMain(argv.toArray(new String[0]));
            System.out.printf("out\t%s=%s%n", label, "no refusal");
        } catch (final Exception | AssertionError e) {
            error(dir, label, e);
        }
    }

    /** A tool that writes reads, over the inputs, and its output as SAM text. */
    static void write(final Path dir, final String label,
                      final org.broadinstitute.hellbender.cmdline.CommandLineProgram tool,
                      final List<Path> bams, final List<String> extra) throws Exception {
        final Path out = dir.resolve("out-" + label + ".bam");
        final List<String> argv = inputs(bams);
        argv.addAll(List.of("-O", out.toString()));
        argv.addAll(extra);
        try {
            tool.instanceMain(argv.toArray(new String[0]));
        } catch (final Exception | AssertionError e) {
            error(dir, label, e);
            return;
        }
        printSam(dir, label, out);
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
        printSam(dir, label, out);
    }

    /** An output BAM as SAM text, the dump's directory as <dir>. */
    static void printSam(final Path dir, final String label, final Path out) throws Exception {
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
