/*
 * What HaplotypeCallerSpark and ReadsPipelineSpark write of a BAM that Spark reads in several partitions.
 *
 * With -ERC GVCF, VariantsSparkSink folds the hom-ref blocks of each partition of the calls apart, in a
 * GVCFBlockCombiningIterator of its own; the callers ask it for no sort. So a block ends where a partition
 * does, and the next one does not know how far the last call of the one before it reached.
 *
 * Rows:
 *   file <name>=<base64>
 *   run <label>\t<argv, tab-separated, escaped>
 *   line <label>\t<a line of the VCF past its header, escaped>
 *   header <label>\t<number of header lines that are no command line>
 *   error <label>\t<class:message, escaped>
 *
 * Usage: SparkCallerPartitionsDump
 */
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMReadGroupRecord;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import org.broadinstitute.hellbender.Main;

import java.io.BufferedReader;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Base64;
import java.util.Comparator;
import java.util.List;
import java.util.Random;
import java.util.zip.GZIPInputStream;

public class SparkCallerPartitionsDump {

    static final Path DIR = Path.of("spark-caller-partitions-dump");
    static final String[] NAMES = {"chr1", "chr2", "chr3"};
    static final int[] LENGTHS = {24000, 9000, 600};
    static final int READ = 100;
    static final Random RANDOM = new Random(29);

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

        final String[][] modes = {{"fast"}, {"strict", "--strict"}, {"shuffle", "--shuffle"},
                {"strict-shuffle", "--strict", "--shuffle"}};
        final String[] sizes = {"0", "150000", "100000", "60000", "35000", "20000"};
        for (final String[] mode : modes) {
            for (final String size : sizes) {
                caller(mode[0] + "-" + size, "out.g.vcf", size, with(mode, "-ERC", "GVCF"));
            }
        }
        final String size = "35000";
        for (final String[] mode : new String[][] {modes[0], modes[1]}) {
            final String of = mode[0] + "-";
            // What cuts nothing: no blocks.
            caller(of + "vcf", "out.vcf", size, with(mode));
            caller(of + "bp", "out.g.vcf", size, with(mode, "-ERC", "BP_RESOLUTION"));
            caller(of + "bands", "out.g.vcf", size, with(mode, "-ERC", "GVCF", "-GQB", "10", "-GQB", "50"));
            caller(of + "gz", "out.g.vcf.gz", size, with(mode, "-ERC", "GVCF"));
            caller(of + "triploid", "out.g.vcf", size, with(mode, "-ERC", "GVCF", "-ploidy", "3"));
            // Partitions that keep no read.
            caller(of + "one-interval", "out.g.vcf", size, with(mode, "-ERC", "GVCF", "-L", "chr1:9000-12000"));
            caller(of + "intervals", "out.g.vcf", size,
                    with(mode, "-ERC", "GVCF", "-L", "chr1:500-3000", "-L", "chr2:4000-7000", "-L", "chr3"));
            caller(of + "empty-interval", "out.g.vcf", size, with(mode, "-ERC", "GVCF", "-L", "chr3"));
            caller(of + "shards", "out.g.vcf", size, with(mode, "-ERC", "GVCF", "--read-shard-size", "1000"));
            caller(of + "no-padding", "out.g.vcf", size, with(mode, "-ERC", "GVCF", "--read-shard-padding", "0"));
            caller(of + "wide-regions", "out.g.vcf", size,
                    with(mode, "-ERC", "GVCF", "--assembly-region-padding", "400"));
            caller(of + "filter", "out.g.vcf", size,
                    with(mode, "-ERC", "GVCF", "-RF", "ReadNameReadFilter", "--read-name", "r1"));
            caller(of + "nio", "out.g.vcf", size, with(mode, "-ERC", "GVCF", "--use-nio"));
            caller(of + "reducers", "out.g.vcf", size, with(mode, "-ERC", "GVCF", "--num-reducers", "2"));
        }
        for (final String[] mode : new String[][] {modes[0], modes[1]}) {
            for (final String one : new String[] {"0", "100000", "35000"}) {
                run("pipeline-" + mode[0] + "-" + one, "ReadsPipelineSpark", "out.g.vcf", one,
                        with(mode, "-ERC", "GVCF", "--known-sites", DIR.resolve("in/known.vcf").toString()));
            }
        }
        for (final String reducers : new String[] {"1", "3"}) {
            run("pipeline-reducers-" + reducers, "ReadsPipelineSpark", "out.g.vcf", "35000",
                    with(modes[0], "-ERC", "GVCF", "--known-sites", DIR.resolve("in/known.vcf").toString(),
                            "--num-reducers", reducers));
        }
        debugFiles();
    }

    /** The files each engine opens and none closes, in one partition: what the last one flushed. */
    static void debugFiles() throws Exception {
        final String[] pileups = {"--pileup-detection", "true", "--use-pdhmm", "true"};
        for (final String bam : new String[] {"reads.bam", "dense.bam"}) {
            reads = bam;
            for (final String[] mode : new String[][] {{"fast"}, {"strict", "--strict"}, {"shuffle", "--shuffle"}}) {
                for (final String interval : new String[] {"chr1:1-3000", "chr1:15100-15200", "chr1"}) {
                    if (interval.equals("chr1") && !bam.equals("dense.bam")) {
                        continue;
                    }
                    final String of = "debug-" + bam.charAt(0) + "-" + mode[0] + "-" + interval.replace(':', '-') + "-";
                    debug(of + "all", "state.txt", with(mode, "-L", interval), "--debug-assembly-region-state",
                            "--debug-genotyper-output", "--pair-hmm-results-file", "--alm-path",
                            "--haplotype-debug-histogram-output");
                    debug(of + "variants", "variants.vcf", with(mode, "-L", interval), "--debug-assembly-variants-out");
                    debug(of + "variants-gz", "variants.vcf.gz", with(mode, "-L", interval, "-ERC", "GVCF"),
                            "--debug-assembly-variants-out");
                    debug(of + "pdhmm", "pdhmm.txt", with(mode, with(new String[] {"", "-L", interval}, pileups)),
                            "--pdhmm-results-file");
                    debug(of + "graph", "graph.txt", with(mode, "-L", interval), "--graph-output");
                }
            }
        }
        reads = "reads.bam";
        final String[] known = {"--known-sites", DIR.resolve("in/known.vcf").toString()};
        tool = "ReadsPipelineSpark";
        debug("debug-pipeline-all", "state.txt", with(new String[] {"", "-L", "chr1:1-3000"}, known),
                "--debug-assembly-region-state", "--debug-genotyper-output", "--pair-hmm-results-file", "--alm-path",
                "--haplotype-debug-histogram-output");
        debug("debug-pipeline-variants", "variants.vcf", with(new String[] {"", "-L", "chr1:1-3000"}, known),
                "--debug-assembly-variants-out");
        // The bamout is written to and never closed: an empty file, but for what the writing refuses.
        reads = "dense.bam";
        debug("debug-pipeline-bamout", "bamout.bam", with(new String[] {"", "-L", "chr1:1-3000"}, known), "--bam-output");
        final String[] noReference = with(new String[] {"", "-L", "chr1", "--disable-optimizations"}, known);
        debug("debug-pipeline-bamout-no-reference", "bamout.bam", with(with(new String[] {"", ""}, noReference), pileups),
                "--bam-output");
        // Over all of chr1 the CPU's log10 decides which 128 haplotypes some regions keep (`calls-log10-cpu`).
        final String[] first = with(new String[] {"", "-L", "chr1:1-3000", "--disable-optimizations"}, known);
        debug("debug-pipeline-no-bamout", "state.txt", with(with(new String[] {"", ""}, first), pileups),
                "--debug-assembly-region-state");
        reads = "reads.bam";
        tool = "HaplotypeCallerSpark";
        debug("debug-interval", "state.txt", new String[] {"-L", "chr1:1-3000", "--alm-interval", "chr1:300-1200"},
                "--alm-path");
        // An engine that fails as it is built, and a region that does.
        debug("debug-bad-interval", "state.txt", new String[] {"-L", "chr1:1-3000", "--alm-interval", "chr1:x"},
                "--debug-assembly-region-state", "--alm-path");
    }

    static String reads = "reads.bam";
    static String tool = "HaplotypeCallerSpark";

    static void debug(final String label, final String name, final String[] rest, final String... files) throws Exception {
        final List<String> all = new ArrayList<>(Arrays.asList(rest));
        for (final String file : files) {
            all.add(file);
            all.add(DIR.resolve("out").resolve(label).resolve(files.length == 1 ? name : file.substring(2) + ".txt").toString());
        }
        run(label, tool, "out.vcf", "0", all.toArray(new String[0]));
    }

    /** What a run left beside its calls: each file's length and digest, identity hashes masked. */
    static void beside(final String label, final Path folder) throws Exception {
        try (final var files = Files.list(folder)) {
            for (final Path file : files.sorted().toList()) {
                final String name = file.getFileName().toString();
                if (name.startsWith("out.") || name.startsWith(".")) {
                    continue;
                }
                // A graph names each vertex by its identity hash, whose length differs too.
                final String named = Files.readString(file, StandardCharsets.ISO_8859_1)
                        .replaceAll("_id_\\d+_", "_id_").replaceAll("\\(\\d+\\) \"", "() \"");
                final String text = named
                        .replaceAll("\\bn\\d+\\b", "n").replaceAll("@[0-9a-f]{5,8}\\b", "@")
                        .replaceAll("(?m)^##GATKCommandLine.*\n", "");
                final byte[] digest = java.security.MessageDigest.getInstance("SHA-256")
                        .digest(text.getBytes(StandardCharsets.UTF_8));
                System.out.println("beside " + label + "\t" + name + "\t" + named.length() + "\t"
                        + java.util.HexFormat.of().formatHex(digest));
            }
        }
    }

    static String[] with(final String[] mode, final String... rest) {
        final List<String> all = new ArrayList<>(Arrays.asList(mode).subList(1, mode.length));
        all.addAll(Arrays.asList(rest));
        return all.toArray(new String[0]);
    }

    static void caller(final String label, final String output, final String size, final String[] rest)
            throws Exception {
        run(label, "HaplotypeCallerSpark", output, size, rest);
    }

    static void run(final String label, final String tool, final String output, final String size,
            final String[] rest) throws Exception {
        final Path folder = DIR.resolve("out").resolve(label);
        Files.createDirectories(folder);
        final Path vcf = folder.resolve(output);
        final List<String> argv = new ArrayList<>(List.of(tool, "-I", DIR.resolve("in/" + reads).toString(),
                "-R", DIR.resolve("in/ref.fasta").toString(), "-O", vcf.toString(),
                "--bam-partition-size", size));
        argv.addAll(Arrays.asList(rest));
        argv.addAll(List.of("--spark-master", "local[1]"));
        System.out.println("run " + label + "\t" + escape(String.join("\t", argv)));
        final var out = System.out;
        String failure = null;
        // One generator serves the JVM: each run starts as a fresh one does.
        org.broadinstitute.hellbender.utils.Utils.resetRandomGenerator();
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
        beside(label, folder);
        if (failure != null) {
            System.out.println("error " + label + "\t" + escape(failure));
            return;
        }
        int header = 0;
        try (final InputStream raw = Files.newInputStream(vcf);
                final BufferedReader lines = new BufferedReader(new InputStreamReader(
                        output.endsWith(".gz") ? new GZIPInputStream(raw) : raw, StandardCharsets.UTF_8))) {
            for (String line = lines.readLine(); line != null; line = lines.readLine()) {
                if (!line.startsWith("#")) {
                    System.out.println("line " + label + "\t" + escape(line));
                } else if (!line.startsWith("##GATKCommandLine")) {
                    header++;
                }
            }
        }
        System.out.println("header " + label + "\t" + header);
    }

    static String escape(final String text) {
        return text.replace("\\", "\\\\").replace("\t", "\\t").replace("\n", "\\n").replace("\r", "\\r");
    }

    /** Reads over two contigs of three, thin in places, so the calls of a partition vary in number. */
    static void fixture() throws Exception {
        final StringBuilder fasta = new StringBuilder();
        final StringBuilder index = new StringBuilder();
        final StringBuilder dictionary = new StringBuilder("@HD\tVN:1.6\n");
        final String[] contigs = new String[NAMES.length];
        final SAMFileHeader header = new SAMFileHeader();
        for (int c = 0; c < NAMES.length; c++) {
            contigs[c] = bases(LENGTHS[c]);
            fasta.append('>').append(NAMES[c]).append('\n');
            index.append(NAMES[c]).append('\t').append(LENGTHS[c]).append('\t').append(fasta.length())
                    .append("\t60\t61\n");
            for (int i = 0; i < LENGTHS[c]; i += 60) {
                fasta.append(contigs[c], i, Math.min(i + 60, LENGTHS[c])).append('\n');
            }
            dictionary.append("@SQ\tSN:").append(NAMES[c]).append("\tLN:").append(LENGTHS[c]).append('\n');
            header.getSequenceDictionary().addSequence(new SAMSequenceRecord(NAMES[c], LENGTHS[c]));
        }
        Files.writeString(DIR.resolve("in/ref.fasta"), fasta);
        Files.writeString(DIR.resolve("in/ref.fasta.fai"), index);
        Files.writeString(DIR.resolve("in/ref.dict"), dictionary);

        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg1");
        group.setSample("s1");
        group.setLibrary("lib1");
        group.setPlatform("ILLUMINA");
        header.addReadGroup(group);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final StringBuilder known = new StringBuilder("##fileformat=VCFv4.2\n");
        for (int c = 0; c < NAMES.length; c++) {
            known.append("##contig=<ID=").append(NAMES[c]).append(",length=").append(LENGTHS[c]).append(">\n");
        }
        known.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
        try (final SAMFileWriter writer = new SAMFileWriterFactory().setCreateIndex(true)
                .makeBAMWriter(header, false, DIR.resolve("in/reads.bam").toFile())) {
            for (int c = 0; c < 2; c++) {
                // The other haplotype: a SNP every 700 bases, a deletion of 30 every 3,000, an insertion
                // of 5 every 4,100. Position by position, what it has instead of the reference's base.
                final String[] other = new String[LENGTHS[c]];
                for (int i = 0; i < other.length; i++) {
                    other[i] = contigs[c].substring(i, i + 1);
                    if (i % 700 == 350) {
                        other[i] = "ACGT".substring(("ACGT".indexOf(other[i]) + 1) % 4, ("ACGT".indexOf(other[i]) + 1) % 4 + 1);
                        known.append(NAMES[c]).append('\t').append(i + 1).append("\t.\t")
                                .append(contigs[c].charAt(i)).append('\t').append(other[i]).append("\t50\t.\t.\n");
                    } else if (i % 3000 >= 1501 && i % 3000 < 1531) {
                        other[i] = "";
                    } else if (i % 4100 == 2050) {
                        other[i] += "GATTA";
                    }
                }
                int number = 0;
                for (int start = 0; start + 2 * READ < LENGTHS[c]; start += step(c, start)) {
                    read(writer, header, c, start, contigs[c], other, number++);
                }
            }
        }
        // A SNP every 40 bases, for more than the 300 events --debug-assembly-variants-out queues.
        try (final SAMFileWriter writer = new SAMFileWriterFactory().setCreateIndex(true)
                .makeBAMWriter(header, false, DIR.resolve("in/dense.bam").toFile())) {
            final String[] other = new String[LENGTHS[0]];
            for (int i = 0; i < other.length; i++) {
                final int base = "ACGT".indexOf(contigs[0].charAt(i));
                other[i] = i % 40 == 20 ? "ACGT".substring((base + 1) % 4, (base + 1) % 4 + 1) : contigs[0].substring(i, i + 1);
            }
            int number = 0;
            for (int start = 0; start + 2 * READ < LENGTHS[0]; start += 5 + RANDOM.nextInt(4)) {
                read(writer, header, 0, start, contigs[0], other, number++);
            }
        }
        Files.writeString(DIR.resolve("in/known.vcf"), known);
        ReferenceFilesDump.index(DIR.resolve("in/known.vcf"));
    }

    /** Thirty reads deep, but for a stretch of three and one of none. */
    static int step(final int contig, final int start) {
        if (contig == 0 && start >= 9000 && start < 15000) {
            return 30 + RANDOM.nextInt(8);
        }
        if (contig == 0 && start >= 15000 && start < 17000) {
            return 2100;
        }
        return 2 + RANDOM.nextInt(4);
    }

    static void read(final SAMFileWriter writer, final SAMFileHeader header, final int contig, final int start,
            final String reference, final String[] other, final int number) {
        final boolean varied = RANDOM.nextBoolean();
        final StringBuilder bases = new StringBuilder();
        final StringBuilder cigar = new StringBuilder();
        int run = 0;
        char kind = 'M';
        int at = start;
        while (bases.length() < READ) {
            final String here = varied ? other[at] : reference.substring(at, at + 1);
            if (here.isEmpty() && bases.length() == 0) {
                // A read does not start in a deletion.
                at++;
                continue;
            }
            final char next = here.isEmpty() ? 'D' : 'M';
            if (next != kind) {
                cigar.append(run).append(kind);
                run = 0;
                kind = next;
            }
            run++;
            bases.append(here, 0, Math.min(1, here.length()));
            if (here.length() > 1 && bases.length() + here.length() < READ) {
                cigar.append(run).append('M').append(here.length() - 1).append('I');
                bases.append(here, 1, here.length());
                run = 0;
            }
            at++;
        }
        cigar.append(run).append(kind);
        final SAMRecord record = new SAMRecord(header);
        record.setReadName("r" + contig + "_" + number);
        record.setReferenceIndex(contig);
        final int skipped = varied ? firstBase(other, start) : start;
        record.setAlignmentStart(skipped + 1);
        record.setMappingQuality(60);
        record.setReadNegativeStrandFlag(RANDOM.nextBoolean());
        record.setCigarString(cigar.toString());
        record.setReadString(bases.toString());
        final byte[] qualities = new byte[bases.length()];
        Arrays.fill(qualities, (byte) (25 + RANDOM.nextInt(12)));
        record.setBaseQualities(qualities);
        record.setAttribute("RG", "rg1");
        writer.addAlignment(record);
    }

    static int firstBase(final String[] other, final int start) {
        int at = start;
        while (other[at].isEmpty()) {
            at++;
        }
        return at;
    }

    static String bases(final int length) {
        final StringBuilder text = new StringBuilder();
        for (int i = 0; i < length; i++) {
            text.append("ACGT".charAt(RANDOM.nextInt(4)));
        }
        return text.toString();
    }
}
