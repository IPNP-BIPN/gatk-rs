/*
 * What the tools say of a damaged file that goes with their input: the index of a BAM, a CRAM or a VCF,
 * a recalibration table, DRAGstr parameters.
 *
 * Each of them is read by code of its own, which checks little of what it reads, so the same cut ends one
 * run with a message, another with an exception of the JVM and lets a third read on. Here every tool runs
 * over every damage of the file it reads.
 *
 * Rows:
 *   file <name>=<base64>                 a file of the run's folder
 *   copy <name>=<name of the file it is a copy of>
 *   tool <name>\t<kind of file> <its command line, {D} being the folder of the damage, {I} the inputs'>
 *        [&& a second one, which reads what the first left at {W}]
 *   run <tool> <damage>\t<ok, with the MD5 of what a text output holds | class:message | endless>
 *
 * Usage: SideFilesDump
 */
import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Base64;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;
import org.broadinstitute.hellbender.Main;
import org.broadinstitute.hellbender.engine.GATKPath;
import org.broadinstitute.hellbender.utils.Utils;
import org.broadinstitute.hellbender.utils.dragstr.DragstrParamUtils;
import org.broadinstitute.hellbender.utils.dragstr.DragstrParams;

public class SideFilesDump {

    static final Path DIR = Path.of("side-files-dump").toAbsolutePath();
    static final Path IN = DIR.resolve("in");
    static final Map<String, String> TOOLS = new LinkedHashMap<>();
    /** The file each kind damages, and the files it stands beside. */
    static final Map<String, List<String>> KINDS = new LinkedHashMap<>();

    static {
        KINDS.put("bai", List.of("reads.bam.bai", "reads.bam"));
        KINDS.put("csi", List.of("reads.bam.csi", "reads.bam"));
        KINDS.put("crai", List.of("reads.cram.crai", "reads.cram"));
        KINDS.put("tbi", List.of("sites.vcf.gz.tbi", "sites.vcf.gz"));
        KINDS.put("idx", List.of("sites.vcf.idx", "sites.vcf"));
        KINDS.put("gtbi", List.of("one.vcf.gz.tbi", "one.vcf.gz"));
        KINDS.put("gidx", List.of("one.vcf.idx", "one.vcf"));
        KINDS.put("recal", List.of("recal.table"));
        KINDS.put("dragstr", List.of("dragstr.txt"));

        TOOLS.put("CountReads/whole", "bai -I {D}/reads.bam");
        TOOLS.put("CountReads/first", "bai -I {D}/reads.bam -L chr1:1000-1200");
        TOOLS.put("CountReads/second", "bai -I {D}/reads.bam -L chr2:500-900");
        TOOLS.put("CountReads/unmapped", "bai -I {D}/reads.bam -L unmapped");
        TOOLS.put("PrintReads/two", "bai -I {D}/reads.bam -L chr1:1-300 -L chr2:1500-1600 -O {O}.sam");
        TOOLS.put("HaplotypeCaller/bai", "bai -R {I}/ref.fasta -I {D}/reads.bam -L chr1:1000-1300 -O {O}.vcf");
        // Without -L the index is not kept in memory, and each query reads its own bins.
        TOOLS.put("HaplotypeCaller/all", "bai -R {I}/ref.fasta -I {D}/reads.bam -O {O}.vcf");
        TOOLS.put("CountReadsSpark/first", "bai -I {D}/reads.bam -L chr1:1000-1200 --spark-master local[1]");
        TOOLS.put("CountReads/csi", "csi -I {D}/reads.bam -L chr1:1000-1200");
        TOOLS.put("PrintReads/csi", "csi -I {D}/reads.bam -L chr1:1-300 -L chr2:1500-1600 -L unmapped -O {O}.sam");
        TOOLS.put("CountReads/cram", "crai -R {I}/ref.fasta -I {D}/reads.cram -L chr1:1000-1200");
        TOOLS.put("CountReads/cram-second", "crai -R {I}/ref.fasta -I {D}/reads.cram -L chr2:500-900");
        TOOLS.put("CountVariants/tbi", "tbi -V {D}/sites.vcf.gz");
        TOOLS.put("CountVariants/tbi-first", "tbi -V {D}/sites.vcf.gz -L chr1:1000-1200");
        TOOLS.put("SelectVariants/tbi", "tbi -V {D}/sites.vcf.gz -L chr2:500-900 -O {O}.vcf");
        TOOLS.put("CountReads/intervals", "tbi -I {I}/reads.bam -L {D}/sites.vcf.gz");
        TOOLS.put("CountVariants/idx", "idx -V {D}/sites.vcf");
        TOOLS.put("CountVariants/idx-first", "idx -V {D}/sites.vcf -L chr1:1000-1200");
        TOOLS.put("SelectVariants/idx", "idx -V {D}/sites.vcf -L chr2:500-900 -O {O}.vcf");
        TOOLS.put("CountReads/idx-intervals", "idx -I {I}/reads.bam -L {D}/sites.vcf");
        // What the workspace holds is what a query of it writes.
        final String select = " -L chr1 -L chr2 --genomicsdb-workspace-path {W}"
                + " && SelectVariants -R {I}/ref.fasta -V gendb://{W} -O {O}.vcf";
        TOOLS.put("GenomicsDBImport/tbi", "gtbi -V {D}/one.vcf.gz" + select);
        TOOLS.put("GenomicsDBImport/idx", "gidx -V {D}/one.vcf" + select);
        TOOLS.put("ApplyBQSR", "recal -I {I}/reads.bam -bqsr {D}/recal.table -O {O}.sam");
        TOOLS.put("ApplyBQSR/levels", "recal -I {I}/reads.bam -bqsr {D}/recal.table --quantize-quals 4 -O {O}.sam");
        TOOLS.put("GatherBQSRReports", "recal -I {D}/recal.table -I {I}/recal.table -O {O}.table");
        TOOLS.put("AnalyzeCovariates", "recal -bqsr {D}/recal.table -csv {O}.csv");
        TOOLS.put("HaplotypeCaller/dragstr", "dragstr -R {I}/ref.fasta -I {I}/reads.bam -L chr1:1000-1300"
                + " --dragstr-params-path {D}/dragstr.txt -O {O}.vcf");
    }

    /** With arguments, only the damages the first matches and the tools the second does. */
    public static void main(final String[] args) throws Exception {
        ReferenceFilesDump.remove(DIR);
        Files.createDirectories(IN);
        inputs();
        for (final String name : List.of("ref.fasta", "ref.fasta.fai", "ref.dict", "reads.bam", "reads.bam.bai",
                "reads.cram", "sites.vcf.gz", "sites.vcf", "one.vcf.gz", "one.vcf", "recal.table")) {
            row(name, Files.readAllBytes(IN.resolve(name)));
        }
        for (final Map.Entry<String, String> tool : TOOLS.entrySet()) {
            System.out.println("tool " + tool.getKey() + "\t" + tool.getValue());
        }
        for (final Map.Entry<String, List<String>> kind : KINDS.entrySet()) {
            final String side = kind.getValue().get(0);
            for (final Map.Entry<String, byte[]> damage : damages(kind.getKey(), Files.readAllBytes(IN.resolve(side))).entrySet()) {
                final String folder = kind.getKey() + "-" + damage.getKey();
                if (args.length > 0 && !folder.matches(args[0])) {
                    continue;
                }
                Files.createDirectories(IN.resolve(folder));
                for (final String other : kind.getValue().subList(1, kind.getValue().size())) {
                    Files.copy(IN.resolve(other), IN.resolve(folder).resolve(other));
                    System.out.println("copy " + folder + "/" + other + "=" + other);
                }
                // After what it goes with, whose date would call it old.
                if (!damage.getKey().equals("absent")) {
                    Files.write(IN.resolve(folder).resolve(side), damage.getValue());
                    row(folder + "/" + side, damage.getValue());
                }
                for (final Map.Entry<String, String> tool : TOOLS.entrySet()) {
                    if (tool.getValue().startsWith(kind.getKey() + " ") && (args.length < 2 || tool.getKey().matches(args[1]))) {
                        run(tool.getKey(), folder);
                    }
                }
            }
        }
        // GenomicsDBImport leaves the thread of an import that failed waiting.
        System.exit(0);
    }

    static void row(final String name, final byte[] bytes) {
        System.out.println("file " + name + "=" + Base64.getEncoder().encodeToString(bytes));
    }

    static void inputs() throws Exception {
        final Random random = new Random(11);
        final StringBuilder fasta = new StringBuilder();
        final StringBuilder sam = new StringBuilder("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:3000\n@SQ\tSN:chr2\tLN:2000\n"
                + "@RG\tID:g\tSM:s\tPL:ILLUMINA\tLB:l\tPU:u\n");
        final StringBuilder vcf = new StringBuilder("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=3000>\n"
                + "##contig=<ID=chr2,length=2000>\n##INFO=<ID=S,Number=1,Type=String,Description=\"s\">\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
        for (int contig = 1; contig <= 2; contig++) {
            final int length = contig == 1 ? 3000 : 2000;
            final StringBuilder bases = new StringBuilder();
            for (int base = 0; base < length; base++) {
                bases.append("ACGT".charAt(random.nextInt(4)));
            }
            fasta.append(">chr").append(contig).append('\n');
            for (int at = 0; at < length; at += 60) {
                fasta.append(bases, at, Math.min(at + 60, length)).append('\n');
            }
            for (int at = 0; at + 100 <= length; at += 10) {
                final StringBuilder read = new StringBuilder(bases.substring(at, at + 100));
                if (random.nextInt(2) == 0) {
                    read.setCharAt(random.nextInt(100), "ACGT".charAt(random.nextInt(4)));
                }
                // A variant that half of the reads show.
                final int shown = 1149 - at;
                if (contig == 1 && shown >= 0 && shown < 100 && at / 10 % 2 == 0) {
                    read.setCharAt(shown, bases.charAt(1149) == 'A' ? 'C' : 'A');
                }
                final StringBuilder quals = new StringBuilder();
                for (int base = 0; base < 100; base++) {
                    quals.append((char) (33 + 20 + random.nextInt(20)));
                }
                sam.append("r").append(contig).append('_').append(at).append(at / 10 % 3 == 0 ? "\t16" : "\t0").append("\tchr")
                        .append(contig).append('\t').append(at + 1).append("\t60\t100M\t*\t0\t0\t").append(read).append('\t')
                        .append(quals).append("\tRG:Z:g\n");
            }
            for (int at = 1; at <= length; at += 25) {
                final char base = bases.charAt(at - 1);
                vcf.append("chr").append(contig).append('\t').append(at).append("\tv").append(random.nextInt(1 << 30)).append('\t')
                        .append(base).append('\t').append(base == 'A' ? 'C' : 'A').append("\t50\tPASS\tS=")
                        .append(bases, 0, 900).append('\n');
            }
        }
        for (int read = 0; read < 5; read++) {
            sam.append("u").append(read).append("\t4\t*\t0\t0\t*\t*\t0\t0\t").append("ACGT".repeat(25)).append('\t')
                    .append("I".repeat(100)).append("\tRG:Z:g\n");
        }
        Files.writeString(IN.resolve("ref.fasta"), fasta);
        Files.writeString(IN.resolve("reads.sam"), sam);
        Files.writeString(IN.resolve("sites.vcf"), vcf);
        Files.write(IN.resolve("sites.vcf.gz"), DamagedFilesDump.blocks(vcf.toString().getBytes(StandardCharsets.UTF_8)));
        // The same sites with a sample, and without their long text.
        final String one = vcf.toString().replaceAll("\tS=[ACGT]+", "\t.\tGT:DP\t0/1:7")
                .replace("QUAL\tFILTER\tINFO\n", "QUAL\tFILTER\tINFO\tFORMAT\ts\n")
                .replaceFirst("##INFO.*\n", "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n"
                        + "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n");
        Files.writeString(IN.resolve("one.vcf"), one);
        Files.write(IN.resolve("one.vcf.gz"), DamagedFilesDump.blocks(one.getBytes(StandardCharsets.UTF_8)));
        tool("CreateSequenceDictionary", "-R", "{ref.fasta}", "-O", "{ref.dict}");
        htsjdk.samtools.reference.FastaSequenceIndexCreator.create(IN.resolve("ref.fasta"), true);
        tool("SamFormatConverter", "-I", "{reads.sam}", "-O", "{reads.bam}");
        tool("BuildBamIndex", "-I", "{reads.bam}", "-O", "{reads.bam.bai}");
        Files.write(IN.resolve("reads.bam.csi"), DamagedFilesDump.blocks(csi(Files.readAllBytes(IN.resolve("reads.bam.bai")))));
        tool("PrintReads", "-R", "{ref.fasta}", "-I", "{reads.bam}", "-O", "{reads.cram}", "-OBI", "false");
        try (final var out = Files.newOutputStream(IN.resolve("reads.cram.crai"));
             final var in = new htsjdk.samtools.seekablestream.SeekableFileStream(IN.resolve("reads.cram").toFile())) {
            htsjdk.samtools.CRAMCRAIIndexer.writeIndex(in, out);
        }
        for (final String name : List.of("sites.vcf", "sites.vcf.gz", "one.vcf", "one.vcf.gz")) {
            ReferenceFilesDump.index(IN.resolve(name));
        }
        tool("BaseRecalibrator", "-R", "{ref.fasta}", "-I", "{reads.bam}", "--known-sites", "{sites.vcf}", "-O", "{recal.table}");
        DragstrParamUtils.print(DragstrParams.DEFAULT, new GATKPath(IN.resolve("dragstr.txt").toString()), "one", "two");
    }

    /** The CSI index that says what a BAI does: the same bins, each with where its first window starts. */
    static byte[] csi(final byte[] bai) {
        final ByteBuffer from = ByteBuffer.wrap(bai).order(ByteOrder.LITTLE_ENDIAN);
        final ByteBuffer to = ByteBuffer.allocate(4 * bai.length).order(ByteOrder.LITTLE_ENDIAN);
        to.put("CSI\u0001".getBytes(StandardCharsets.UTF_8)).putInt(14).putInt(5).putInt(0);
        from.getInt();
        final int contigs = from.getInt();
        to.putInt(contigs);
        for (int contig = 0; contig < contigs; contig++) {
            final int bins = from.getInt();
            to.putInt(bins);
            final int start = to.position();
            for (int bin = 0; bin < bins; bin++) {
                to.putInt(from.getInt());
                to.putLong(0);
                final int chunks = from.getInt();
                to.putInt(chunks);
                for (int half = 0; half < 2 * chunks; half++) {
                    to.putLong(from.getLong());
                }
            }
            final int windows = from.getInt();
            final long[] first = new long[Math.max(windows, 1)];
            for (int window = 0; window < windows; window++) {
                first[window] = from.getLong();
            }
            for (int bin = 0, at = start; bin < bins; bin++) {
                final int number = to.getInt(at);
                to.putLong(at + 4, number >= 4681 && number < 37450 ? first[number - 4681] : number < 4681 ? first[0] : 0);
                at += 16 + 16 * to.getInt(at + 12);
            }
        }
        return Arrays.copyOf(to.array(), to.position());
    }

    static void tool(final String... words) {
        for (int word = 0; word < words.length; word++) {
            if (words[word].startsWith("{")) {
                words[word] = IN.resolve(words[word].substring(1, words[word].length() - 1)).toString();
            }
        }
        new Main().instanceMain(words);
    }

    static Map<String, byte[]> damages(final String kind, final byte[] file) throws Exception {
        final Map<String, byte[]> damaged = new LinkedHashMap<>();
        damaged.put("whole", file);
        damaged.put("absent", null);
        damaged.put("empty", new byte[0]);
        damaged.put("text", "not a file of this kind\n".getBytes(StandardCharsets.UTF_8));
        switch (kind) {
            case "bai" -> {
                cuts(damaged, "", file, false);
                counts(damaged, "", file, 4, false);
                // The first bin of chr1, then the chunks and the windows of both.
                damaged.put("bins-negative", set(file, 8, -1));
                damaged.put("bins-more", set(file, 8, get(file, 8) + 1));
                damaged.put("bins-fewer", set(file, 8, get(file, 8) - 1));
                damaged.put("bin-other", set(file, 12, 3));
                damaged.put("chunks-negative", set(file, 16, -1));
                damaged.put("chunks-more", set(file, 16, get(file, 16) + 1));
                damaged.put("chunk-later", set(file, 20, 0x7fffffff));
                damaged.put("chunk-in-a-block", set(file, 20, get(file, 20) + 7));
                damaged.put("chunk-none", set(set(file, 28, get(file, 20)), 32, get(file, 24)));
            }
            case "csi" -> {
                final byte[] plain;
                try (final var in = new BlockCompressedInputStream(new ByteArrayInputStream(file))) {
                    plain = in.readAllBytes();
                }
                damaged.put("raw-cut", Arrays.copyOf(file, file.length / 2));
                damaged.put("raw-plain", plain);
                cuts(damaged, "", plain, true);
                counts(damaged, "", plain, 16, true);
            }
            case "crai" -> {
                final byte[] plain;
                try (final var in = new GZIPInputStream(new ByteArrayInputStream(file))) {
                    plain = in.readAllBytes();
                }
                damaged.put("cut", Arrays.copyOf(file, file.length / 2));
                damaged.put("cut-tail", Arrays.copyOf(file, file.length - 4));
                damaged.put("crc", DamagedFilesDump.altered(file, file.length - 8, file[file.length - 8] ^ 1));
                damaged.put("plain", plain);
                final String text = new String(plain, StandardCharsets.UTF_8);
                damaged.put("line-cut", gzip(text.substring(0, text.length() - 12)));
                damaged.put("letter", gzip(text.replaceFirst("\t", "\tx")));
                damaged.put("offset", gzip(text.replaceFirst("(?m)^(\\d+\t\\d+\t\\d+\t)\\d+", "$199999999")));
                damaged.put("offset-inside", gzip(text.replaceFirst("(?m)^(\\d+\t\\d+\t\\d+\t)\\d+", "$1100")));
                damaged.put("no-line", gzip(""));
                damaged.put("blank-line", gzip("\n" + text));
                damaged.put("contig-past", gzip(text.replaceFirst("(?m)^1\t", "7\t")));
            }
            case "tbi", "gtbi" -> {
                final byte[] plain;
                try (final var in = new BlockCompressedInputStream(new ByteArrayInputStream(file))) {
                    plain = in.readAllBytes();
                }
                damaged.put("raw-cut", Arrays.copyOf(file, file.length / 2));
                damaged.put("raw-crc", DamagedFilesDump.altered(file, DamagedFilesDump.size(file, 0) - 8, 0));
                damaged.put("raw-no-terminator", Arrays.copyOf(file, DamagedFilesDump.size(file, 0)));
                damaged.put("raw-plain", plain);
                cuts(damaged, "", plain, true);
                counts(damaged, "", plain, 4, true);
                damaged.put("format", DamagedFilesDump.blocks(set(plain, 8, 0)));
                damaged.put("names-length", DamagedFilesDump.blocks(set(plain, 32, 4)));
                damaged.put("name-other", DamagedFilesDump.blocks(DamagedFilesDump.altered(plain, 39, '3')));
                damaged.put("bins-negative", DamagedFilesDump.blocks(set(plain, 46, -1)));
                damaged.put("bins-more", DamagedFilesDump.blocks(set(plain, 46, get(plain, 46) + 1)));
                damaged.put("chunk-later", DamagedFilesDump.blocks(set(plain, 58, 0x7fffffff)));
            }
            case "idx", "gidx" -> {
                cuts(damaged, "", file, false);
                damaged.put("type", set(file, 4, 9));
                damaged.put("version", set(file, 8, 2));
                damaged.put("version-later", set(file, 8, 4));
                final int name = new String(file, StandardCharsets.ISO_8859_1).indexOf("chr1\0");
                damaged.put("name-other", DamagedFilesDump.altered(file, name + 3, '3'));
                // The width of its bins, how many there are, the longest feature and where the first starts.
                for (int field = 0; field < 7; field++) {
                    damaged.put("field-" + field + "-negative", set(file, name + 5 + 4 * field, -1));
                    damaged.put("field-" + field + "-more", set(file, name + 5 + 4 * field, get(file, name + 5 + 4 * field) + 1));
                }
            }
            case "recal" -> {
                final String text = new String(file, StandardCharsets.UTF_8);
                for (final int part : new int[] {1, 2, 3, 4, 5}) {
                    damaged.put("cut-" + part, Arrays.copyOf(file, file.length * part / 6));
                }
                damaged.put("cut-line", bytes(text.substring(0, text.lastIndexOf('\n', text.length() - 3))));
                damaged.put("cut-char", Arrays.copyOf(file, file.length - 8));
                damaged.put("blank-first", bytes("\n" + text));
                damaged.put("blank-inside", bytes(text.replaceFirst("(?m)^#:GATKTable:RecalTable1", "\n$0")));
                damaged.put("version", bytes(text.replaceFirst("v1\\.1", "v1.0")));
                damaged.put("tables-more", bytes(text.replaceFirst("v1\\.1:5", "v1.1:6")));
                damaged.put("tables-fewer", bytes(text.replaceFirst("v1\\.1:5", "v1.1:4")));
                damaged.put("tables-letter", bytes(text.replaceFirst("v1\\.1:5", "v1.1:x")));
                for (final String table : List.of("Arguments", "Quantized", "RecalTable0", "RecalTable1", "RecalTable2")) {
                    damaged.put("no-" + table.toLowerCase(), bytes(text.replace("#:GATKTable:" + table + ":", "#:GATKTable:Other:")));
                }
                damaged.put("rows-more", bytes(text.replaceFirst("(#:GATKTable:\\d+:)(\\d+)(:[^\n]*\n#:GATKTable:RecalTable1)", "$1" + "9999" + "$3")));
                damaged.put("event-other", bytes(text.replaceFirst("(?m)^(g +)M ", "$1Q ").replaceFirst("(?m)^(u +)M ", "$1Q ")));
                damaged.put("covariate-other", bytes(text.replaceFirst("Context      M", "Contest      M").replaceFirst("Cycle ", "Cycla ")));
                damaged.put("covariates-argument", bytes(text.replaceFirst("(?m)^covariate( +)ReadGroupCovariate", "covariate$1ReadGroupOovariate")));
                damaged.put("letter", bytes(text.replaceFirst("(?m)^(u +M +)\\d", "$1x")));
                damaged.put("legacy", bytes(text.replaceFirst("#:GATKReport\\.v1\\.1:5", "##:GATKReport.v0.1 five")));
                damaged.put("header-short", bytes(text.replaceFirst("v1\\.1:5", "v1.1")));
                damaged.put("header-other", bytes(text.replaceFirst("v1\\.1:5", "v1.10:5:more")));
                damaged.put("tables-none", bytes(text.replaceFirst("v1\\.1:5", "v1.1:0")));
                damaged.put("tables-negative", bytes(text.replaceFirst("v1\\.1:5", "v1.1:-5")));
                damaged.put("columns-fewer", bytes(text.replaceFirst("GATKTable:2:", "GATKTable:1:")));
                damaged.put("columns-more", bytes(text.replaceFirst("GATKTable:2:", "GATKTable:3:")));
                damaged.put("columns-many", bytes(text.replaceFirst("GATKTable:2:", "GATKTable:9:")));
                damaged.put("columns-negative", bytes(text.replaceFirst("GATKTable:2:", "GATKTable:-2:")));
                damaged.put("columns-letter", bytes(text.replaceFirst("GATKTable:2:", "GATKTable:x:")));
                damaged.put("rows-letter", bytes(text.replaceFirst("GATKTable:2:17", "GATKTable:2:1x")));
                damaged.put("rows-negative", bytes(text.replaceFirst("GATKTable:2:17", "GATKTable:2:-17")));
                damaged.put("table-short", bytes(text.replaceFirst("GATKTable:2:17.*", "GATKTable")));
                damaged.put("name-short", bytes(text.replaceFirst("GATKTable:Arguments:.*", "GATKTable")));
                damaged.put("name-twice", bytes(text.replaceFirst("GATKTable:Quantized:", "GATKTable:Arguments:")));
                for (final String argument : List.of("mismatches_context_size:x", "mismatches_context_size:0",
                        "mismatches_context_size:14", "mismatches_context_size:null", "mismatches_context_size:3",
                        "indels_context_size:14", "indels_context_size:99999999999", "maximum_cycle_value:x", "maximum_cycle_value:50",
                        "low_quality_tail:300", "low_quality_tail:x", "low_quality_tail:null", "quantizing_levels:x",
                        "quantizing_levels:0", "mismatches_default_quality:300", "insertions_default_quality:x",
                        "deletions_default_quality:", "no_standard_covs:true", "no_standard_covs:null", "no_standard_covs:maybe",
                        "solid_nocall_strategy:LEAVE_READ_UNRECALIBRATED", "solid_nocall_strategy:null",
                        "solid_recal_mode:DO_NOTHING", "solid_recal_mode:null", "covariate:null", "force_platform:454",
                        "force_platform:other", "default_platform:other", "binary_tag_name:XX", "recalibration_report:other.table")) {
                    final String[] parts = argument.split(":", 2);
                    damaged.put("argument-" + parts[0] + "-" + (parts[1].isEmpty() ? "none" : parts[1]),
                            bytes(text.replaceFirst("(?m)^(" + parts[0] + " +)\\S+", "$1" + parts[1])));
                }
                for (final String column : List.of("Argument ", "Value ", "QuantizedScore", "Count ", "ReadGroup ", "EventType",
                        "EmpiricalQuality", "EstimatedQReported", "Observations", "Errors", "CovariateValue", "CovariateName")) {
                    damaged.put("column-" + column.trim().toLowerCase(), bytes(text.replace(column, "X" + column.substring(1))));
                }
                damaged.put("quantized-fewer", bytes(text.replaceFirst("GATKTable:3:94:", "GATKTable:3:90:")
                        .replaceFirst("(?m)^ +90 .*\n +91 .*\n +92 .*\n +93 .*\n", "")));
                damaged.put("quantized-more", bytes(text.replaceFirst("GATKTable:3:94:", "GATKTable:3:95:")
                        .replaceFirst("(?m)^( +93 .*\n)", "$1$1")));
                damaged.put("quantized-negative", bytes(text.replaceFirst("(?m)^( +7 +)0", "$1-").replaceFirst("(?m)^( +7) ( +)-", "$1$2-3")));
                damaged.put("quantized-letter", bytes(text.replaceFirst("GATKTable:3:94:%d:%d:%d", "GATKTable:3:94:%d:%s:%s")
                        .replaceFirst("(?m)^( +0 +0 +)21", "$12x")));
                damaged.put("quantized-past", bytes(text.replaceFirst("(?m)^( +0 +0 +)21", "$1\\300")));
                damaged.put("cycle-far", bytes(text.replaceFirst(" 100( +Cycle)", " 999$1")));
                damaged.put("cycle-letter", bytes(text.replaceFirst(" 100( +Cycle)", " 1x0$1")));
                damaged.put("context-other", bytes(text.replaceFirst("AA( +Context)", "NA$1")));
                damaged.put("quality-past", bytes(text.replaceFirst("(?s)^(.*RecalTable1.*?\nu +)\\d\\d ", "$199 ")));
                damaged.put("format-text", bytes(text.replaceAll("(?m)^(#:GATKTable:.*)%d", "$1%s")));
                damaged.put("format-none", bytes(text.replaceAll("(?m)^(#:GATKTable:.*)%\\.4f", "$1")));
                damaged.put("format-letter", bytes(text.replaceFirst("%s:%s", "%s:%c")));
                damaged.put("format-boolean", bytes(text.replaceFirst("%s:%s", "%s:%b")));
                damaged.put("format-whole", bytes(text.replaceAll("%\\.4f", "%d")));
                damaged.put("infinite", bytes(text.replaceFirst("(?m)^(u +M +)\\d\\S+", "$1NaN")));
                damaged.put("past", bytes(text.replaceFirst("(?m)^(u +M +)\\d\\S+", "$1999.0")));
                damaged.put("errors-more", bytes(text.replaceFirst("(?m)^(u .*) \\d+ +(\\d+\\.\\d+)$", "$1 1 $2")));
                damaged.put("negative", bytes(text.replaceFirst("(?m)^(u .*) (\\d+ +\\d+\\.\\d+)$", "$1-$2")));
                damaged.put("group-other", bytes(text.replaceFirst("(?s)^(.*RecalTable1.*?\n)u( +\\d+ )", "$1w$2")));
                damaged.put("cycle-later", bytes(text.replaceFirst(" 100( +Cycle)", "9999$1")));
                damaged.put("carriage", bytes(text.replace("\n", "\r\n")));
            }
            default -> {
                final String text = new String(file, StandardCharsets.UTF_8);
                damaged.put("cut-half", Arrays.copyOf(file, file.length / 2));
                damaged.put("cut-char", Arrays.copyOf(file, file.length - 4));
                damaged.put("cut-comments", bytes(text.substring(0, text.indexOf("    1"))));
                damaged.put("cut-header", bytes(text.substring(0, text.indexOf("GOP:"))));
                damaged.put("cut-first-name", bytes(text.substring(0, text.indexOf("GOP:") + 5)));
                damaged.put("header-letter", bytes(text.replaceFirst("    1", "    x")));
                damaged.put("header-from-two", bytes(text.replaceFirst("    1", "    2")));
                damaged.put("header-blank", bytes(text.replaceFirst("(?m)^    1.*$", "")));
                damaged.put("header-fewer", bytes(text.replaceFirst("(?m)^(    1.*?) +20$", "$1")));
                damaged.put("header-more", bytes(text.replaceFirst("(?m)^(    1.*)$", "$1 21")));
                damaged.put("no-gcp", bytes(text.replace("GCP:", "GXP:")));
                damaged.put("name-none", bytes(text.replace("API:", ":")));
                damaged.put("blank-line", bytes(text.replace("GCP:", "\nGCP:")));
                damaged.put("blank-last", bytes(text + "\n"));
                damaged.put("spaces-line", bytes(text.replace("GCP:", "  \nGCP:")));
                damaged.put("no-colon", bytes(text.replace("GCP:", "GCP")));
                damaged.put("letter", bytes(text.replaceFirst("GOP:\n *[0-9.]+", "GOP:\nabc")));
                damaged.put("negative", bytes(text.replaceFirst("GOP:\n *", "GOP:\n-")));
                damaged.put("infinite", bytes(text.replaceFirst("GOP:\n *[0-9.]+", "GOP:\nInfinity")));
                damaged.put("hexadecimal", bytes(text.replaceFirst("GOP:\n *[0-9.]+", "GOP:\n0x1.0p3")));
                damaged.put("suffix", bytes(text.replaceFirst("GOP:\n *[0-9.]+", "GOP:\n39.0f")));
                damaged.put("row-fewer", bytes(text.replaceFirst("API:\n.*\n", "API:\n")));
                damaged.put("rows-none", bytes(text.replaceFirst("(?s)GOP:\n.*GCP:", "GOP:\nGCP:")));
                damaged.put("carriage", bytes(text.replace("\n", "\r\n")));
                damaged.put("latin", text.replace("one", "\u00e9").getBytes(StandardCharsets.ISO_8859_1));
            }
        }
        return damaged;
    }

    static byte[] bytes(final String text) {
        return text.getBytes(StandardCharsets.UTF_8);
    }

    static byte[] gzip(final String text) throws Exception {
        final ByteArrayOutputStream bytes = new ByteArrayOutputStream();
        try (final GZIPOutputStream out = new GZIPOutputStream(bytes)) {
            out.write(bytes(text));
        }
        return bytes.toByteArray();
    }

    static void cuts(final Map<String, byte[]> damaged, final String prefix, final byte[] plain, final boolean blocks) throws Exception {
        for (final int at : new int[] {2, 4, 6, 8, 10, 14, 30, plain.length / 2, plain.length - 12, plain.length - 8, plain.length - 4}) {
            final byte[] cut = Arrays.copyOf(plain, at);
            final String name = at == plain.length / 2 ? "half" : at <= 30 ? "" + at : "minus-" + (plain.length - at);
            damaged.put(prefix + "cut-" + name, blocks ? DamagedFilesDump.blocks(cut) : cut);
        }
        final byte[] longer = Arrays.copyOf(plain, plain.length + 5);
        damaged.put(prefix + "bytes-after", blocks ? DamagedFilesDump.blocks(longer) : longer);
        final byte[] magic = DamagedFilesDump.altered(plain, 0, 'X');
        damaged.put(prefix + "magic", blocks ? DamagedFilesDump.blocks(magic) : magic);
    }

    /** The number of contigs, which is the first field past the magic. */
    static void counts(final Map<String, byte[]> damaged, final String prefix, final byte[] plain, final int at, final boolean blocks) throws Exception {
        for (final int contigs : new int[] {-1, 0, 1, 3}) {
            final byte[] other = set(plain, at, contigs);
            damaged.put(prefix + "contigs-" + (contigs < 0 ? "negative" : contigs), blocks ? DamagedFilesDump.blocks(other) : other);
        }
    }

    static int get(final byte[] file, final int at) {
        return ByteBuffer.wrap(file).order(ByteOrder.LITTLE_ENDIAN).getInt(at);
    }

    static byte[] set(final byte[] file, final int at, final int value) {
        final byte[] copy = file.clone();
        ByteBuffer.wrap(copy).order(ByteOrder.LITTLE_ENDIAN).putInt(at, value);
        return copy;
    }

    static void run(final String tool, final String damage) throws Exception {
        final Path out = DIR.resolve("out");
        Files.createDirectories(out);
        final Path workspace = DIR.resolve("ws");
        final String[] words = TOOLS.get(tool).split(" ");
        final List<List<String>> lines = new ArrayList<>();
        lines.add(new ArrayList<>(List.of(tool.split("/")[0])));
        for (final String word : Arrays.copyOfRange(words, 1, words.length)) {
            if (word.equals("&&")) {
                lines.add(new ArrayList<>());
                continue;
            }
            lines.get(lines.size() - 1).add(word.replace("{D}", IN.resolve(damage).toString())
                    .replace("{I}", IN.toString())
                    .replace("{W}", workspace.toString())
                    .replace("{O}", out.resolve("o").toString()));
        }
        final String[] answer = {"endless"};
        Utils.resetRandomGenerator();
        final Thread work = new Thread(() -> {
            try {
                Object returned = null;
                for (final List<String> line : lines) {
                    returned = new Main().instanceMain(line.toArray(new String[0]));
                }
                answer[0] = "ok " + ReferenceFilesDump.written(out, DIR) + " " + String.valueOf(returned).replace(out.toString(), "<out>");
            } catch (final ThreadDeath e) {
                throw e;
            } catch (final Throwable e) {
                answer[0] = e.getClass().getName() + ":" + ReferenceQueryDump.escape(
                        String.valueOf(e.getMessage()).replace(DIR.toString(), "<dir>")
                                // Spark names the host of a failed task.
                                .replaceAll("\\([^ ()]+ executor driver\\)", "(<host> executor driver)"));
            }
        });
        work.start();
        work.join(60_000);
        if (work.isAlive()) {
            System.err.println("endless " + tool + " " + damage + " " + Arrays.toString(work.getStackTrace()));
            work.stop();
            work.join();
        }
        System.out.println("run " + tool + " " + damage + "\t" + answer[0]);
        ReferenceFilesDump.remove(out);
        if (Files.exists(workspace)) {
            ReferenceFilesDump.remove(workspace);
        }
    }
}
