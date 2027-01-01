/*
 * What the tools say of a BAM or of a block compressed VCF that is cut or altered.
 *
 * Lines:
 *   file   <name>=<base64>
 *   tool   <name, up to a slash>\t<command line, {B} a BAM, {V} a VCF, {G} the whole one of its kind, {O} the outputs' stem>
 *   run    <tool> <damage>\t<ok, a digest of what was written and what the tool returned, or the exception>
 *
 * A damage that ends in -bare is the VCF without its index, which another of htsjdk's readers reads.
 */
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
import java.util.zip.GZIPOutputStream;

import htsjdk.samtools.util.BlockCompressedOutputStream;

import org.broadinstitute.hellbender.Main;
import org.broadinstitute.hellbender.utils.Utils;

public class DamagedFilesDump {

    static final Path DIR = Path.of("damaged-files-dump").toAbsolutePath();
    static final Map<String, String> TOOLS = new LinkedHashMap<>();

    static {
        TOOLS.put("CountReads", "-I {B}");
        TOOLS.put("PrintReads", "-I {B} -O {O}.sam");
        TOOLS.put("FlagStat", "-I {B} -O {O}.txt");
        TOOLS.put("BuildBamIndex", "-I {B} -O {O}.index");
        TOOLS.put("AddCommentsToBam", "-I {B} -O {O}.bam -C one");
        TOOLS.put("GatherBamFiles", "-I {G} -I {B} -O {O}.bam");
        TOOLS.put("SplitReads", "-I {B} -O {F}");
        TOOLS.put("ConvertHeaderlessHadoopBamShardToBam", "--bam-shard {B} --bam-with-header {G} -O {O}.bam");
        TOOLS.put("IndexFeatureFile", "-I {V} -O {O}.tbi");
        TOOLS.put("CountVariants", "-V {V}");
        TOOLS.put("SelectVariants", "-V {V} -O {O}.vcf");
        TOOLS.put("ValidateVariants", "-V {V}");
        TOOLS.put("SortVcf", "-I {V} -O {O}.vcf");
        TOOLS.put("MergeVcfs", "-I {V} -O {O}.vcf");
        TOOLS.put("MakeSitesOnlyVcf", "-I {V} -O {O}.vcf");
        TOOLS.put("VcfToIntervalList", "-I {V} -O {O}.interval_list");
        TOOLS.put("SplitVcfs", "-I {V} --SNP_OUTPUT {O}.s.vcf --INDEL_OUTPUT {O}.i.vcf --STRICT false");
        TOOLS.put("GatherVcfs", "-I {V} -O {O}.vcf");
        TOOLS.put("GatherVcfsCloud", "-I {V} -O {O}.vcf.gz --gather-type BLOCK");
        TOOLS.put("GatherVcfsCloud/second",
                "-I {G} -I {V} -O {O}.vcf.gz --gather-type BLOCK --ignore-safety-checks true");
        TOOLS.put("VariantsToTable", "-V {V} -F POS -O {O}.txt");
    }

    public static void main(final String[] args) throws Exception {
        if (Files.exists(DIR)) {
            ReferenceFilesDump.remove(DIR);
        }
        Files.createDirectories(DIR.resolve("in"));
        // Enough lines for a few blocks, of bases that do not compress to nothing.
        final java.util.Random random = new java.util.Random(5);
        final StringBuilder sam = new StringBuilder("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n"
                + "@RG\tID:g\tSM:s\tPL:ILLUMINA\tLB:l\tPU:u\n");
        final StringBuilder vcf = new StringBuilder("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000>\n"
                + "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n"
                + "##INFO=<ID=S,Number=1,Type=String,Description=\"s\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
        for (int at = 0; at < 1200; at++) {
            final StringBuilder bases = new StringBuilder();
            for (int base = 0; base < 60; base++) {
                bases.append("ACGT".charAt(random.nextInt(4)));
            }
            sam.append("r").append(at).append("\t0\tchr1\t").append(at * 10 + 1).append("\t60\t60M\t*\t0\t0\t")
                    .append(bases).append('\t').append("I".repeat(60)).append("\tRG:Z:g\n");
            vcf.append("chr1\t").append(at * 10 + 1).append("\tv").append(random.nextInt(1 << 30)).append("\t")
                    .append(bases.charAt(0)).append('\t').append(bases.charAt(0) == 'A' ? 'C' : 'A')
                    .append("\t50\tPASS\tDP=").append(random.nextInt(1 << 20)).append(";S=").append(bases).append("A".repeat(600)).append('\n');
        }
        Files.writeString(DIR.resolve("in/reads.sam"), sam);
        new Main().instanceMain(new String[] {"SamFormatConverter", "-I", DIR.resolve("in/reads.sam").toString(),
                "-O", DIR.resolve("in/reads.bam").toString()});
        final byte[] bam = Files.readAllBytes(DIR.resolve("in/reads.bam"));
        Files.delete(DIR.resolve("in/reads.sam"));
        Files.delete(DIR.resolve("in/reads.bam"));
        final byte[] variants = blocks(vcf.toString().getBytes(StandardCharsets.UTF_8));

        final List<String> damages = damage(bam, "bam");
        damage(variants, "vcf.gz");
        // Each VCF has the index the whole one had, which the walkers ask for before they read.
        final Path index = DIR.resolve("in/whole.vcf.gz.tbi");
        new Main().instanceMain(new String[] {"IndexFeatureFile", "-I", DIR.resolve("in/whole.vcf.gz").toString()});
        for (final String damage : damages) {
            final Path own = DIR.resolve("in/" + damage + ".vcf.gz.tbi");
            if (!own.equals(index)) {
                Files.copy(index, own);
            }
            Files.copy(DIR.resolve("in/" + damage + ".vcf.gz"), DIR.resolve("in/" + damage + "-bare.vcf.gz"));
        }
        System.out.println("file whole.vcf.gz.tbi=" + Base64.getEncoder().encodeToString(Files.readAllBytes(index)));
        for (final Map.Entry<String, String> tool : TOOLS.entrySet()) {
            System.out.println("tool " + tool.getKey() + "\t" + tool.getValue());
        }
        for (final String tool : TOOLS.keySet()) {
            for (final String damage : damages) {
                run(tool, damage);
                if (TOOLS.get(tool).contains("{V}")) {
                    run(tool, damage + "-bare");
                }
            }
        }
    }

    static byte[] blocks(final byte[] text) throws Exception {
        final ByteArrayOutputStream bytes = new ByteArrayOutputStream();
        try (final BlockCompressedOutputStream out = new BlockCompressedOutputStream(bytes, (Path) null)) {
            out.write(text);
        }
        return bytes.toByteArray();
    }

    static List<Integer> starts(final byte[] file) {
        final List<Integer> starts = new ArrayList<>();
        for (int at = 0; at < file.length; at += size(file, at)) {
            starts.add(at);
        }
        return starts;
    }

    static int size(final byte[] file, final int at) {
        return (file[at + 16] & 0xff) + ((file[at + 17] & 0xff) << 8) + 1;
    }

    static List<String> damage(final byte[] file, final String extension) throws Exception {
        final List<Integer> starts = starts(file);
        final int second = starts.get(1);
        final int last = starts.get(starts.size() - 2);
        final int end = starts.get(starts.size() - 1);
        final Map<String, byte[]> damaged = new LinkedHashMap<>();
        damaged.put("whole", file);
        damaged.put("empty", new byte[0]);
        damaged.put("text", "not a file of this kind\n".getBytes(StandardCharsets.UTF_8));
        damaged.put("cut-in-first-header", Arrays.copyOf(file, 10));
        damaged.put("cut-in-first-block", Arrays.copyOf(file, second / 2));
        damaged.put("cut-in-second-header", Arrays.copyOf(file, second + 10));
        damaged.put("cut-in-second-block", Arrays.copyOf(file, second + 200));
        damaged.put("cut-in-last-block", Arrays.copyOf(file, end - 20));
        damaged.put("cut-between-blocks", Arrays.copyOf(file, second));
        damaged.put("no-terminator", Arrays.copyOf(file, end));
        damaged.put("cut-terminator", Arrays.copyOf(file, file.length - 5));
        damaged.put("bytes-after", Arrays.copyOf(file, file.length + 7));
        damaged.put("second-magic", altered(file, second, 0));
        damaged.put("second-size", altered(file, second + 16, 0x55));
        damaged.put("second-data", altered(file, second + 60, file[second + 60] ^ 0xff));
        damaged.put("second-crc", altered(file, second + size(file, second) - 8, file[second + size(file, second) - 8] ^ 1));
        damaged.put("second-length", altered(file, second + size(file, second) - 4, file[second + size(file, second) - 4] ^ 1));
        damaged.put("last-magic", altered(file, last, 0));
        damaged.put("last-size", altered(file, last + 16, 0x55));
        damaged.put("last-data", altered(file, last + 60, file[last + 60] ^ 0xff));
        damaged.put("last-crc", altered(file, end - 8, file[end - 8] ^ 1));
        damaged.put("last-length", altered(file, end - 4, file[end - 4] ^ 1));
        damaged.put("cut-in-last-header", Arrays.copyOf(file, last + 10));
        damaged.put("cut-before-last", Arrays.copyOf(file, last));
        damaged.put("first-size", altered(file, 16, 0x55));
        damaged.put("first-length", altered(file, second - 4, file[second - 4] ^ 1));
        damaged.put("first-crc", altered(file, second - 8, file[second - 8] ^ 1));
        // A terminator where there is more to read, as in two files put end to end.
        final byte[] inside = Arrays.copyOf(file, file.length + file.length - end);
        System.arraycopy(file, end, inside, last, file.length - end);
        System.arraycopy(file, last, inside, last + file.length - end, file.length - last);
        damaged.put("terminator-inside", inside);
        damaged.put("first-data", altered(file, 60, file[60] ^ 0xff));
        final byte[] plain;
        try (final var in = new htsjdk.samtools.util.BlockCompressedInputStream(new java.io.ByteArrayInputStream(file))) {
            plain = in.readAllBytes();
        }
        // And one where a record ends, the 600th of the file.
        final int middle = extension.equals("bam") ? recordEnd(plain, 600) : lineEnd(plain, 604);
        final byte[] before = blocks(Arrays.copyOf(plain, middle));
        final byte[] after = blocks(Arrays.copyOfRange(plain, middle, plain.length));
        final byte[] joined = Arrays.copyOf(before, before.length + after.length);
        System.arraycopy(after, 0, joined, before.length, after.length);
        damaged.put("terminator-between", joined);
        damaged.put("plain", plain);
        final ByteArrayOutputStream gzip = new ByteArrayOutputStream();
        try (final GZIPOutputStream out = new GZIPOutputStream(gzip)) {
            out.write(plain);
        }
        damaged.put("gzip", gzip.toByteArray());
        damaged.put("cut-in-a-record", blocks(Arrays.copyOf(plain, plain.length - 25)));
        damaged.put("cut-in-the-header", blocks(Arrays.copyOf(plain, 30)));
        for (final Map.Entry<String, byte[]> one : damaged.entrySet()) {
            final String name = one.getKey() + "." + extension;
            Files.write(DIR.resolve("in").resolve(name), one.getValue());
            System.out.println("file " + name + "=" + Base64.getEncoder().encodeToString(one.getValue()));
        }
        return new ArrayList<>(damaged.keySet());
    }

    static int recordEnd(final byte[] plain, final int records) {
        final ByteBuffer bam = ByteBuffer.wrap(plain).order(ByteOrder.LITTLE_ENDIAN);
        int at = 8 + bam.getInt(4);
        final int contigs = bam.getInt(at);
        at += 4;
        for (int contig = 0; contig < contigs; contig++) {
            at += 8 + bam.getInt(at);
        }
        for (int record = 0; record < records; record++) {
            at += 4 + bam.getInt(at);
        }
        return at;
    }

    static int lineEnd(final byte[] text, final int lines) {
        int at = 0;
        for (int line = 0; line < lines; line++) {
            while (text[at++] != '\n') {
            }
        }
        return at;
    }

    static byte[] altered(final byte[] file, final int at, final int value) {
        final byte[] copy = file.clone();
        copy[at] = (byte) value;
        return copy;
    }

    static void run(final String tool, final String damage) throws Exception {
        final Path in = DIR.resolve("in");
        final Path out = DIR.resolve("out");
        Files.createDirectories(out);
        final List<String> line = new ArrayList<>(List.of(tool.split("/")[0]));
        final boolean reads = TOOLS.get(tool).contains("{B}");
        for (final String word : TOOLS.get(tool).split(" ")) {
            line.add(word.replace("{B}", in.resolve(damage + ".bam").toString())
                    .replace("{V}", in.resolve(damage + ".vcf.gz").toString())
                    .replace("{G}", in.resolve(reads ? "whole.bam" : "whole.vcf.gz").toString())
                    .replace("{F}", out.toString())
                    .replace("{O}", out.resolve("o").toString()));
        }
        String answer;
        Utils.resetRandomGenerator();
        try {
            final Object returned = new Main().instanceMain(line.toArray(new String[0]));
            answer = "ok " + ReferenceFilesDump.written(out, DIR) + " " + String.valueOf(returned).replace(out.toString(), "<out>");
        } catch (final Throwable e) {
            answer = e.getClass().getName() + ":" + ReferenceQueryDump.escape(
                    String.valueOf(e.getMessage()).replace(DIR.toString(), "<dir>"));
        }
        System.out.println("run " + tool + " " + damage + "\t" + answer);
        ReferenceFilesDump.remove(out);
    }
}
