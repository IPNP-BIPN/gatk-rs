/*
 * What each tool that reads a reference says of one that is not as it should be.
 *
 * The reference is opened by CachingIndexedFastaSequenceFile, which checks that the FASTA, its .fai,
 * its .dict and, block-compressed, its .gzi are there, and hands the rest to htsjdk; its bases are then
 * asked for by each tool in its own way, so the same damage ends one tool and not another. Here every
 * tool runs over every damage: a file absent, empty, cut or not what its name says, an index and a
 * dictionary that do not agree, and records on a contig, or past the end of one, that the reference has
 * not.
 *
 * Rows:
 *   file <name>=<base64>                 a file of the run's folder
 *   tool <name>\t<its command line, {R} being the reference>
 *   run <tool> <reference> <inputs>\t<ok, with the MD5 of what a text output holds | class:message>
 *
 * Usage: ReferenceFilesDump
 */
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMReadGroupRecord;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.util.BlockCompressedInputStream;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.BufferedReader;
import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.io.InputStream;
import java.io.StringReader;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.Base64;
import java.util.Comparator;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;
import java.util.stream.Collectors;
import java.util.zip.GZIPOutputStream;
import org.broadinstitute.hellbender.Main;
import org.broadinstitute.hellbender.utils.Utils;

public class ReferenceFilesDump {

    static final int FIRST = 2000;
    static final int SECOND = 500;
    static final Path DIR = Path.of("reference-files-dump").toAbsolutePath();

    /** The command lines: {R} the reference, {B} the BAM, {V} the VCF, {O} the output. */
    static final Map<String, String> TOOLS = new LinkedHashMap<>();

    static {
        TOOLS.put("CountReads", "-R {R} -I {B}");
        TOOLS.put("CountVariants", "-R {R} -V {V}");
        TOOLS.put("CountBasesInReference", "-R {R}");
        TOOLS.put("FastaReferenceMaker", "-R {R} -O {O}.fasta");
        TOOLS.put("FastaAlternateReferenceMaker", "-R {R} -V {V} -O {O}.fasta");
        TOOLS.put("ShiftFasta", "-R {R} -O {O}.fasta --shift-back-output {O}.chain");
        TOOLS.put("ComposeSTRTableFile", "-R {R} -O {O}.zip");
        TOOLS.put("PreprocessIntervals", "-R {R} -O {O}.interval_list --interval-merging-rule OVERLAPPING_ONLY");
        TOOLS.put("AnnotateIntervals", "-R {R} -L {L} -O {O}.tsv --interval-merging-rule OVERLAPPING_ONLY");
        TOOLS.put("CallableLoci", "-R {R} -I {B} -O {O}.bed --summary {O}.txt");
        TOOLS.put("Pileup", "-R {R} -I {B} -O {O}.txt");
        TOOLS.put("CheckPileup", "-R {R} -I {B} --pileup {P} -O {O}.txt");
        TOOLS.put("CollectAllelicCounts", "-R {R} -I {B} -L {L} -O {O}.tsv");
        TOOLS.put("CollectF1R2Counts", "-R {R} -I {B} -O {O}.tar.gz");
        TOOLS.put("DepthOfCoverage", "-R {R} -I {B} -L {L} -O {O}.txt");
        TOOLS.put("ASEReadCounter", "-R {R} -I {B} -V {V} -O {O}.txt");
        TOOLS.put("LeftAlignIndels", "-R {R} -I {B} -O {O}.bam");
        TOOLS.put("ReadAnonymizer", "-R {R} -I {B} -O {O}.bam");
        TOOLS.put("SplitNCigarReads", "-R {R} -I {B} -O {O}.bam");
        TOOLS.put("MethylationTypeCaller", "-R {R} -I {B} -O {O}.vcf");
        TOOLS.put("BaseRecalibrator", "-R {R} -I {B} --known-sites {V} -O {O}.txt");
        TOOLS.put("HaplotypeCaller", "-R {R} -I {B} -O {O}.vcf");
        TOOLS.put("Mutect2", "-R {R} -I {B} -O {O}.vcf");
        TOOLS.put("ValidateVariants", "-R {R} -V {V}");
        TOOLS.put("LeftAlignAndTrimVariants", "-R {R} -V {V} -O {O}.vcf");
        TOOLS.put("VariantAnnotator", "-R {R} -V {V} -O {O}.vcf -A ReferenceBases");
        TOOLS.put("VariantEval", "-R {R} --eval {V} -O {O}.txt -no-ev -EV CountVariants -ST CpG");
        TOOLS.put("SelectVariants", "-R {R} -V {V} -O {O}.vcf");
        TOOLS.put("CombineGVCFs", "-R {R} -V {V} -O {O}.vcf");
        TOOLS.put("GenotypeGVCFs", "-R {R} -V {V} -O {O}.vcf");
        TOOLS.put("ReblockGVCF", "-R {R} -V {V} -O {O}.vcf");
        TOOLS.put("UpdateVCFSequenceDictionary", "-R {R} -V {V} -O {O}.vcf --replace true");
    }

    /** The undamaged inputs alone, for ArgumentLimitsDump. */
    static void limits() throws Exception {
        final String first = bases(FIRST);
        final String second = bases(SECOND);
        final int next = 6 + FIRST + (FIRST + 59) / 60 + 6;
        final String dictionary = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:" + FIRST + "\n@SQ\tSN:chr2\tLN:" + SECOND + "\n";
        reference("good", "ref.fasta", wrapped("chr1", first) + wrapped("chr2", second),
                "chr1\t" + FIRST + "\t6\t60\t61\nchr2\t" + SECOND + "\t" + next + "\t60\t61\n", dictionary);
        inputs("same", first, second, List.of("chr1", "chr2"), FIRST);
        text("in/list.interval_list", dictionary + "chr1\t101\t300\t+\ta\nchr2\t1\t100\t+\tb\n");
        text("in/pileup.pileup", "chr1 150 " + first.charAt(149) + " " + first.charAt(149) + " I\n");
    }

    static final Random RANDOM = new Random(17);
    static final Map<String, String> REFERENCES = new LinkedHashMap<>();

    public static void main(final String[] args) throws Exception {
        empty();
        Files.createDirectories(DIR.resolve("in"));
        final String first = bases(FIRST);
        final String second = bases(SECOND);
        final String fasta = wrapped("chr1", first) + wrapped("chr2", second);
        final int next = 6 + FIRST + (FIRST + 59) / 60 + 6;
        final String index = "chr1\t" + FIRST + "\t6\t60\t61\nchr2\t" + SECOND + "\t" + next + "\t60\t61\n";
        final String dictionary = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:" + FIRST + "\n@SQ\tSN:chr2\tLN:" + SECOND + "\n";
        references(fasta, index, dictionary);

        inputs("same", first, second, List.of("chr1", "chr2"), FIRST);
        inputs("longer", first + bases(400), second, List.of("chr1", "chr2"), FIRST + 400);
        inputs("other", first, second, List.of("chr1", "chr3"), FIRST);
        text("in/list.interval_list", dictionary + "chr1\t101\t300\t+\ta\nchr2\t1\t100\t+\tb\n");
        text("in/pileup.pileup", "chr1 150 " + first.charAt(149) + " " + first.charAt(149) + " I\n");

        try (final var files = Files.walk(DIR.resolve("in"))) {
            for (final Path file : files.filter(Files::isRegularFile).sorted().toList()) {
                System.out.println("file " + DIR.resolve("in").relativize(file) + "="
                        + Base64.getEncoder().encodeToString(Files.readAllBytes(file)));
            }
        }
        for (final Map.Entry<String, String> tool : TOOLS.entrySet()) {
            System.out.println("tool " + tool.getKey() + "\t" + tool.getValue());
        }
        for (final String tool : TOOLS.keySet()) {
            for (final String reference : REFERENCES.keySet()) {
                run(tool, reference, "same");
            }
            for (final String inputs : List.of("longer", "other")) {
                run(tool, "good", inputs);
            }
        }
    }

    /** The references, each in a folder of its own: `good`, and the others with one thing changed. */
    static void references(final String fasta, final String index, final String dictionary) throws Exception {
        reference("good", "ref.fasta", fasta, index, dictionary);
        reference("absent", "ref.fasta", null, index, dictionary);
        reference("no-index", "ref.fasta", fasta, null, dictionary);
        reference("no-dictionary", "ref.fasta", fasta, index, null);
        reference("neither", "ref.fasta", fasta, null, null);
        reference("extension", "ref.text", fasta, index, dictionary);
        reference("empty", "ref.fasta", "", index, dictionary);
        reference("cut", "ref.fasta", fasta.substring(0, 700), index, dictionary);
        reference("index-empty", "ref.fasta", fasta, "", dictionary);
        reference("index-text", "ref.fasta", fasta, "not an index\n", dictionary);
        reference("index-columns", "ref.fasta", fasta, "chr1\t2000\t6\n", dictionary);
        reference("index-letters", "ref.fasta", fasta, index.replace("\t60\t", "\tsixty\t"), dictionary);
        reference("index-short", "ref.fasta", fasta, index.substring(0, index.indexOf('\n') + 1), dictionary);
        reference("index-name", "ref.fasta", fasta, index.replace("chr2", "chr9"), dictionary);
        reference("index-size", "ref.fasta", fasta, index.replace("chr1\t2000", "chr1\t1000"), dictionary);
        reference("index-more", "ref.fasta", fasta, index + "chr3\t10\t6\t60\t61\n", dictionary);
        reference("index-zero", "ref.fasta", fasta, index.replace("\t60\t61", "\t0\t0"), dictionary);
        reference("both-long", "ref.fasta", fasta, index.replace("chr2\t500", "chr2\t900"),
                dictionary.replace("LN:500", "LN:900"));
        reference("both-short", "ref.fasta", fasta, index.substring(0, index.indexOf('\n') + 1),
                dictionary.substring(0, dictionary.indexOf("@SQ\tSN:chr2")));
        reference("dictionary-empty", "ref.fasta", fasta, index, "");
        reference("dictionary-text", "ref.fasta", fasta, index, "not a dictionary\n");
        reference("dictionary-short", "ref.fasta", fasta, index,
                dictionary.substring(0, dictionary.indexOf("@SQ\tSN:chr2")));

        reference("folder", "ref.fasta", null, index, dictionary);
        Files.createDirectories(DIR.resolve("in/folder/ref.fasta"));
        final ByteArrayOutputStream blocks = new ByteArrayOutputStream();
        try (final BlockCompressedOutputStream out = new BlockCompressedOutputStream(blocks, (Path) null)) {
            out.write(fasta.getBytes(StandardCharsets.UTF_8));
        }
        reference("blocks-no-gzi", "ref.fasta.gz", null, index, dictionary);
        Files.write(DIR.resolve("in/blocks-no-gzi/ref.fasta.gz"), blocks.toByteArray());
        reference("blocks", "ref.fasta.gz", null, index, dictionary);
        Files.write(DIR.resolve("in/blocks/ref.fasta.gz"), blocks.toByteArray());
        Files.write(DIR.resolve("in/blocks/ref.fasta.gz.gzi"), new byte[8]);
        reference("gzip", "ref.fasta.gz", null, index, dictionary);
        final ByteArrayOutputStream plain = new ByteArrayOutputStream();
        try (final GZIPOutputStream out = new GZIPOutputStream(plain)) {
            out.write(fasta.getBytes(StandardCharsets.UTF_8));
        }
        Files.write(DIR.resolve("in/gzip/ref.fasta.gz"), plain.toByteArray());
    }

    static void reference(final String name, final String file, final String fasta, final String index,
                          final String dictionary) throws Exception {
        REFERENCES.put(name, "in/" + name + "/" + file);
        Files.createDirectories(DIR.resolve("in/" + name));
        if (fasta != null) {
            text("in/" + name + "/" + file, fasta);
        }
        if (index != null) {
            text("in/" + name + "/" + file + ".fai", index);
        }
        if (dictionary != null) {
            text("in/" + name + "/ref.dict", dictionary);
        }
    }

    /** A BAM, and a GVCF's records in a VCF, over contigs of these names, the first `length` long. */
    static void inputs(final String name, final String first, final String second, final List<String> contigs,
                       final int length) throws Exception {
        final SAMFileHeader header = new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord(contigs.get(0), length));
        header.addSequence(new SAMSequenceRecord(contigs.get(1), SECOND));
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg");
        group.setSample("s");
        group.setPlatform("ILLUMINA");
        header.addReadGroup(group);
        final Path bam = DIR.resolve("in/" + name + ".bam");
        try (final SAMFileWriter out = new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, false, bam)) {
            for (int contig = 0; contig < 2; contig++) {
                final String bases = contig == 0 ? first : second;
                for (int start = 101; start + 50 <= bases.length(); start += 7) {
                    final SAMRecord read = new SAMRecord(header);
                    final byte[] own = bases.substring(start - 1, start + 49).getBytes(StandardCharsets.UTF_8);
                    // A base of position 200, and of 2,180, that is not the reference's.
                    for (final int at : new int[] {200, 2180}) {
                        if (at >= start && at < start + 50) {
                            own[at - start] = (byte) (own[at - start] == 'A' ? 'C' : 'A');
                        }
                    }
                    read.setReadName("r" + contig + "_" + start);
                    read.setReferenceIndex(contig);
                    read.setAlignmentStart(start);
                    read.setCigarString("50M");
                    read.setReadBases(own);
                    read.setBaseQualityString("I".repeat(50));
                    read.setMappingQuality(60);
                    read.setAttribute("RG", "rg");
                    out.addAlignment(read);
                }
            }
        }
        final StringBuilder vcf = new StringBuilder("##fileformat=VCFv4.2\n"
                + "##ALT=<ID=NON_REF,Description=\"n\">\n"
                + "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n"
                + "##INFO=<ID=MQ_DP,Number=1,Type=Integer,Description=\"d\">\n"
                + "##INFO=<ID=RAW_MQandDP,Number=2,Type=Integer,Description=\"d\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n"
                + "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">\n"
                + "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n"
                + "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n"
                + "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"p\">\n"
                + "##contig=<ID=" + contigs.get(0) + ",length=" + length + ">\n"
                + "##contig=<ID=" + contigs.get(1) + ",length=" + SECOND + ">\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n");
        for (final int at : new int[] {200, 640, 1990, 2180}) {
            if (at <= length) {
                vcf.append(record(contigs.get(0), first, at));
            }
        }
        vcf.append(record(contigs.get(1), second, 50));
        text("in/" + name + ".vcf", vcf.toString());
        index(DIR.resolve("in/" + name + ".vcf"));
    }

    /** IndexFeatureFile on a file dated 2023: a Tribble index holds the date, and a golden may not change with it. */
    static void index(final Path file) throws Exception {
        Files.setLastModifiedTime(file, java.nio.file.attribute.FileTime.fromMillis(1_700_000_000_000L));
        new Main().instanceMain(new String[] {"IndexFeatureFile", "-I", file.toString(), "--QUIET"});
    }

    static String record(final String contig, final String bases, final int at) {
        final char base = bases.charAt(at - 1);
        return contig + "\t" + at + "\t.\t" + base + "\t" + (base == 'A' ? 'C' : 'A') + ",<NON_REF>\t90\t.\t"
                + "DP=30;RAW_MQandDP=108000,30\tGT:AD:DP:GQ:PL\t0/1:15,15,0:30:99:400,0,400,445,445,890\n";
    }

    static void run(final String tool, final String reference, final String inputs) throws Exception {
        final Path out = DIR.resolve("out");
        Files.createDirectories(out);
        final List<String> line = new ArrayList<>(List.of(tool));
        for (final String word : TOOLS.get(tool).split(" ")) {
            line.add(word.replace("{R}", DIR.resolve(REFERENCES.get(reference)).toString())
                    .replace("{B}", DIR.resolve("in/" + inputs + ".bam").toString())
                    .replace("{V}", DIR.resolve("in/" + inputs + ".vcf").toString())
                    .replace("{L}", DIR.resolve("in/list.interval_list").toString())
                    .replace("{P}", DIR.resolve("in/pileup.pileup").toString())
                    .replace("{O}", out.resolve("o").toString()));
        }
        if (!inputs.equals("same")) {
            line.addAll(List.of("--disable-sequence-dictionary-validation", "true"));
        }
        String answer;
        // As in a process of its own.
        Utils.resetRandomGenerator();
        try {
            new Main().instanceMain(line.toArray(new String[0]));
            answer = "ok " + written(out, DIR);
        } catch (final Throwable e) {
            answer = e.getClass().getName() + ":" + ReferenceQueryDump.escape(
                    String.valueOf(e.getMessage()).replace(DIR.toString(), "<dir>"));
        }
        System.out.println("run " + tool + " " + reference + " " + inputs + "\t" + answer);
        remove(out);
    }

    /** The part files of a folder, without Hadoop's checksums, as files beside it. */
    static void flatten(final Path out) throws Exception {
        for (final Path folder : Files.list(out).filter(Files::isDirectory).toList()) {
            for (final Path file : Files.list(folder).toList()) {
                if (!file.getFileName().toString().startsWith(".")) {
                    Files.move(file, out.resolve(folder.getFileName() + "-" + file.getFileName()));
                }
            }
            remove(folder);
        }
    }

    /** The MD5 of the text outputs' lines but for the headers', or a dash where there is none. */
    static String written(final Path out, final Path root) throws Exception {
        final StringBuilder all = new StringBuilder();
        try (final var files = Files.list(out)) {
            for (final Path file : files.sorted().toList()) {
                final String name = file.getFileName().toString();
                // A tar has the dates of what it holds.
                if (name.matches(".*\\.(bai|idx|zip|pdf|tar\\.gz)")) {
                    continue;
                }
                all.append(name).append('\n');
                byte[] bytes = Files.readAllBytes(file);
                boolean binary = name.matches(".*\\.(bam|cram|tbi|sbi|index)");
                if (name.endsWith(".cram")) {
                    // Without the file's name, that the definition of the file has for an id.
                    bytes = java.util.Arrays.copyOfRange(bytes, 26, bytes.length);
                }
                if (name.endsWith(".sbi")) {
                    // Without the length of the compressed file and the offsets in it.
                    bytes = java.util.Arrays.copyOfRange(bytes, 12, 68);
                }
                if (name.matches(".*\\.(bam|gz|tbi)")) {
                    final int read = readable(bytes);
                    // A file that is not read to its end is no text.
                    binary |= read < bytes.length;
                    bytes = inflated(bytes, read);
                }
                if (binary) {
                    // Past the text of a BAM's header, which holds the command line.
                    final int from = name.endsWith(".bam") && bytes.length > 8 && bytes[0] == 'B'
                            ? 8 + ByteBuffer.wrap(bytes).order(ByteOrder.LITTLE_ENDIAN).getInt(4) : 0;
                    all.append(new String(bytes, from, bytes.length - from, StandardCharsets.ISO_8859_1));
                    continue;
                }
                all.append(new BufferedReader(new StringReader(new String(bytes, StandardCharsets.ISO_8859_1))).lines()
                        .filter(text -> !text.startsWith("##") && !text.startsWith("@") && !text.startsWith("#:GATK")
                                && !text.startsWith("# Started on: "))
                        .map(text -> text.replace(root.toString(), "<dir>") + "\n").collect(Collectors.joining()));
            }
        }
        if (all.length() == 0) {
            return "-";
        }
        final byte[] digest = MessageDigest.getInstance("MD5").digest(all.toString().getBytes(StandardCharsets.ISO_8859_1));
        final StringBuilder hex = new StringBuilder();
        for (final byte one : digest) {
            hex.append(String.format("%02x", one));
        }
        return hex.toString();
    }

    /** Where the first block of a file that does not read starts. */
    static int readable(final byte[] file) {
        int at = 0;
        while (file.length - at >= 18) {
            final int size = (file[at + 16] & 0xff) + ((file[at + 17] & 0xff) << 8) + 1;
            if (size > file.length - at) {
                break;
            }
            final ByteArrayInputStream block = new ByteArrayInputStream(file, at, size);
            try (final BlockCompressedInputStream in = new BlockCompressedInputStream(block)) {
                in.setCheckCrcs(true);
                in.readAllBytes();
            } catch (final Exception e) {
                break;
            }
            at += size;
        }
        return at;
    }

    /** What the blocks of a file hold up to {@code read}, then the file itself. */
    static byte[] inflated(final byte[] file, final int read) throws Exception {
        final ByteArrayOutputStream all = new ByteArrayOutputStream();
        for (int at = 0; at < read; at += (file[at + 16] & 0xff) + ((file[at + 17] & 0xff) << 8) + 1) {
            final int size = (file[at + 16] & 0xff) + ((file[at + 17] & 0xff) << 8) + 1;
            // A stream of its own for each, as an empty block ends the reading of one.
            try (final InputStream in = new BlockCompressedInputStream(new ByteArrayInputStream(file, at, size))) {
                in.transferTo(all);
            }
        }
        all.write(file, read, file.length - read);
        return all.toByteArray();
    }

    static String wrapped(final String name, final String bases) {
        final StringBuilder text = new StringBuilder(">" + name + "\n");
        for (int at = 0; at < bases.length(); at += 60) {
            text.append(bases, at, Math.min(at + 60, bases.length())).append('\n');
        }
        return text.toString();
    }

    static String bases(final int length) {
        return RANDOM.ints(length, 0, 4).mapToObj(one -> "" + "ACGT".charAt(one)).collect(Collectors.joining());
    }

    static void text(final String name, final String text) throws Exception {
        Files.writeString(DIR.resolve(name), text, StandardCharsets.UTF_8);
    }

    static void empty() throws Exception {
        remove(DIR);
        Files.createDirectories(DIR);
    }

    static void remove(final Path path) throws Exception {
        if (!Files.exists(path)) {
            return;
        }
        try (final var files = Files.walk(path)) {
            for (final Path file : files.sorted(Comparator.reverseOrder()).toList()) {
                Files.delete(file);
            }
        }
    }
}
