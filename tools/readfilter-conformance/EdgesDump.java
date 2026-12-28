/*
 * Runs where one side of a bound, a cut file or a filter of the header decides the answer, that no
 * covering array and no replayed test reaches. Each was written for a change of the port's code that
 * every other comparison let through (docs/mutants.md).
 *
 * Rows:
 *   file <name>=<base64>      a file of the run's folder
 *   tool <case>\t<its command line, {I} being the folder and {O} the output>
 *   run <case>\t<ok, with the MD5 of what a text output holds, and what the tool returned | class:message>
 *
 * Usage: EdgesDump
 */
import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.ByteArrayOutputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Base64;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.broadinstitute.hellbender.Main;
import org.broadinstitute.hellbender.utils.Utils;

public class EdgesDump {

    static final int LONG = 400_000;
    static final Path DIR = Path.of("edges-dump").toAbsolutePath();
    static final Map<String, String> CASES = new LinkedHashMap<>();

    static final String GVCF = "##fileformat=VCFv4.2\n"
            + "##ALT=<ID=NON_REF,Description=\"n\">\n"
            + "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n"
            + "##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n"
            + "##INFO=<ID=RAW_MQandDP,Number=2,Type=Integer,Description=\"d\">\n"
            + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n"
            + "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">\n"
            + "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n"
            + "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n"
            + "##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"m\">\n"
            + "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"p\">\n"
            + "##contig=<ID=chr1,length=" + LONG + ">\n##contig=<ID=chr2,length=500>\n"
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n";

    public static void main(final String[] args) throws Exception {
        ReferenceFilesDump.remove(DIR);
        Files.createDirectories(DIR.resolve("in"));
        // The same 6,000 bases over and over, which a compressed golden holds once.
        final String one = bases(6000, 3).repeat(LONG / 6000 + 1).substring(0, LONG);
        final String two = bases(500, 5);

        // The reference ends in the middle of chr1, past the first 262,144 bases a reader may hold.
        final String fasta = ReferenceFilesDump.wrapped("chr1", one) + ReferenceFilesDump.wrapped("chr2", two);
        final int lines = (LONG + 59) / 60;
        final String index = "chr1\t" + LONG + "\t6\t60\t61\n"
                + "chr2\t500\t" + (6 + LONG + lines + 6) + "\t60\t61\n";
        final String dictionary = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:" + LONG + "\n@SQ\tSN:chr2\tLN:500\n";
        for (final String name : List.of("whole", "cut")) {
            text(name + ".fasta", name.equals("cut") ? fasta.substring(0, 267_389) : fasta);
            text(name + ".fasta.fai", index);
            text(name + ".dict", dictionary);
        }
        final String near = call("chr1", one, 200);
        final String block = "chr1\t350000\t.\t" + one.charAt(349_999) + "\t<NON_REF>\t.\t.\tEND=350050\t"
                + "GT:DP:GQ:MIN_DP:PL\t0/0:30:60:30:0,60,900\n";
        gvcf("far-call", near + call("chr1", one, 350_000));
        // Within 65,536 bases of each other, and the second past the end of the cut one.
        gvcf("near-calls", call("chr1", one, 230_000) + call("chr1", one, 264_000));
        gvcf("far-block", near + block);
        gvcf("other-contig", near + call("chr2", two, 200));
        for (final int past : new int[] {0, 1, 10, 11}) {
            final int at = LONG + past;
            gvcf("past-" + past, near + "chr1\t" + at + "\t.\tA\tC,<NON_REF>\t90\t.\tDP=30;RAW_MQandDP=108000,30\t"
                    + "GT:AD:DP:GQ:PL\t0/1:15,15,0:30:99:400,0,400,445,445,890\n");
            gvcf("block-past-" + past, near + "chr1\t" + at + "\t.\tA\t<NON_REF>\t.\t.\tEND=" + at + "\t"
                    + "GT:DP:GQ:MIN_DP:PL\t0/0:30:60:30:0,60,900\n");
        }
        for (final String input : List.of("far-call", "far-block", "near-calls", "other-contig")) {
            for (final String reference : List.of("whole", "cut")) {
                add("genotype-" + input + "-" + reference,
                        "GenotypeGVCFs -R {I}/" + reference + ".fasta -V {I}/" + input + ".vcf -O {O}.vcf");
            }
        }
        for (final int past : new int[] {0, 1, 10, 11}) {
            for (final String kind : List.of("", "block-")) {
                add("genotype-" + kind + "past-" + past,
                        "GenotypeGVCFs -R {I}/whole.fasta -V {I}/" + kind + "past-" + past + ".vcf -O {O}.vcf");
            }
        }

        // The header's read filters.
        final String header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:" + LONG + "\n@SQ\tSN:chr2\tLN:500\n"
                + "@RG\tID:a\tSM:s\tLB:one\tPL:ILLUMINA\tPU:lane.1\n@RG\tID:b\tSM:t\tLB:two\tPL:SOLID\tPU:lane.2\n";
        final StringBuilder reads = new StringBuilder(header);
        for (int at = 101; at < 400; at += 10) {
            reads.append(read("r" + at, "chr1", at, one, at % 20 == 1 ? "a" : "b"));
        }
        sam("reads", reads.toString());
        for (final String filter : List.of("LibraryReadFilter --library one", "SampleReadFilter --sample t",
                "PlatformReadFilter --platform-filter-name SOLID",
                "PlatformUnitReadFilter --black-listed-lanes lane.1",
                "ReadGroupBlackListReadFilter --read-group-black-list LB:two",
                "IntervalOverlapReadFilter --keep-intervals chr1:1-150",
                "IntervalOverlapReadFilter --keep-intervals chr9:1-150")) {
            add("filter-" + filter.replace(' ', '_'), "CountReads -I {I}/reads.bam --read-filter " + filter);
        }

        // A file of another kind where variants are asked for, and one that is no block-compressed file.
        text("in.bed", "chr1\t10\t20\tname\n");
        Files.write(DIR.resolve("in/empty.bed.gz"), new byte[0]);
        Files.write(DIR.resolve("in/empty.vcf.gz"), new byte[0]);
        Files.write(DIR.resolve("in/cut.bed.gz"), java.util.Arrays.copyOf(blocks("chr1\t10\t20\n".repeat(500)), 60));
        add("variants-bed", "CountVariants -V {I}/in.bed");
        add("variants-bed-select", "SelectVariants -V {I}/in.bed -O {O}.vcf");
        final byte[] beds = blocks("chr1\t10\t20\n".repeat(20_000));
        // Whole in its first block, and damaged in the one after it.
        beds[(beds[16] & 0xff) + ((beds[17] & 0xff) << 8) + 60] ^= 0x55;
        Files.write(DIR.resolve("in/second.bed.gz"), beds);
        final ByteArrayOutputStream plain = new ByteArrayOutputStream();
        try (final var out = new java.util.zip.GZIPOutputStream(plain)) {
            out.write("chr1\t10\t20\n".getBytes(StandardCharsets.UTF_8));
        }
        Files.write(DIR.resolve("in/gzip.bed.gz"), plain.toByteArray());
        Files.write(DIR.resolve("in/eof.bed.gz"), blocks(""));
        final StringBuilder varied = new StringBuilder();
        for (int at = 0; at < 3000; at++) {
            varied.append("chr1\t").append(at * 7).append('\t').append(at * 7 + 5 + at % 13).append('\n');
        }
        final byte[] half = blocks(varied.toString());
        Files.write(DIR.resolve("in/half.bed.gz"), java.util.Arrays.copyOf(half, 4000));
        // Either side of the 8,192 characters a reader takes before it looks at the header.
        Files.write(DIR.resolve("in/shorter.bed.gz"), java.util.Arrays.copyOf(half, 3055));
        Files.write(DIR.resolve("in/longer.bed.gz"), java.util.Arrays.copyOf(half, 3056));
        half[4000] ^= 0x55;
        Files.write(DIR.resolve("in/first.bed.gz"), half);
        for (final String name : List.of("empty.bed.gz", "empty.vcf.gz", "cut.bed.gz", "second.bed.gz", "gzip.bed.gz",
                "eof.bed.gz", "half.bed.gz", "first.bed.gz", "shorter.bed.gz", "longer.bed.gz")) {
            add("index-" + name, "IndexFeatureFile -I {I}/" + name + " -O {O}.tbi");
            add("features-" + name, "VariantFiltration -V {I}/far-call.vcf --mask {I}/" + name + " -O {O}.vcf");
            add("intervals-" + name, "CountReads -I {I}/reads.bam -L {I}/" + name);
        }

        // A mask and an evidence file whose index is good, and one line or one block of them is not.
        for (final String kind : List.of("bed", "baf.txt")) {
            final StringBuilder many = new StringBuilder();
            for (int at = 0; at < 5700; at++) {
                many.append("chr1\t").append(100_000 + at * 47).append('\t')
                        .append(kind.equals("bed") ? 100_010 + at * 47 : "0.5").append('\t').append("m".repeat(96)).append('\n');
            }
            final String text = many.toString();
            final byte[] good = blocks(text);
            // Past the 512,000 characters its reader takes as it opens it: the tenth block, where the line is.
            int tenth = 0;
            for (int passed = 0; passed < 9; passed++) {
                tenth += (good[tenth + 16] & 0xff) + ((good[tenth + 17] & 0xff) << 8) + 1;
            }
            final byte[] torn = good.clone();
            torn[tenth + 60] ^= 0x55;
            final byte[] magic = good.clone();
            magic[tenth] ^= 0x55;
            final byte[] small = good.clone();
            small[tenth + 16] = 3;
            small[tenth + 17] = 0;
            final Map<String, byte[]> files = new LinkedHashMap<>();
            files.put("good", good);
            files.put("word", blocks(text.replace("\t349993\t", "\t3499x3\t")));
            files.put("torn", torn);
            files.put("magic", magic);
            files.put("small", small);
            files.put("cut", java.util.Arrays.copyOf(good, tenth + 60));
            files.put("stub", java.util.Arrays.copyOf(good, tenth + 7));
            files.put("ended", java.util.Arrays.copyOf(good, tenth));
            for (final var file : files.entrySet()) {
                final String path = "index-" + file.getKey() + "." + kind + ".gz";
                Files.write(DIR.resolve("in/" + path), file.getValue());
                new Main().instanceMain(new String[] {"IndexFeatureFile", "-I", DIR.resolve("in/index-good." + kind + ".gz").toString(),
                        "-O", DIR.resolve("in/" + path + ".tbi").toString()});
                add("features-" + path, kind.equals("bed")
                        ? "VariantFiltration -V {I}/far-call.vcf --mask {I}/" + path + " -O {O}.vcf"
                        : "PrintSVEvidence -F {I}/" + path + " -L chr1:349000-351000 --sequence-dictionary {I}/whole.dict"
                                + " -O {O}.baf.txt");
            }
        }

        // An index of a reference that does not read, or is another's.
        final Map<String, String> indexes = new LinkedHashMap<>();
        indexes.put("good", "chr1\t300\t6\t60\t61\n");
        indexes.put("huge", "chr1\t99999999999999999999\t6\t60\t61\n");
        indexes.put("wide", "chr1\t300\t6\t99999999999\t61\n");
        indexes.put("four", "chr1\t300\t6\t60\n");
        indexes.put("twice", "chr1\t300\t6\t60\t61\nchr1\t300\t6\t60\t61\n");
        indexes.put("unended", "chr1\t300\t6\t60\t61");
        indexes.put("other", "chr2\t300\t6\t60\t61\n");
        indexes.put("longer", "chr1\t301\t6\t60\t61\n");
        indexes.put("more", "chr1\t300\t6\t60\t61\nchr2\t300\t317\t60\t61\n");
        for (final var of : indexes.entrySet()) {
            text("fai-" + of.getKey() + ".fasta", ReferenceFilesDump.wrapped("chr1", one.substring(0, 300)));
            text("fai-" + of.getKey() + ".fasta.fai", of.getValue());
            text("fai-" + of.getKey() + ".dict", "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:300\n");
            add("fai-" + of.getKey(), "CountReads -I {I}/past0.bam -R {I}/fai-" + of.getKey() + ".fasta");
        }

        // Shards whose name says they are block-compressed, and a record the conventional way cannot read.
        text("plain.vcf.gz", GVCF + near);
        Files.write(DIR.resolve("in/shard1.vcf.gz"), blocks(GVCF + near));
        Files.write(DIR.resolve("in/shard2.vcf.gz"), blocks(GVCF + call("chr2", two, 200)));
        Files.write(DIR.resolve("in/bad.vcf.gz"), blocks(GVCF + "chr2\tnowhere\t.\tA\tC\t.\t.\t.\tGT\t0/1\n"));
        final ByteArrayOutputStream zipped = new ByteArrayOutputStream();
        try (final var out = new java.util.zip.GZIPOutputStream(zipped)) {
            out.write((GVCF + call("chr2", two, 200)).getBytes(StandardCharsets.UTF_8));
        }
        Files.write(DIR.resolve("in/gzipped.vcf.gz"), zipped.toByteArray());
        for (final String type : List.of("BLOCK", "CONVENTIONAL", "AUTOMATIC")) {
            for (final String second : List.of("shard2", "plain", "bad", "gzipped")) {
                add("gather-" + type + "-" + second, "GatherVcfsCloud -I {I}/shard1.vcf.gz -I {I}/" + second
                        + ".vcf.gz -O {O}.vcf.gz --gather-type " + type
                        // Its places depend on the deflater.
                        + (type.equals("CONVENTIONAL") ? " --create-output-variant-index false" : ""));
            }
            add("gather-" + type + "-plain-first", "GatherVcfsCloud -I {I}/plain.vcf.gz -I {I}/shard2.vcf.gz"
                    + " -O {O}.vcf.gz --gather-type " + type);
        }

        // Loci on an N of the reference.
        final String holes = one.substring(0, 199) + "N".repeat(20) + one.substring(219, 3000);
        text("holes.fasta", ReferenceFilesDump.wrapped("chr1", holes));
        text("holes.fasta.fai", "chr1\t3000\t6\t60\t61\n");
        text("holes.dict", "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:3000\n");
        final StringBuilder shallow = new StringBuilder("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:3000\n"
                + "@RG\tID:a\tSM:s\tLB:one\tPL:ILLUMINA\n");
        for (int at = 101; at < 400; at += 10) {
            shallow.append(read("r" + at, "chr1", at, one, "a"));
        }
        sam("shallow", shallow.toString());
        for (final String option : List.of("", " --include-ref-n-sites")) {
            add("depth" + option.replace(' ', '-'), "DepthOfCoverage -R {I}/holes.fasta -I {I}/shallow.bam"
                    + " -L chr1:150-300 -O {O}" + option);
        }

        // Reads that go past the end of their contig, by a base and by more.
        text("short.fasta", ReferenceFilesDump.wrapped("chr1", one.substring(0, 300)));
        text("short.fasta.fai", "chr1\t300\t6\t60\t61\n");
        text("short.dict", "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:300\n");
        for (int past = 0; past <= 3; past++) {
            sam("past" + past, "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:300\n@RG\tID:a\tSM:s\tLB:one\tPL:ILLUMINA\n"
                    + read("r", "chr1", 251 + past, one, "a"));
            add("f1r2-past-" + past, "CollectF1R2Counts -R {I}/short.fasta -I {I}/past" + past + ".bam -O {O}.tar.gz"
                    + " --read-validation-stringency SILENT --disable-tool-default-read-filters");
        }

        // The callers' own bounds.
        for (final String bound : List.of("--base-quality-score-threshold 6", "--base-quality-score-threshold 5",
                "--sample-ploidy 0", "--sample-ploidy 1", "--indel-size-to-eliminate-in-ref-model 0",
                "--allele-informative-reads-overlap-margin 0", "--alm-path {O}.alm --alm-interval chr1:nowhere",
                "--alm-path {O}.alm --alm-interval chr1:300-200", "--alm-path {O}.alm --alm-interval chr1:0-200",
                "--alm-path {O}.alm --alm-interval chr1:200-", "--alm-path {O}.alm --alm-interval chr1:150+",
                "--alm-path {O}.alm --alm-interval chr1:1,50-2,00")) {
            add("caller-" + bound.replace(' ', '_'),
                    "HaplotypeCaller -R {I}/whole.fasta -I {I}/reads.bam -L chr1:150-300 -O {O}.vcf " + bound);
        }

        // More of --debug-assembly-variants-out than the 128 KiB its writer, never closed on Spark, holds
        // back: the name of the contig makes each record a long one.
        final String wide = "c".repeat(600);
        final String busy = one.substring(0, 12_000);
        text("busy.fasta", ReferenceFilesDump.wrapped(wide, busy));
        text("busy.fasta.fai", wide + "\t12000\t602\t60\t61\n");
        text("busy.dict", "@HD\tVN:1.6\n@SQ\tSN:" + wide + "\tLN:12000\n");
        sam("busy", "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:" + wide + "\tLN:12000\n"
                + "@RG\tID:a\tSM:s\tLB:one\tPL:ILLUMINA\n" + halves(wide, busy, at -> at % 40 == 20, 101, 11_801));
        add("spark-variants", "HaplotypeCallerSpark -R {I}/busy.fasta -I {I}/busy.bam -O {O}.vcf"
                + " --debug-assembly-variants-out {O}.debug.vcf --spark-master local[1]");

        add("caller-spark-interval", "HaplotypeCallerSpark -R {I}/whole.fasta -I {I}/reads.bam -L chr1:150-300"
                + " -O {O}.vcf --alm-path {O}.alm --alm-interval chr1:nowhere --spark-master local[1]");

        // Regions over the shards of 300 bases, some of which no read is in.
        final java.util.function.IntPredicate variants = at -> at > 1000 && (at % 300 == 3 || at % 300 == 297);
        sam("gaps", header.replace("SM:t", "SM:s") + halves("chr1", one, variants, 1001, 2101) + halves("chr1", one, variants, 4001, 5101));
        for (final String mode : List.of("", " --strict", " --shuffle", " --strict --shuffle")) {
            for (final String more : List.of("", " -ERC GVCF")) {
                add("spark-shards" + (mode + more).replace(' ', '-'), "HaplotypeCallerSpark -R {I}/whole.fasta"
                        + " -I {I}/gaps.bam -L chr1:1-6000 --read-shard-size 300 -O {O}.vcf --create-output-variant-index"
                        + " false --debug-assembly-region-state {O}.state --spark-master local[1]" + mode + more);
            }
        }

        for (final var file : Files.list(DIR.resolve("in")).sorted().toList()) {
            System.out.println("file " + file.getFileName() + "=" + Base64.getEncoder().encodeToString(Files.readAllBytes(file)));
        }
        CASES.forEach((name, line) -> System.out.println("tool " + name + "\t" + line));
        for (final String name : CASES.keySet()) {
            run(name);
        }
    }

    static void add(final String name, final String line) {
        CASES.put(name.replace("{O}", "o"), line);
    }

    static void run(final String name) throws Exception {
        final Path out = DIR.resolve("out");
        Files.createDirectories(out);
        final List<String> line = new ArrayList<>();
        for (final String word : CASES.get(name).split(" ")) {
            line.add(word.replace("{I}", DIR.resolve("in").toString()).replace("{O}", out.resolve("o").toString()));
        }
        String answer;
        Utils.resetRandomGenerator();
        try {
            final Object returned = new Main().instanceMain(line.toArray(new String[0]));
            answer = "ok " + ReferenceFilesDump.written(out, DIR) + " "
                    + ReferenceQueryDump.escape(String.valueOf(returned).replace(out.toString(), "<out>"));
        } catch (final Throwable e) {
            answer = e.getClass().getName() + ":"
                    + ReferenceQueryDump.escape(String.valueOf(e.getMessage()).replace(DIR.toString(), "<dir>"));
            if (name.startsWith("caller-")) {
                System.out.println("left " + name + "\t" + ReferenceFilesDump.written(out, DIR));
            }
        }
        System.out.println("run " + name + "\t" + answer);
        ReferenceFilesDump.remove(out);
    }

    static String call(final String contig, final String bases, final int at) {
        return ReferenceFilesDump.record(contig, bases, at);
    }

    static void gvcf(final String name, final String records) throws Exception {
        text(name + ".vcf", GVCF + records);
        ReferenceFilesDump.index(DIR.resolve("in/" + name + ".vcf"));
    }

    static String read(final String name, final String contig, final int start, final String bases, final String group) {
        return name + "\t0\t" + contig + "\t" + start + "\t60\t50M\t*\t0\t0\t" + bases.substring(start - 1, start + 49)
                + "\t" + "I".repeat(50) + "\tRG:Z:" + group + "\n";
    }

    /** Reads of 50 bases every five, each second one with another base where `varies` says so. */
    static String halves(final String contig, final String bases, final java.util.function.IntPredicate varies,
            final int from, final int to) {
        final StringBuilder other = new StringBuilder(bases);
        for (int at = from; at < to + 50; at++) {
            if (varies.test(at)) {
                other.setCharAt(at - 1, "CGTA".charAt("ACGT".indexOf(bases.charAt(at - 1))));
            }
        }
        final StringBuilder reads = new StringBuilder();
        for (int at = from; at < to; at += 5) {
            reads.append(read("h" + at, contig, at, at % 10 == 1 ? bases : other.toString(), "a"));
        }
        return reads.toString();
    }

    /** A BAM and its index from the text of a SAM. */
    static void sam(final String name, final String text) throws Exception {
        final var silent = htsjdk.samtools.SamReaderFactory.makeDefault()
                .validationStringency(htsjdk.samtools.ValidationStringency.SILENT);
        try (final var in = silent.open(htsjdk.samtools.SamInputResource.of(
                new java.io.ByteArrayInputStream(text.getBytes(StandardCharsets.UTF_8))));
             final var out = new htsjdk.samtools.SAMFileWriterFactory().setCreateIndex(true)
                     .makeBAMWriter(in.getFileHeader(), true, DIR.resolve("in/" + name + ".bam"))) {
            in.forEach(out::addAlignment);
        }
    }

    static byte[] blocks(final String text) throws Exception {
        final ByteArrayOutputStream bytes = new ByteArrayOutputStream();
        try (final BlockCompressedOutputStream out = new BlockCompressedOutputStream(bytes, (Path) null)) {
            out.write(text.getBytes(StandardCharsets.UTF_8));
        }
        return bytes.toByteArray();
    }

    static String bases(final int length, final long seed) {
        return new java.util.Random(seed).ints(length, 0, 4).mapToObj(one -> "" + "ACGT".charAt(one))
                .collect(java.util.stream.Collectors.joining());
    }

    static void text(final String name, final String text) throws Exception {
        Files.writeString(DIR.resolve("in/" + name), text, StandardCharsets.UTF_8);
    }
}
