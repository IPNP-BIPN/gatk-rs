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
        for (final var length : Map.of("whole", fasta.length(), "cut", 267_389, "tail", fasta.length() - 200).entrySet()) {
            final String name = length.getKey();
            text(name + ".fasta", fasta.substring(0, length.getValue()));
            text(name + ".fasta.fai", index);
            text(name + ".dict", dictionary);
        }
        final String near = call("chr1", one, 200);
        gvcf("far-call", near + call("chr1", one, 350_000));
        // Within 65,536 bases of each other, and the second past the end of the cut one.
        gvcf("near-calls", call("chr1", one, 230_000) + call("chr1", one, 264_000));
        gvcf("far-block", near + block("chr1", one, 350_000));
        gvcf("other-contig", near + call("chr2", two, 200));
        // The same of blocks, which no call reads the reference for.
        gvcf("near-blocks", block("chr1", one, 230_000) + block("chr1", one, 264_000));
        gvcf("other-block", block("chr1", one, 200) + block("chr2", two, 200));
        for (final int past : new int[] {0, 1, 10, 11}) {
            final int at = LONG + past;
            gvcf("past-" + past, near + "chr1\t" + at + "\t.\tA\tC,<NON_REF>\t90\t.\tDP=30;RAW_MQandDP=108000,30\t"
                    + "GT:AD:DP:GQ:PL\t0/1:15,15,0:30:99:400,0,400,445,445,890\n");
            gvcf("block-past-" + past, near + "chr1\t" + at + "\t.\tA\t<NON_REF>\t.\t.\tEND=" + at + "\t"
                    + "GT:DP:GQ:MIN_DP:PL\t0/0:30:60:30:0,60,900\n");
        }
        for (final String input : List.of("far-call", "far-block", "near-calls", "other-contig", "near-blocks", "other-block")) {
            for (final String reference : List.of("whole", "cut", "tail")) {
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

        // The parts a gzip header may have, one member after another, and one that ends or lies in them.
        final byte[] first = "chr1\t190\t210\tm\n".getBytes(StandardCharsets.UTF_8);
        final byte[] later = "chr1\t349000\t351000\tm\n".getBytes(StandardCharsets.UTF_8);
        final Map<String, byte[]> members = new LinkedHashMap<>();
        for (final String parts : List.of("", "x", "X", "n", "c", "nc", "h", "Xnch", "H", "XncH")) {
            members.put("of-" + (parts.isEmpty() ? "none" : parts.replace("X", "long").replace("H", "bad")), member(parts, first));
            members.put("then-" + (parts.isEmpty() ? "none" : parts.replace("X", "long").replace("H", "bad")),
                    joined(member("", first), member(parts, later)));
        }
        final byte[] parts = member("Xnch", later);
        for (final int cut : new int[] {9, 10, 11, 12, 100, 312, 314, 317, 318, 320, 322, 323, 324, 325, 330}) {
            members.put("cut-" + cut, java.util.Arrays.copyOf(parts, cut));
            members.put("then-cut-" + cut, joined(member("", first), java.util.Arrays.copyOf(parts, cut)));
        }
        for (final var member : members.entrySet()) {
            Files.write(DIR.resolve("in/gz-" + member.getKey() + ".bed.gz"), member.getValue());
            add("features-gz-" + member.getKey(), "VariantFiltration -V {I}/far-call.vcf --mask {I}/gz-" + member.getKey()
                    + ".bed.gz -O {O}.vcf");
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
            // The sizes a block tells: its own, at each bound of what a header and a footer need, and its text's.
            files.put("head", java.util.Arrays.copyOf(good, tenth + 18));
            for (final int size : new int[] {17, 18, 25, 26}) {
                final byte[] sized = good.clone();
                sized[tenth + 16] = (byte) (size - 1);
                sized[tenth + 17] = 0;
                // What it then takes for the size of its text.
                java.util.Arrays.fill(sized, tenth + 18, tenth + 26, (byte) 0);
                files.put("size" + size, sized);
            }
            final int last = tenth + (good[tenth + 16] & 0xff) + ((good[tenth + 17] & 0xff) << 8) - 3;
            for (final int more : new int[] {-1, 1}) {
                final byte[] told = good.clone();
                told[last] += (byte) more;
                files.put(more < 0 ? "fewer" : "more", told);
            }
            final byte[] negative = good.clone();
            negative[last + 3] = (byte) 0x80;
            files.put("negative", negative);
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

        // Lines of other lengths and ends, longer than the 131,072 bytes read at once or not, then an
        // index that tells other lengths than the lines have. The reads start at each side of a line's end.
        laid("crlf", one.substring(0, 300), 60, "\r\n", "60\t62");
        laid("joined", one.substring(0, 300), 60, "", "60\t60");
        laid("base", one.substring(0, 300), 1, "\n", "1\t2");
        laid("single", one.substring(0, 300), 300, "\n", "300\t301");
        for (final String told : List.of("0 61", "60 0", "0 0", "61 60", "60 1", "120 61", "60 30", "360 60", "1000 1", "61 61", "59 61")) {
            laid("told-" + told.replace(' ', '-'), one.substring(0, 300), 60, "\n", told.replace(' ', '\t'));
        }
        laid("long", one.substring(0, 300_000), 300_000, "\n", "300000\t300001");
        laid("longer", one.substring(0, 300_000), 140_000, "\r\n", "140000\t140002");
        laid("many", one.substring(0, 300_000), 60, "\n", "60\t61");
        for (final int from : new int[] {1, 2, 131_071, 131_072, 131_073, 140_000, 140_001, 168_928, 168_929, 299_999}) {
            for (final String layout : List.of("long", "longer", "many")) {
                add("lines-" + layout + "-" + from, "FastaReferenceMaker -R {I}/lines-" + layout + ".fasta -L chr1:" + from + "-300000 -O {O}.txt");
            }
        }

        // A BAM whose third block tells a size of its own at the bounds of what a header and a footer need.
        final StringBuilder deep = new StringBuilder(header);
        for (int at = 101; at < 60_101; at += 20) {
            deep.append(read("d" + at, "chr1", at, one, "a"));
        }
        sam("deep", deep.toString());
        final byte[] bam = Files.readAllBytes(DIR.resolve("in/deep.bam"));
        int third = 0;
        for (int passed = 0; passed < 2; passed++) {
            third += (bam[third + 16] & 0xff) + ((bam[third + 17] & 0xff) << 8) + 1;
        }
        for (final int size : new int[] {0, 17, 18, 25, 26}) {
            final byte[] sized = bam.clone();
            if (size > 0) {
                sized[third + 16] = (byte) (size - 1);
                sized[third + 17] = 0;
                java.util.Arrays.fill(sized, third + 18, third + 26, (byte) 0);
            }
            Files.write(DIR.resolve("in/deep" + size + ".bam"), sized);
            Files.copy(DIR.resolve("in/deep.bai"), DIR.resolve("in/deep" + size + ".bai"));
            add("bam-size" + size, "CountReads -I {I}/deep" + size + ".bam");
            add("bam-size" + size + "-queried", "CountReads -I {I}/deep" + size + ".bam -L chr1:10000-30000");
            add("bam-size" + size + "-spark", "CountReadsSpark --spark-master local[1] -I {I}/deep" + size + ".bam");
        }
        Files.delete(DIR.resolve("in/deep.bam"));
        Files.delete(DIR.resolve("in/deep.bai"));

        // An index of the versions before 3, whose header may hold the contigs, whole and cut.
        final byte[] current = Files.readAllBytes(DIR.resolve("in/near-calls.vcf.idx"));
        for (final int version : new int[] {1, 2}) {
            for (final int contigs : new int[] {-2, -1, 0, 1, 2}) {
                old("v" + version + "-" + contigs, before3(current, version, contigs, Math.max(contigs, 0)));
            }
        }
        old("fewer", before3(current, 2, 3, 2));
        old("more", before3(current, 2, 1, 2));
        final byte[] twice = before3(current, 2, 2, 2);
        final int flags = flagsOf(current);
        for (final int cut : new int[] {4, 8, 10, 12, 20, flags - 20, flags - 1, flags, flags + 2, flags + 4, flags + 8, flags + 10,
                flags + 13, flags + 15, flags + 17, flags + 26, twice.length - 1}) {
            old("cut-" + (cut == twice.length - 1 ? "last" : cut < flags - 20 ? "" + cut : "flags" + (cut - flags)),
                    java.util.Arrays.copyOf(twice, cut));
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

        sam("unread", header.replace("SM:t", "SM:s") + "@RG\tID:none\tSM:a\tPL:ILLUMINA\n"
                + halves("chr1", one, variants, 1001, 2101));

        // What each of the caller's own checks refuses, inside the job or before it.
        for (final String mode : List.of("", " --strict", " -ERC GVCF")) {
            for (final String bound : List.of("--allele-informative-reads-overlap-margin -1", "--max-alternate-alleles 0",
                    "--max-genotype-count 0", "--max-mnp-distance -1", "--min-dangling-branch-length -1",
                    "--num-pruning-samples 0", "--phred-scaled-global-read-mismapping-rate 0",
                    "--standard-min-confidence-threshold-for-calling -1", "--active-probability-threshold -1",
                    "--max-prob-propagation-distance -1")) {
                add("spark-refused" + (mode + " " + bound).replace(' ', '-'), "HaplotypeCallerSpark -R {I}/whole.fasta"
                        + " -I {I}/gaps.bam -L chr1:1001-2100 -O {O}.vcf --create-output-variant-index false"
                        + " --spark-master local[1]" + mode + " " + bound);
            }
            // The flow order is asked for in the job, of a sample with no read too.
            for (final String input : List.of("gaps", "unread")) {
                add("spark-no-flow-order-" + input + mode.replace(' ', '-'), "HaplotypeCallerSpark -R {I}/whole.fasta"
                        + " -I {I}/" + input + ".bam -L chr1:1001-2100 -O {O}.vcf --create-output-variant-index false"
                        + " --likelihood-calculation-engine FlowBased --spark-master local[1]" + mode);
            }
        }

        // Two intervals that touch, which stay two.
        for (final String mode : List.of("", " --strict", " --shuffle", " --strict --shuffle")) {
            add("spark-touching" + mode.replace(' ', '-'), "HaplotypeCallerSpark -R {I}/whole.fasta -I {I}/gaps.bam"
                    + " -L chr1:1001-1500 -L chr1:1501-2100 --interval-merging-rule OVERLAPPING_ONLY -ERC GVCF"
                    + " --read-shard-size 300 -O {O}.vcf --create-output-variant-index false"
                    + " --debug-assembly-region-state {O}.state --spark-master local[1]" + mode);
        }

        // A BAM that Spark reads in several partitions, whose first read is past its first shards, and what each
        // part file has.
        sam("parts", header.replace("SM:t", "SM:s") + halves("chr1", one, variants, 4001, 24_001)
                + read("last", "chr2", 101, two, "a"));
        final List<String> cuts = List.of("", " --read-shard-size 300",
                " -L chr1:5000-9000 -L chr2", " -L chr1:1-100 -L chr1:20000-20500", " -L chr1:11000-11000",
                " -L chr1:1-100");
        for (final String size : List.of("10000", "30000")) {
            for (final String shuffle : List.of("", " --shuffle")) {
                for (final String cut : cuts) {
                    add("spark-pileup-" + size + (shuffle + cut).replace(' ', '-'), "PileupSpark -R {I}/whole.fasta"
                            + " -I {I}/parts.bam -O {O} --spark-master local[1] --bam-partition-size " + size + shuffle + cut);
                }
                for (final String reducers : List.of("1", "2", "3", "100")) {
                    add("spark-pileup-" + size + shuffle.replace(' ', '-') + "-reducers-" + reducers,
                            "PileupSpark -R {I}/whole.fasta -I {I}/parts.bam -O {O} --spark-master local[1]"
                                    + " --bam-partition-size " + size + shuffle + " --num-reducers " + reducers);
                }
            }
        }
        // Some thirty partitions, which Spark deals out by a generator.
        for (final int reducers : new int[] {1, 2, 3, 5, 7, 12, 20, 27, 28, 100}) {
            add("spark-pileup-many-" + reducers, "PileupSpark -R {I}/whole.fasta -I {I}/parts.bam -O {O} --spark-master"
                    + " local[1] --bam-partition-size 2000 --read-shard-size 300 --num-reducers " + reducers);
        }
        for (final String mode : List.of("", " --strict", " --shuffle")) {
            for (final String cut : List.of(" -L chr1:4000-9000 --read-shard-size 300", " -L chr1:11000-11000",
                    " -L chr1:1-100 -L chr1:20000-20500", " -L chr1:4000-4600 -L chr2")) {
                add("spark-blocks" + (mode + cut).replace(' ', '-'), "HaplotypeCallerSpark -R {I}/whole.fasta"
                        + " -I {I}/parts.bam -O {O}.g.vcf -ERC GVCF --create-output-variant-index false"
                        + " --spark-master local[1] --bam-partition-size 10000" + mode + cut);
            }
        }

        // A read of one base, one that is all inserted and one that is all clipped.
        final StringBuilder odd = new StringBuilder(header.replace("SM:t", "SM:s"));
        odd.append(read("whole", "chr1", 280, one, "a"));
        for (final String cigar : List.of("1M", "5I", "5S")) {
            for (final int at : new int[] {300, 301}) {
                final int length = cigar.equals("1M") ? 1 : 5;
                odd.append(cigar).append(at).append("\t0\tchr1\t").append(at).append("\t60\t").append(cigar)
                        .append("\t*\t0\t0\t").append("ACGTA", 0, length).append('\t').append("IIIII", 0, length)
                        .append("\tRG:Z:a\n");
            }
        }
        // By place: the reads of one base and of none come after the whole one.
        final List<String> byPlace = new ArrayList<>(List.of(odd.toString().split("(?<=\n)")));
        byPlace.sort(java.util.Comparator.comparingInt(line -> line.startsWith("@") ? 0 : Integer.parseInt(line.split("\t")[3])));
        sam("odd", String.join("", byPlace));
        for (final String filters : List.of("", " --disable-tool-default-read-filters")) {
            for (final String shuffle : List.of("", " --shuffle")) {
                add("spark-odd" + (filters + shuffle).replace(' ', '-'), "PileupSpark -R {I}/whole.fasta -I {I}/odd.bam"
                        + " -O {O} --read-shard-size 300 -L chr1:1-900 --spark-master local[1]"
                        + filters + shuffle);
            }
        }

        // A CRAM, whose index GATK reads as it does a BAM's.
        try (final var in = htsjdk.samtools.SamReaderFactory.makeDefault().open(DIR.resolve("in/gaps.bam"));
             final var out = new htsjdk.samtools.SAMFileWriterFactory().setCreateIndex(true)
                     .makeCRAMWriter(in.getFileHeader(), true, DIR.resolve("in/gaps.cram"), DIR.resolve("in/whole.fasta"))) {
            in.forEach(out::addAlignment);
        }
        Files.copy(DIR.resolve("in/gaps.cram"), DIR.resolve("in/crai.cram"));
        try (final var out = Files.newOutputStream(DIR.resolve("in/crai.cram.crai"))) {
            htsjdk.samtools.CRAMCRAIIndexer.writeIndex(
                    new htsjdk.samtools.seekablestream.SeekablePathStream(DIR.resolve("in/crai.cram")), out);
        }
        for (final String cram : List.of("gaps", "crai")) {
            final String rest = " -R {I}/whole.fasta -I {I}/" + cram + ".cram -L chr1:1500-1600 --spark-master local[1]";
            add("cram-pileup-" + cram, "PileupSpark -O {O}" + rest);
            add("cram-count-" + cram, "CountReadsSpark" + rest);
            add("cram-print-" + cram, "PrintReadsSpark -O {O}.bam" + rest);
        }

        // Which of two refusals a run ends with: of a line, of a tag, and of a base that no BAM can hold.
        final String sound = "q%d\t0\tchr1\t%d\t60\t10M\t*\t0\t0\t%s\tIIIIIIIIII\tRG:Z:a%s\n";
        final String broken = "l%d\t0\tchr1\tx%d\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:a\n";
        final Map<String, String> pairs = new LinkedHashMap<>();
        pairs.put("tag-line", String.format(sound, 1, 101, "ACGTACGTAC", "\tOQ:i:5") + String.format(broken, 1, 2));
        pairs.put("none-line", String.format(sound, 1, 101, "ACGTACGTAC", "") + String.format(broken, 1, 2));
        pairs.put("line-line", String.format(broken, 1, 2) + String.format(broken, 2, 3));
        pairs.put("base-line", String.format(sound, 1, 101, "ACGTACGTEC", "") + String.format(broken, 1, 2));
        pairs.put("base-base", String.format(sound, 1, 101, "ACGTACGTEC", "") + String.format(sound, 2, 102, "ACGTACGFAC", ""));
        pairs.put("base-tag", String.format(sound, 1, 101, "ACGTACGTEC", "") + String.format(sound, 2, 102, "ACGTACGTAC", "\tOQ:i:5"));
        for (final String order : List.of("coordinate", "queryname")) {
            for (final var pair : pairs.entrySet()) {
                final String name = pair.getKey() + "-" + order;
                text(name + ".sam", header.replace("SO:coordinate", "SO:" + order)
                        + String.format(sound, 0, 1, "ACGTACGTAC", "") + pair.getValue());
                for (final String writer : List.of("RevertSamSpark -O {O}.bam", "RevertSamSpark -O {O}.bam --sanitize true",
                        "PrintReadsSpark -O {O}.bam", "SortSamSpark -O {O}.bam", "MarkDuplicatesSpark -O {O}.bam")) {
                    add("two-" + name + "-" + writer.replace(" -O {O}.bam", "").replace(' ', '-'),
                            writer + " -I {I}/" + name + ".sam --spark-master local[1]");
                }
            }
        }

        // What the driver refuses before a task meets the broken line.
        for (final String order : List.of("coordinate", "queryname")) {
            final String own = header.replace("SO:coordinate", "SO:" + order);
            for (int before = 1; before < 4; before++) {
                final StringBuilder few = new StringBuilder();
                for (int at = 0; at < before; at++) {
                    few.append(String.format(sound, at, 1 + at, "ACGTACGTAC", ""));
                }
                few.append(before < 3 ? String.format(broken, 1, 2) : "");
                final String name = "driver-" + order + "-" + before;
                text(name + ".sam", own + few);
                text(name + "-ungrouped.sam", own.replaceAll("@RG.*\n", "") + few.toString().replace("\tRG:Z:a", ""));
                add(name + "-regex", "MarkDuplicatesSpark -O {O}.bam --read-name-regex [ -I {I}/" + name + ".sam --spark-master local[1]");
                add(name + "-ungrouped", "MarkDuplicatesSpark -O {O}.bam -I {I}/" + name + "-ungrouped.sam --spark-master local[1]");
            }
        }

        // Reads grouped by name over the partitions of a file, whatever its format: the ones without a mate
        // come out in the order of the partitions' hashes.
        final StringBuilder loose = new StringBuilder(header.replace("SO:coordinate", "SO:queryname"));
        for (int at = 0; at < 400; at++) {
            loose.append(String.format("u%03d\t4\t*\t0\t0\t*\t*\t0\t0\t%s\t%s\tRG:Z:a%n", at,
                    one.substring(at * 100, at * 100 + 100), "I".repeat(100)));
        }
        text("loose.sam", loose.toString());
        sam("loose", loose.toString());
        try (final var in = htsjdk.samtools.SamReaderFactory.makeDefault().open(DIR.resolve("in/loose.bam"));
             final var out = new htsjdk.samtools.SAMFileWriterFactory()
                     .makeCRAMWriter(in.getFileHeader(), true, DIR.resolve("in/loose.cram"), DIR.resolve("in/whole.fasta"))) {
            in.forEach(out::addAlignment);
        }
        for (final String format : List.of("bam", "sam", "cram")) {
            for (final int pieces : new int[] {1, 4}) {
                add("loose-" + format + "-" + pieces, "PathSeqFilterSpark -R {I}/whole.fasta -I {I}/loose." + format
                        + " --paired-output {O}.p.bam --unpaired-output {O}.u.bam --spark-master local[1] --bam-partition-size "
                        + (Files.size(DIR.resolve("in/loose." + format)) / pieces + 1));
            }
        }

        // The same names in three files of several partitions, those of one the other way round,
        // over places that three reads share.
        final int[] sizes = {200, 900, 1200};
        for (int input = 0; input < 3; input++) {
            final StringBuilder names = new StringBuilder(header.replace("SO:coordinate", "GO:query"));
            for (int at = 0; at < sizes[input]; at++) {
                final int name = input == 1 ? sizes[1] - 1 - at : at;
                final int start = 1 + (name / 3 + input * 7) * 60;
                names.append(String.format("n%03d\t0\tchr1\t%d\t60\t100M\t*\t0\t0\t%s\t%s\tRG:Z:a%n", name, start,
                        one.substring(start - 1, start + 99),
                        String.valueOf((char) ('5' + (name + input) % 5)).repeat(100)));
            }
            sam("names-" + input, names.toString());
        }
        for (final int size : new int[] {8000, 100000}) {
            add("names-" + size, "MarkDuplicatesSpark -I {I}/names-0.bam -I {I}/names-1.bam -I {I}/names-2.bam -O {O}.bam"
                    + " --spark-master local[1] --bam-partition-size " + size);
        }

        // A bad base past the 10000 reads that tell a read group's qualities, and in a read group of no name.
        final String same = "q1\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:a\n";
        final Map<String, String> late = Map.of("late", same.repeat(10_000) + String.format(sound, 2, 102, "ACGTACGTEC", ""),
                "other", same + String.format(sound, 2, 102, "ACGTACGTEC", "").replace("RG:Z:a", "RG:Z:zz"));
        for (final String order : List.of("coordinate", "queryname")) {
            for (final String name : List.of("late", "other")) {
                text(name + "-" + order + ".sam", header.replace("SO:coordinate", "SO:" + order) + late.get(name));
                add("base-" + name + "-" + order, "RevertSamSpark -O {O}.bam --sanitize true -I {I}/" + name + "-" + order
                        + ".sam --spark-master local[1]");
            }
        }

        // An interval on a contig that only the reference has.
        sam("narrow", header.replace("@SQ\tSN:chr2\tLN:500\n", "") + halves("chr1", one, variants, 1001, 1101));
        for (final String tool : List.of("CountReadsSpark", "PrintReadsSpark -O {O}.bam", "SortSamSpark -O {O}.bam",
                "RevertSamSpark -O {O}.bam", "PileupSpark -O {O}")) {
            add("narrow-" + tool.split(" ")[0], tool + " -R {I}/whole.fasta -I {I}/narrow.bam -L chr2 --spark-master local[1]");
        }

        // Disq looks for `x.bam.bai`, then `x.bai`, and for no `.csi`: an index with no read tells which it took.
        final byte[] good = Files.readAllBytes(DIR.resolve("in/gaps.bai"));
        final byte[] empty = java.nio.ByteBuffer.allocate(8 + 2 * 8).order(java.nio.ByteOrder.LITTLE_ENDIAN)
                .put("BAI\u0001".getBytes(StandardCharsets.UTF_8)).putInt(2).array();
        for (final String name : List.of("csi", "both", "swapped", "replaced")) {
            Files.copy(DIR.resolve("in/gaps.bam"), DIR.resolve("in/index-" + name + ".bam"));
        }
        Files.write(DIR.resolve("in/index-csi.bam.csi"), DamagedFilesDump.blocks(SideFilesDump.csi(good)));
        Files.write(DIR.resolve("in/index-both.bam.bai"), good);
        Files.write(DIR.resolve("in/index-both.bai"), empty);
        Files.write(DIR.resolve("in/index-swapped.bam.bai"), empty);
        Files.write(DIR.resolve("in/index-swapped.bai"), good);
        Files.write(DIR.resolve("in/index-replaced.bai"), good);
        for (final String name : List.of("csi", "both", "swapped", "replaced")) {
            final String rest = " -R {I}/whole.fasta -I {I}/index-" + name + ".bam -L chr1:1500-1600";
            add("index-walker-" + name, "CountReads" + rest);
            add("index-count-" + name, "CountReadsSpark --spark-master local[1]" + rest);
            add("index-pileup-" + name, "PileupSpark --spark-master local[1] -O {O}" + rest);
            add("index-print-" + name, "PrintReadsSpark --spark-master local[1] -O {O}.bam" + rest);
            for (final String writer : List.of("SortSamSpark", "RevertSamSpark", "RevertSamSpark --sanitize true")) {
                add("index-" + writer.replace(' ', '-') + "-" + name, writer + " --spark-master local[1] -O {O}.bam" + rest);
            }
            add("index-caller-" + name, "HaplotypeCallerSpark --spark-master local[1] -O {O}.vcf" + rest);
        }

        // A header that alone overfills the buffer an unclosed file goes through.
        final StringBuilder manyFasta = new StringBuilder(ReferenceFilesDump.wrapped("chr1", busy));
        final StringBuilder manyFai = new StringBuilder("chr1\t12000\t6\t60\t61\n");
        final StringBuilder manyDict = new StringBuilder("@SQ\tSN:chr1\tLN:12000\n");
        for (int contig = 100; contig < 330; contig++) {
            manyFasta.append('>').append(wide).append(contig).append('\n');
            manyFai.append(wide).append(contig).append("\t60\t").append(manyFasta.length()).append("\t60\t61\n");
            manyFasta.append(busy, 0, 60).append('\n');
            manyDict.append("@SQ\tSN:").append(wide).append(contig).append("\tLN:60\n");
        }
        text("header.fasta", manyFasta.toString());
        text("header.fasta.fai", manyFai.toString());
        text("header.dict", "@HD\tVN:1.6\n" + manyDict);
        sam("header", "@HD\tVN:1.6\tSO:coordinate\n" + manyDict + "@RG\tID:a\tSM:s\tLB:one\tPL:ILLUMINA\n"
                + halves("chr1", busy, at -> at % 40 == 20, 101, 1_101));
        add("spark-variants-header", "HaplotypeCallerSpark -R {I}/header.fasta -I {I}/header.bam -L chr1 -O {O}.vcf"
                + " --debug-assembly-variants-out {O}.debug.vcf --spark-master local[1]");

        // Padding below zero, which only the trimming of old asks of an interval.
        for (final int extension : new int[] {-1, 0, 1}) {
            add("legacy-trimming-" + extension, "HaplotypeCaller -R {I}/whole.fasta -I {I}/gaps.bam -L chr1:1000-1700"
                    + " --enable-legacy-assembly-region-trimming true -O {O}.vcf"
                    + " --max-extension-into-assembly-region-padding-legacy " + extension);
        }
        for (final String padding : List.of("snps", "indels")) {
            add("legacy-trimming-" + padding, "HaplotypeCaller -R {I}/whole.fasta -I {I}/gaps.bam -L chr1:1000-1700"
                    + " --enable-legacy-assembly-region-trimming true -O {O}.vcf --padding-around-" + padding + " -1");
        }
        add("legacy-trimming-mutect", "Mutect2 -R {I}/whole.fasta -I {I}/gaps.bam -L chr1:1000-1700"
                + " --enable-legacy-assembly-region-trimming true -O {O}.vcf"
                + " --max-extension-into-assembly-region-padding-legacy -1");

        // Copy number calls joined with a padding that is a fraction of their length, or of their bins.
        final String calls = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=" + LONG + ">\n##contig=<ID=chr2,length=500>\n"
                + "##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n"
                + "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"t\">\n"
                + "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"l\">\n"
                + "##INFO=<ID=ALGORITHMS,Number=.,Type=String,Description=\"a\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n"
                + "##FORMAT=<ID=CN,Number=1,Type=Integer,Description=\"c\">\n"
                + "##FORMAT=<ID=QS,Number=1,Type=Integer,Description=\"q\">\n"
                + "##FORMAT=<ID=ECN,Number=1,Type=Integer,Description=\"n\">\n"
                + "##ALT=<ID=DEL,Description=\"d\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n";
        final StringBuilder segments = new StringBuilder(calls);
        final StringBuilder depths = new StringBuilder(calls);
        for (final int[] call : new int[][] {{1001, 2000}, {2101, 3000}, {3001, 5000}, {399_001, 400_000}}) {
            final String place = "chr1\t" + call[0] + "\tc" + call[0] + "\t" + one.charAt(call[0] - 1) + "\t<DEL>\t.\t.\t";
            segments.append(place).append("END=").append(call[1]).append("\tGT:CN:QS\t0/1:1:100\n");
            depths.append(place).append("SVTYPE=DEL;END=").append(call[1]).append(";SVLEN=").append(call[1] - call[0] + 1)
                    .append(";ALGORITHMS=depth\tGT:ECN:CN\t0/1:2:1\n");
        }
        for (final var vcf : Map.of("segments", segments, "depths", depths).entrySet()) {
            text(vcf.getKey() + ".vcf", vcf.getValue().toString());
            ReferenceFilesDump.index(DIR.resolve("in/" + vcf.getKey() + ".vcf"));
        }
        text("calls.ped", "fam\ts\t0\t0\t1\t0\n");
        text("ploidy.tsv", "SAMPLE\tchr1\tchr2\ns\t2\t2\n");
        text("bins.bed", "chr1\t1000\t1500\nchr1\t1600\t2000\nchr1\t2100\t3000\nchr1\t3050\t4000\nchr1\t4100\t5000\n"
                + "chr1\t399000\t400000\n");
        for (final String fraction : List.of("-1", "-0.0001", "0", "0.25", "3000000", "NaN")) {
            add("defragment-" + fraction, "SVCluster -R {I}/whole.fasta -V {I}/depths.vcf --ploidy-table {I}/ploidy.tsv"
                    + " --algorithm DEFRAGMENT_CNV --variant-prefix v -O {O}.vcf --defrag-padding-fraction " + fraction);
            add("segments-" + fraction, "JointGermlineCNVSegmentation -R {I}/whole.fasta -V {I}/segments.vcf"
                    + " --pedigree {I}/calls.ped -O {O}.vcf --defragmentation-padding-fraction " + fraction);
        }
        // A record it refuses, first, in the middle and last: the walker names the one after it.
        final String middle = "chr1\t2101\t.\t" + one.charAt(2100) + "\t<DEL>\t.\t.\tEND=3000\tGT:CN:QS\t0/0/1:1:100\n";
        final String[] records = segments.substring(calls.length()).split("(?<=\n)");
        for (final var order : Map.of("first", List.of(middle, records[2], records[3]),
                "middle", List.of(records[0], middle, records[2], records[3]),
                "last", List.of(records[0], middle), "alone", List.of(middle)).entrySet()) {
            text("refused-" + order.getKey() + ".vcf", calls + String.join("", order.getValue()));
            ReferenceFilesDump.index(DIR.resolve("in/refused-" + order.getKey() + ".vcf"));
            add("segments-refused-" + order.getKey(), "JointGermlineCNVSegmentation -R {I}/whole.fasta -V {I}/refused-"
                    + order.getKey() + ".vcf --pedigree {I}/calls.ped -O {O}.vcf");
        }
        add("segments-refused-distance", "JointGermlineCNVSegmentation -R {I}/whole.fasta -V {I}/refused-middle.vcf"
                + " --pedigree {I}/calls.ped -O {O}.vcf --combine-variants-distance 1000");
        add("segments-refused-max", "JointGermlineCNVSegmentation -R {I}/whole.fasta -V {I}/refused-middle.vcf"
                + " --pedigree {I}/calls.ped -O {O}.vcf --combine-variants-distance 1000 --max-distance 1500");
        for (final String fraction : List.of("-9", "-2", "-1", "-0.4", "0", "1", "3000000000")) {
            add("segments-bins-" + fraction, "JointGermlineCNVSegmentation -R {I}/whole.fasta -V {I}/segments.vcf"
                    + " --pedigree {I}/calls.ped -O {O}.vcf --model-call-intervals {I}/bins.bed"
                    + " --defragmentation-padding-fraction " + fraction);
        }

        // Header lines of a report's table, whose empty fields at the end are none.
        final String data = "#:GATKTable:2:0:%s:%s:;";
        final String told = "#:GATKTable:Arguments:Recalibration argument collection values used in this run";
        final String[][] tops = {
            {"whole", data, told}, {"data-short", "#:GATKTable:2", told}, {"data-colons", "#:GATKTable:2::::", told},
            {"data-only-colons", "::::", told}, {"data-empty", "", told}, {"data-no-format", "#:GATKTable:2:0:::", told},
            {"name-colons", data, "#:GATKTable:::"}, {"name-only-colons", data, "::::"}, {"name-empty", data, ""},
            {"name-colon", data, ":"}, {"name-no-description", data, "#:GATKTable:Arguments:::"},
        };
        for (final String[] top : tops) {
            text("report-" + top[0] + ".txt", "#:GATKReport.v1.1:1\n" + top[1] + "\n" + top[2]
                    + "\nArgument  Value\n\n");
            add("report-" + top[0], "GatherBQSRReports -I {I}/report-" + top[0] + ".txt -O {O}.txt");
        }
        for (final String count : new String[] {"", ":", "::", ":1::"}) {
            final String name = "report-count" + count.replace(':', '_');
            text(name + ".txt", "#:GATKReport.v1.1" + count + "\n" + data + "\n" + told + "\nArgument  Value\n\n");
            add(name, "GatherBQSRReports -I {I}/" + name + ".txt -O {O}.txt");
        }

        // A read past the start of an intron by six bases that are the next exon's: mapped, placed without
        // being mapped, and on a contig the reference has not.
        final String spliced = one.substring(989, 1019) + one.substring(1119, 1125);
        for (final String[] kind : new String[][] {{"mapped", "0", "chr1"}, {"placed", "4", "chr1"}, {"unknown", "0", "chr3"}}) {
            final String over = "over\t" + kind[1] + "\t" + kind[2] + "\t990\t60\t36M\t*\t0\t0\t" + spliced + "\t"
                    + "I".repeat(36) + "\tRG:Z:a\n";
            final String intron = "intron\t0\tchr1\t991\t60\t29M100N21M\t*\t0\t0\t" + one.substring(990, 1019)
                    + one.substring(1119, 1140) + "\t" + "I".repeat(50) + "\tRG:Z:a\n";
            sam("splice-" + kind[0], "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:" + LONG
                    + "\n@SQ\tSN:chr2\tLN:500\n@SQ\tSN:chr3\tLN:5000\n@RG\tID:a\tSM:s\tLB:one\tPL:ILLUMINA\n"
                    + (kind[2].equals("chr1") ? over + intron : intron + over));
            add("splice-" + kind[0], "SplitNCigarReads -R {I}/whole.fasta -I {I}/splice-" + kind[0] + ".bam -O {O}.bam");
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
            ReferenceFilesDump.flatten(out);
            answer = "ok " + ReferenceFilesDump.written(out, DIR) + " "
                    + ReferenceQueryDump.escape(String.valueOf(returned).replace(out.toString(), "<out>"));
        } catch (final Throwable e) {
            answer = e.getClass().getName() + ":"
                    // What a failed task threw, without the host it ran on or the stack under it.
                    + ReferenceQueryDump.escape(String.valueOf(e.getMessage()).replace(DIR.toString(), "<dir>")
                            .replaceAll("(?s)\\([0-9a-f]+ (executor driver\\): [^\\n]*).*", "(host $1"));
            if (name.startsWith("caller-")) {
                System.out.println("left " + name + "\t" + ReferenceFilesDump.written(out, DIR));
            }
        }
        System.out.println("run " + name + "\t" + answer);
        ReferenceFilesDump.remove(out);
    }

    /** A reference of one contig in lines of `width` bases that end in `end`, whose index tells `told` of them. */
    static void laid(final String name, final String bases, final int width, final String end, final String told) throws Exception {
        final StringBuilder lines = new StringBuilder(">chr1\n");
        for (int at = 0; at < bases.length(); at += width) {
            lines.append(bases, at, Math.min(at + width, bases.length())).append(end);
        }
        text("lines-" + name + ".fasta", lines.toString());
        text("lines-" + name + ".fasta.fai", "chr1\t" + bases.length() + "\t6\t" + told + "\n");
        text("lines-" + name + ".dict", "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:" + bases.length() + "\n");
        if (bases.length() == 300) {
            for (final int from : new int[] {1, 31, 59, 60, 61, 62, 120, 300}) {
                add("lines-" + name + "-" + from, "FastaReferenceMaker -R {I}/lines-" + name + ".fasta -L chr1:" + from + "-300 -O {O}.txt");
            }
        }
    }

    /** Where the flags of an index are: past its path, two longs and its digest. */
    static int flagsOf(final byte[] index) {
        int at = 12;
        while (index[at++] != 0) { }
        at += 16;
        while (index[at++] != 0) { }
        return at;
    }

    /** An index of version 3 as `version` wrote it: no properties, and `written` contigs where it tells of `told`; none told below -1. */
    static byte[] before3(final byte[] index, final int version, final int told, final int written) throws Exception {
        final var from = java.nio.ByteBuffer.wrap(index).order(java.nio.ByteOrder.LITTLE_ENDIAN);
        final int flags = flagsOf(index);
        int rest = flags + 8;
        for (int texts = 2 * from.getInt(flags + 4); texts > 0; texts--) {
            while (index[rest++] != 0) { }
        }
        final var to = java.nio.ByteBuffer.allocate(index.length + 100).order(java.nio.ByteOrder.LITTLE_ENDIAN);
        to.put(index, 0, flags).putInt(8, version).putInt(told < -1 ? 0 : 0x8000);
        if (told >= -1) {
            to.putInt(told);
            for (int contig = 1; contig <= written; contig++) {
                to.put(("chr" + contig + "\0").getBytes(StandardCharsets.UTF_8)).putInt(400_000 + contig);
            }
        }
        to.put(index, rest, index.length - rest);
        return java.util.Arrays.copyOf(to.array(), to.position());
    }

    static void old(final String name, final byte[] index) throws Exception {
        Files.copy(DIR.resolve("in/near-calls.vcf"), DIR.resolve("in/idx-" + name + ".vcf"));
        Files.write(DIR.resolve("in/idx-" + name + ".vcf.idx"), index);
        add("idx-" + name, "CountVariants -V {I}/idx-" + name + ".vcf");
    }

    static String call(final String contig, final String bases, final int at) {
        return ReferenceFilesDump.record(contig, bases, at);
    }

    static String block(final String contig, final String bases, final int at) {
        return contig + "\t" + at + "\t.\t" + bases.charAt(at - 1) + "\t<NON_REF>\t.\t.\tEND=" + (at + 50) + "\t"
                + "GT:DP:GQ:MIN_DP:PL\t0/0:30:60:30:0,60,900\n";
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

    /** A gzip member whose header has `parts`: x or X extra bytes, n a name, c a comment, h or H its CRC, good or not. */
    static byte[] member(final String parts, final byte[] text) throws Exception {
        final ByteArrayOutputStream header = new ByteArrayOutputStream();
        int flags = 0;
        for (int at = 0; at < parts.length(); at++) {
            flags |= switch (parts.charAt(at)) { case 'x', 'X' -> 4; case 'n' -> 8; case 'c' -> 16; default -> 2; };
        }
        header.write(new byte[] {31, (byte) 139, 8, (byte) flags, 0, 0, 0, 0, 0, 3});
        for (final char part : parts.toCharArray()) {
            switch (part) {
                case 'x' -> header.write(new byte[] {0, 0});
                case 'X' -> {
                    header.write(new byte[] {44, 1});
                    header.write(new byte[300]);
                }
                case 'n' -> header.write("name\0".getBytes(StandardCharsets.UTF_8));
                case 'c' -> header.write("words\0".getBytes(StandardCharsets.UTF_8));
                default -> {
                    final var crc = new java.util.zip.CRC32();
                    crc.update(header.toByteArray());
                    final long sum = crc.getValue() ^ (part == 'H' ? 1 : 0);
                    header.write(new byte[] {(byte) sum, (byte) (sum >> 8)});
                }
            }
        }
        final var deflater = new java.util.zip.Deflater(6, true);
        deflater.setInput(text);
        deflater.finish();
        final byte[] packed = new byte[1000];
        header.write(packed, 0, deflater.deflate(packed));
        final var crc = new java.util.zip.CRC32();
        crc.update(text);
        header.write(java.nio.ByteBuffer.allocate(8).order(java.nio.ByteOrder.LITTLE_ENDIAN)
                .putInt((int) crc.getValue()).putInt(text.length).array());
        return header.toByteArray();
    }

    static byte[] joined(final byte[] one, final byte[] two) {
        final byte[] both = java.util.Arrays.copyOf(one, one.length + two.length);
        System.arraycopy(two, 0, both, one.length, two.length);
        return both;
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
