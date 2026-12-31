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
 * Usage: EdgesDump, or one with -Dedges=<a regular expression> for the runs it names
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

        // A ploidy of nought, which only the choice among too many alternates asks to be more, and a bound of nought.
        for (final String more : List.of("--sample-ploidy 0", "--sample-ploidy 0 --max-alternate-alleles 1",
                "--sample-ploidy 0 --max-alternate-alleles 2", "--max-alternate-alleles 0", "--max-alternate-alleles 1",
                "--standard-min-confidence-threshold-for-calling -1")) {
            for (final String input : List.of("far-call", "near-blocks")) {
                add("genotype-few-" + input + "-" + more.replace(' ', '-'), "GenotypeGVCFs -R {I}/whole.fasta -V {I}/" + input
                        + ".vcf -O {O}.vcf --include-non-variant-sites -L chr1:195-205 -L chr1:229995-230005 -L chr1:349995-350005 " + more);
            }
        }

        // The same bound over somatic calls, which cut their alternates by a limit of their own.
        text("somatic.vcf", GVCF.replace("##contig=<ID=chr1", "##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"f\">\n"
                + "##FORMAT=<ID=TLOD,Number=A,Type=Float,Description=\"t\">\n##contig=<ID=chr1") + "chr1\t200\t.\t" + one.charAt(199) + "\t"
                + "CGTA".charAt("ACGT".indexOf(one.charAt(199))) + "," + "GTAC".charAt("ACGT".indexOf(one.charAt(199)))
                + ",<NON_REF>\t.\t.\tDP=30\tGT:AD:AF:DP:TLOD\t0/1/2:10,10,10,0:0.33,0.33,0.01:30:20.5,30.5,-1.5\n");
        ReferenceFilesDump.index(DIR.resolve("in/somatic.vcf"));
        for (final int most : new int[] {-1, 0, 1, 2, 3}) {
            add("genotype-somatic-" + most, "GenotypeGVCFs -R {I}/whole.fasta -V {I}/somatic.vcf -O {O}.vcf --input-is-somatic"
                    + " --max-alternate-alleles " + most);
        }

        // An annotation of so small a spread that it is refused, and that has one of 1 at the next attempt.
        final List<String> spread = new ArrayList<>();
        final List<List<String>> sites = List.of(new ArrayList<>(), new ArrayList<>());
        for (int at = 0; at < VariantRecalibratorDump.VARIANTS; at++) {
            final String[] fields = VariantRecalibratorDump.variant(at);
            fields[7] += String.format(";TINY=%.6f", 1 + at * 29 % 17 * 1e-6);
            spread.add(String.join("\t", fields));
            if (at % 3 != 0) {
                fields[7] = ".";
                sites.get(at % 3 - 1).add(String.join("\t", fields));
            }
        }
        final Map<String, List<String>> scored = Map.of("spread", spread, "trained", sites.get(0), "true", sites.get(1));
        for (final var file : scored.entrySet()) {
            text(file.getKey() + ".vcf", VariantRecalibratorDump.vcf(file.getValue()).replace("##INFO=<ID=MQ,",
                    "##INFO=<ID=TINY,Number=1,Type=Float,Description=\"Small\">\n##INFO=<ID=MQ,"));
            ReferenceFilesDump.index(DIR.resolve("in/" + file.getKey() + ".vcf"));
        }
        for (final int attempts : new int[] {1, 2, 3}) {
            add("attempts-" + attempts, "VariantRecalibrator -V {I}/spread.vcf --resource:tr,known=false,training=true,truth=false,prior=15.0"
                    + " {I}/trained.vcf --resource:tv,known=true,training=false,truth=true,prior=12.0 {I}/true.vcf -an QD -an MQ -an TINY"
                    + " -mode SNP --max-gaussians 2 --minimum-bad-variants 30 --bad-lod-score-cutoff 5.0 -O {O}.vcf"
                    + " --tranches-file {O}.tranches --max-attempts " + attempts);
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

        // Recalibration tables that are none, by what refuses them.
        text("none.recal", "chr1\t10\t20\n");
        text("bare.recal", "#:GATKReport.v1.1:0\n");
        text("cut.recal", "#:GATKReport.v1.1:5\n#:GATKTable:2:17:%s:%s:;\n");
        text("old.recal", "#:GATKReport.v0.1:1\n");
        for (final String name : List.of("none", "bare", "cut", "old")) {
            for (final String tool : List.of("ApplyBQSR", "ApplyBQSRSpark --spark-master local[1]")) {
                add("recal-" + name + "-" + tool.split(" ")[0], tool + " -I {I}/reads.bam -O {O}.bam --bqsr-recal-file {I}/" + name
                        + ".recal");
            }
        }

        // The callers' own bounds.
        for (final String bound : List.of("--base-quality-score-threshold 6", "--base-quality-score-threshold 5",
                "--sample-ploidy 0", "--sample-ploidy 1", "--indel-size-to-eliminate-in-ref-model 0",
                "--allele-informative-reads-overlap-margin 0", "--alm-path {O}.alm --alm-interval chr1:nowhere",
                "--alm-path {O}.alm --alm-interval chr1:300-200", "--alm-path {O}.alm --alm-interval chr1:0-200",
                "--alm-path {O}.alm --alm-interval chr1:200-", "--alm-path {O}.alm --alm-interval chr1:150+",
                "--alm-path {O}.alm --alm-interval chr1:1,50-2,00",
                "--alm-path {O}.alm --alm-interval chr1:1", "--alm-path {O}.alm --alm-interval chr1:203-203",
                "--alm-path {O}.alm --alm-interval chr1:0")) {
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

        // The two of those checks that only the strict mode makes, and not of a shuffle of no read.
        for (final String mode : List.of(" --strict", " --strict --shuffle")) {
            for (final String input : List.of("gaps", "unread")) {
                for (final String bound : List.of("--active-probability-threshold -1", "--active-probability-threshold 0",
                        "--max-prob-propagation-distance -1", "--max-prob-propagation-distance 0")) {
                    add("spark-activity-" + input + (mode + " " + bound).replace(' ', '-'), "HaplotypeCallerSpark -R {I}/whole.fasta"
                            + " -I {I}/" + input + ".bam -L " + (input.equals("gaps") ? "chr1:1001-2100" : "chr2")
                            + " -O {O}.vcf --create-output-variant-index false --spark-master local[1]" + mode + " " + bound);
                }
            }
        }

        // The haplotypes' BAM with its MD5, and with reads whose ends are clipped for their quality.
        final StringBuilder dull = new StringBuilder(header.replace("SM:t", "SM:s"));
        halves("chr1", one, variants, 1001, 2101).lines().forEach(read -> dull.append(read.replaceFirst("I{50}", "##" + "I".repeat(44) + "####"))
                .append('\n'));
        sam("dull", dull.toString());
        for (final String more : List.of("", " --create-output-bam-md5", " --soft-clip-low-quality-ends")) {
            final String rest = " -R {I}/whole.fasta -I {I}/dull.bam -L chr1:1001-2100 -O {O}.vcf --create-output-variant-index false"
                    + " --bam-output {O}.bam" + more;
            add("haplotypes" + more.replace(' ', '-'), "HaplotypeCaller" + rest);
            add("spark-haplotypes" + more.replace(' ', '-'), "HaplotypeCallerSpark --spark-master local[1]" + rest);
        }

        // Which regions are called before a read that is refused.
        for (final String at : List.of("1650 100", "1651 100", "1652 100", "1653 100", "1663 200", "1664 200", "1665 200", "1666 200")) {
            final int refused = Integer.parseInt(at.substring(0, 4));
            final StringBuilder taken = new StringBuilder(header.replace("SM:t", "SM:s"));
            final StringBuilder other = new StringBuilder(one);
            for (int locus = 1001; locus < 2200; locus++) {
                if (variants.test(locus)) {
                    other.setCharAt(locus - 1, "CGTA".charAt("ACGT".indexOf(one.charAt(locus - 1))));
                }
            }
            for (int start = 1001; start <= refused + 20; start++) {
                final String read = read("h" + start, "chr1", start, start % 2 == 0 ? one : other.toString(), "a");
                taken.append(start == refused ? read.replaceFirst("\t0\t", "\t8\t") : read);
            }
            final String name = "refused-at-" + refused;
            sam(name, taken.toString());
            for (final String most : List.of("50", "0")) {
                add(name + "-" + at.substring(5) + "-" + most, "HaplotypeCaller -R {I}/whole.fasta -I {I}/" + name + ".bam -O {O}.vcf"
                        + " --create-output-variant-index false --read-validation-stringency STRICT --debug-assembly-region-state"
                        + " {O}.state --max-reads-per-alignment-start " + most + " --assembly-region-padding " + at.substring(5));
            }
        }

        // The same by what is done to a read once the filters have kept it, which looks at no read ahead.
        for (int refused = 1645; refused <= 1654; refused++) {
            final StringBuilder other = new StringBuilder(one);
            for (int locus = 1001; locus < 2200; locus++) {
                if (variants.test(locus)) {
                    other.setCharAt(locus - 1, "CGTA".charAt("ACGT".indexOf(one.charAt(locus - 1))));
                }
            }
            final StringBuilder taken = new StringBuilder(header.replace("SM:t", "SM:s"));
            for (int start = 1001; start <= refused + 20; start++) {
                final String read = read("h" + start, "chr1", start, start % 2 == 0 ? one : other.toString(), "a");
                taken.append(start == refused ? read.replace("\n", "\tXQ:i:300\n") : read);
            }
            final String name = "refused-at-xq-" + refused;
            sam(name, taken.toString());
            for (final String most : List.of("50", "0")) {
                add(name + "-" + most, "HaplotypeCaller -R {I}/whole.fasta -I {I}/" + name + ".bam -O {O}.vcf"
                        + " --create-output-variant-index false --debug-assembly-region-state {O}.state"
                        + " --transform-dragen-mapping-quality --max-reads-per-alignment-start " + most);
            }
        }

        // A read that cannot be piled up, and past it one that cannot be read: which of them ends the run.
        for (final int gap : new int[] {1, 2, 49, 50, 51, 99, 100, 101, 199, 200, 201, 299, 300, 301, 399, 400, 401}) {
            final StringBuilder both = new StringBuilder(header.replace("SM:t", "SM:s"));
            for (int start = 1001; start <= 1420 + gap; start++) {
                final String read = read("b" + start, "chr1", start, one, "a");
                both.append(start == 1400 + gap ? read.replaceFirst("\t0\t", "\t8\t") : read);
                if (start == 1400) {
                    both.append(read.replace("\t50M\t", "\t2D50M\t"));
                }
            }
            sam("both-" + gap, both.toString());
            for (final String most : List.of("50", "0")) {
                add("both-" + gap + "-" + most, "HaplotypeCaller -R {I}/whole.fasta -I {I}/both-" + gap + ".bam -O {O}.vcf"
                        + " --create-output-variant-index false --read-validation-stringency STRICT --debug-assembly-region-state"
                        + " {O}.state --disable-tool-default-read-filters true --max-reads-per-alignment-start " + most);
            }
        }

        // The same a few bases apart, with one, two or three reads at each start.
        for (int copies = 1; copies <= 3; copies++) {
            for (final boolean ahead : new boolean[] {true, false}) {
                for (int gap = 1; gap <= 8; gap++) {
                    final StringBuilder both = new StringBuilder(header.replace("SM:t", "SM:s"));
                    for (int start = 1001; start < 1400 + gap; start++) {
                        final String read = read("n" + start, "chr1", start, one, "a");
                        final String bad = read.replace("\t50M\t", "\t2D50M\t");
                        both.append(start == 1400 ? ahead ? bad + read : read + bad : read.repeat(copies));
                    }
                    both.append(read("refused", "chr1", 1400 + gap, one, "a").replaceFirst("\t0\t", "\t8\t"));
                    final String name = "both-near-" + copies + ahead + gap;
                    sam(name, both.toString());
                    for (final String most : List.of("50", "0")) {
                        add(name + "-" + most, "HaplotypeCaller -R {I}/whole.fasta -I {I}/" + name + ".bam -O {O}.vcf"
                                + " --create-output-variant-index false --read-validation-stringency STRICT"
                                + " --disable-tool-default-read-filters true --max-reads-per-alignment-start " + most);
                    }
                }
            }
        }
        // The same with a read, or its mate, on a contig beyond the header's: the file is one block, so its index holds.
        for (final String kind : List.of("read", "mate")) {
            for (int gap = 3; gap <= 9; gap++) {
                final StringBuilder both = new StringBuilder(header.replace("SM:t", "SM:s"));
                for (int start = 1381; start < 1400 + gap; start++) {
                    final String read = read("n" + start, "chr1", start, one, "a");
                    both.append(start == 1400 ? read + read.replace("\t50M\t", "\t2D50M\t") : read);
                }
                both.append(read("beyond", "chr1", 1400 + gap, one, "a"));
                final String name = "both-beyond-" + kind + gap;
                sam(name, both.toString());
                final byte[] file = Files.readAllBytes(DIR.resolve("in/" + name + ".bam"));
                final byte[] bytes = ReferenceFilesDump.inflated(file, file.length);
                final int at = new String(bytes, StandardCharsets.ISO_8859_1).indexOf("beyond\0");
                java.nio.ByteBuffer.wrap(bytes).order(java.nio.ByteOrder.LITTLE_ENDIAN).putInt(at - (kind.equals("read") ? 32 : 12), 7);
                Files.write(DIR.resolve("in/" + name + ".bam"), blocks(bytes));
                for (final String most : List.of("50", "0")) {
                    add(name + "-" + most, "HaplotypeCaller -R {I}/whole.fasta -I {I}/" + name + ".bam -O {O}.vcf"
                            + " --create-output-variant-index false --disable-tool-default-read-filters true"
                            + " --max-reads-per-alignment-start " + most);
                }
            }
        }
        // The regions called before a refused read, by the reads at each start and one that a filter takes out.
        for (final String kind : List.of("2", "3", "filtered")) {
            for (int refused = 1649; refused <= 1656; refused++) {
                final StringBuilder other = new StringBuilder(one);
                for (int locus = 1001; locus < 2200; locus++) {
                    if (variants.test(locus)) {
                        other.setCharAt(locus - 1, "CGTA".charAt("ACGT".indexOf(one.charAt(locus - 1))));
                    }
                }
                final StringBuilder taken = new StringBuilder(header.replace("SM:t", "SM:s"));
                for (int start = 1001; start < refused; start++) {
                    final String read = read("h" + start, "chr1", start, start % 2 == 0 ? one : other.toString(), "a");
                    taken.append(kind.equals("filtered") ? read : read.repeat(Integer.parseInt(kind)));
                }
                if (kind.equals("filtered")) {
                    taken.append(read("out", "chr1", refused, one, "a").replaceFirst("\t0\t", "\t1024\t"));
                }
                taken.append(read("refused", "chr1", refused, one, "a").replaceFirst("\t0\t", "\t8\t"));
                final String name = "refused-at-" + kind + "-" + refused;
                sam(name, taken.toString());
                for (final String most : List.of("50", "1", "0")) {
                    add(name + "-" + most, "HaplotypeCaller -R {I}/whole.fasta -I {I}/" + name + ".bam -O {O}.vcf"
                            + " --create-output-variant-index false --read-validation-stringency STRICT --debug-assembly-region-state"
                            + " {O}.state --max-reads-per-alignment-start " + most);
                }
            }
        }

        // The same past the last locus asked for, in the padding.
        for (final String kind : List.of("2", "3")) {
            for (final int end : new int[] {1560, 1600, 1640, 1644, 1645, 1646, 1647, 1648, 1649}) {
                for (final String most : List.of("50", "0")) {
                    add("refused-at-" + kind + "-past-" + end + "-" + most, CASES.get("refused-at-" + kind + "-1649-" + most) + " -L chr1:1001-" + end);
                }
            }
        }
        // The same by Mutect2, whose downsampler is there even with no limit.
        for (int refused = 1645; refused <= 1656; refused++) {
            final StringBuilder other = new StringBuilder(one);
            for (int locus = 1001; locus < 2200; locus++) {
                if (variants.test(locus)) {
                    other.setCharAt(locus - 1, "CGTA".charAt("ACGT".indexOf(one.charAt(locus - 1))));
                }
            }
            final StringBuilder taken = new StringBuilder(header.replace("SM:t", "SM:s"));
            for (int start = 1001; start < refused; start++) {
                taken.append(read("m" + start, "chr1", start, start % 2 == 0 ? one : other.toString(), "a"));
            }
            taken.append(read("refused", "chr1", refused, one, "a").replaceFirst("\t0\t", "\t8\t"));
            final String name = "refused-mutect-" + refused;
            sam(name, taken.toString());
            for (final String most : List.of("50", "0")) {
                add(name + "-" + most, "Mutect2 -R {I}/whole.fasta -I {I}/" + name + ".bam -O {O}.vcf"
                        + " --create-output-variant-index false --read-validation-stringency STRICT --assembly-region-out"
                        + " {O}.igv --max-reads-per-alignment-start " + most);
            }
        }

        // Regions whose next covered locus is outside the intervals: past the last one, or between two.
        for (final int refused : new int[] {2010, 2011, 2012, 2013, 2014, 2040}) {
            final StringBuilder other = new StringBuilder(one);
            for (int locus = 1001; locus < 2200; locus++) {
                if (variants.test(locus)) {
                    other.setCharAt(locus - 1, "CGTA".charAt("ACGT".indexOf(one.charAt(locus - 1))));
                }
            }
            final StringBuilder taken = new StringBuilder(header.replace("SM:t", "SM:s"));
            for (int start = 1001; start <= 1200; start++) {
                taken.append(read("h" + start, "chr1", start, start % 2 == 0 ? one : other.toString(), "a"));
            }
            for (int start = 2010; start < refused; start++) {
                taken.append(read("p" + start, "chr1", start, one, "a"));
            }
            taken.append(read("refused", "chr1", refused, one, "a").replaceFirst("\t0\t", "\t8\t"));
            final String name = "refused-outside-" + refused;
            sam(name, taken.toString());
            for (final String rest : List.of(" -L chr1:1001-2000", " -L chr1:1001-2000 -L chr1:2101-2400", " -L chr1:1001-1249 -L chr1:2101-2400",
                    " -L chr1:1001-1400 -L chr1:1950-2005 -L chr1:2101-2400")) {
                for (final String most : List.of("50", "0")) {
                    add(name + rest.replace(" -L chr1:", "-").replace(' ', '-') + "-" + most, "HaplotypeCaller -R {I}/whole.fasta -I {I}/" + name
                            + ".bam -O {O}.vcf --create-output-variant-index false --read-validation-stringency STRICT"
                            + " --debug-assembly-region-state {O}.state --max-reads-per-alignment-start " + most + rest);
                }
            }
        }

        // A read that cannot be piled up outside the intervals, and one past it that cannot be read.
        for (final int gap : new int[] {1, 2, 3, 4, 20}) {
            for (final String bad : List.of("2D50M", "50M2D")) {
                final StringBuilder both = new StringBuilder(header.replace("SM:t", "SM:s"));
                for (int start = 1001; start < 1400 + gap; start++) {
                    final String read = read("o" + start, "chr1", start, one, "a");
                    both.append(start == 1400 ? read.replace("\t50M\t", "\t" + bad + "\t") : read);
                }
                both.append(read("refused", "chr1", 1400 + gap, one, "a").replaceFirst("\t0\t", "\t8\t"));
                final String name = "both-outside-" + bad + "-" + gap;
                sam(name, both.toString());
                for (final String rest : List.of(" -L chr1:1001-1350", " -L chr1:1001-1350 -L chr1:1500-1600", " -L chr1:1001-1398", " -L chr1:1001-1350 -L chr1:1401-1600")) {
                    for (final String most : List.of("50", "0")) {
                        add(name + rest.replace(" -L chr1:", "-").replace(' ', '-') + "-" + most, "HaplotypeCaller -R {I}/whole.fasta -I {I}/" + name
                                + ".bam -O {O}.vcf --create-output-variant-index false --read-validation-stringency STRICT"
                                + " --disable-tool-default-read-filters true --max-reads-per-alignment-start " + most + rest);
                    }
                }
            }
        }
        // A read whose end cannot be piled up, about where the locus iterator stops for one that cannot be read.
        for (int bad = 1342; bad <= 1346; bad++) {
            final StringBuilder both = new StringBuilder(header.replace("SM:t", "SM:s"));
            for (int start = 1001; start < 1400; start++) {
                final String read = read("n" + start, "chr1", start, one, "a");
                both.append(start == bad ? read.replace("\t50M\t", "\t50M1D\t") : read);
            }
            both.append(read("refused", "chr1", 1400, one, "a").replaceFirst("\t0\t", "\t8\t"));
            final String name = "both-end-" + bad;
            sam(name, both.toString());
            for (final int end : new int[] {1300, 1600}) {
                for (final String most : List.of("50", "0")) {
                    add(name + "-" + end + "-" + most, "HaplotypeCaller -R {I}/whole.fasta -I {I}/" + name
                            + ".bam -O {O}.vcf --create-output-variant-index false --read-validation-stringency STRICT"
                            + " --disable-tool-default-read-filters true --max-reads-per-alignment-start " + most + " -L chr1:1001-" + end);
                }
            }
        }
        // A read that ends in a deletion between two intervals.
        {
            final StringBuilder ends = new StringBuilder(header.replace("SM:t", "SM:s"));
            for (int start = 1001; start < 1400; start++) {
                final String read = read("e" + start, "chr1", start, one, "a");
                ends.append(start == 1330 ? read.replace("\t50M\t", "\t50M2D\t") : read);
            }
            sam("ends-between", ends.toString());
            for (final String rest : List.of(" -L chr1:1001-1350 -L chr1:1500-1600", " -L chr1:1001-1350 -L chr1:1382-1600", " -L chr1:1001-1350")) {
                add("ends-between" + rest.replace(" -L chr1:", "-").replace(' ', '-'), "HaplotypeCaller -R {I}/whole.fasta -I {I}/ends-between.bam"
                        + " -O {O}.vcf --create-output-variant-index false --disable-tool-default-read-filters true" + rest);
            }
        }

        // The same two reads about the end of a window of 10,000 loci.
        for (int bad = 10_998; bad <= 11_002; bad++) {
            for (int gap = 1; gap <= 7; gap += gap == 4 ? 3 : 1) {
                final StringBuilder both = new StringBuilder(header.replace("SM:t", "SM:s"));
                final StringBuilder other = new StringBuilder(one);
                for (int locus = 10_401; locus < 11_100; locus += 60) {
                    other.setCharAt(locus - 1, "CGTA".charAt("ACGT".indexOf(one.charAt(locus - 1))));
                }
                for (int start = 10_301; start < bad + gap; start++) {
                    final String read = read("w" + start, "chr1", start, start % 2 == 0 ? one : other.toString(), "a");
                    both.append(start == bad ? read.replace("\t50M\t", "\t2D50M\t") : read);
                }
                both.append(read("refused", "chr1", bad + gap, one, "a").replaceFirst("\t0\t", "\t8\t"));
                final String name = "both-window-" + bad + "-" + gap;
                sam(name, both.toString());
                for (final String most : List.of("50", "0")) {
                    add(name + "-" + most, "HaplotypeCaller -R {I}/whole.fasta -I {I}/" + name + ".bam -L chr1:1001-12000 -O {O}.vcf"
                            + " --create-output-variant-index false --read-validation-stringency STRICT --debug-assembly-region-state {O}.state"
                            + " --disable-tool-default-read-filters true --max-reads-per-alignment-start " + most);
                }
            }
        }
        // Reads that start where a window of 10,000 loci ends, whose first base is all that tells of a variant.
        for (int start = 10_999; start <= 11_002; start++) {
            final StringBuilder window = new StringBuilder(header.replace("SM:t", "SM:s"));
            final StringBuilder other = new StringBuilder(one);
            other.setCharAt(start - 1, "CGTA".charAt("ACGT".indexOf(one.charAt(start - 1))));
            for (int at = start - 60; at <= start + 60; at += 4) {
                window.append(read("w" + at, "chr1", at, one, "a"));
                if (at == start) {
                    for (int i = 0; i < 12; i++) {
                        window.append(read("v" + i, "chr1", at, other.toString(), "a"));
                    }
                }
            }
            sam("window-" + start, window.toString());
            final String rest = " -R {I}/whole.fasta -I {I}/window-" + start + ".bam -L chr1:1001-12000 -O {O}.vcf --create-output-variant-index false"
                    + " --assembly-region-out {O}.igv";
            for (final String most : List.of("50", "0")) {
                add("window-" + start + "-" + most, "HaplotypeCaller" + rest + " --debug-assembly-region-state {O}.state --max-reads-per-alignment-start " + most);
            }
            for (final String stride : List.of("1", "5", "20")) {
                add("window-" + start + "-stride-" + stride, "Mutect2" + rest + " --downsampling-stride " + stride);
            }
        }

        // Draws of the downsampler where the region before them is just called, or just not.
        final java.util.Random random = new java.util.Random(20261217L);
        final StringBuilder drawn = new StringBuilder();
        for (int at = 0; at < HcDrawOrderDump.LENGTH; at++) {
            drawn.append("ACGT".charAt(random.nextInt(4)));
        }
        text("drawn.fasta", ReferenceFilesDump.wrapped("chr1", drawn.toString()));
        text("drawn.fasta.fai", "chr1\t4000\t6\t60\t61\n");
        text("drawn.dict", "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:4000\n");
        for (int at = 1277; at <= 1280; at++) {
            final List<String[]> rows = new ArrayList<>();
            for (int start = 1, count = 0; start <= 3901; start += 2, count++) {
                if (!HcDrawOrderDump.thinned(start) && (start < at - 88 || start >= at || start == (at - 41 | 1))) {
                    rows.add(HcDrawOrderDump.row(start, "r" + count, count % 2 == 0 ? 0 : 16,
                            HcDrawOrderDump.read(drawn.toString(), start, -1), count));
                }
            }
            for (int i = 0; i < 60; i++) {
                rows.add(HcDrawOrderDump.row(at, "s" + i, 0, HcDrawOrderDump.read(drawn.toString(), at, i % 2 == 0 ? at + 50 : -1), i));
            }
            rows.sort(java.util.Comparator.comparingInt(row -> Integer.parseInt(row[0])));
            sam("drawn-" + at, "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:4000\n@RG\tID:rg1\tSM:s1\n"
                    + rows.stream().map(row -> row[1] + "\n").collect(java.util.stream.Collectors.joining()));
            add("drawn-" + at, "HaplotypeCaller -R {I}/drawn.fasta -I {I}/drawn-" + at + ".bam -O {O}.vcf"
                    + " --create-output-variant-index false");
            for (final int end : new int[] {1150, 1200, 1230, 1240, 1250, 1260, 1270}) {
                add("drawn-" + at + "-after-" + end, CASES.get("drawn-" + at) + " -L chr1:1-" + end + " -L chr1:1300-1900");
                add("drawn-" + at + "-past-" + end, CASES.get("drawn-" + at) + " -L chr1:1-" + end);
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
        for (final String fraction : List.of("-1", "0", "0.5", "1", "1.1", "NaN")) {
            add("segments-overlap-" + fraction, "JointGermlineCNVSegmentation -R {I}/whole.fasta -V {I}/segments.vcf"
                    + " --pedigree {I}/calls.ped -O {O}.vcf --min-sample-set-fraction-overlap " + fraction);
        }
        // A record it refuses, first, in the middle and last: the walker names the one after it.
        final String middle = "chr1\t2101\t.\t" + one.charAt(2100) + "\t<DEL>\t.\t.\tEND=3000\tGT:CN:QS\t0/0/1:1:100\n";
        final String[] records = segments.substring(calls.length()).split("(?<=\n)");
        // A list: `Map.of` has another order in each JVM, and the cases are compared in theirs.
        for (final var order : List.of(Map.entry("middle", List.of(records[0], middle, records[2], records[3])),
                Map.entry("last", List.of(records[0], middle)),
                Map.entry("first", List.of(middle, records[2], records[3])),
                Map.entry("alone", List.of(middle)))) {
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

        // Fewer than ten partitions, of which Spark gives one to the lighter of two groups it draws.
        for (final int size : new int[] {7000, 8000, 12_000, 15_000}) {
            for (int reducers = 2; reducers <= 6; reducers++) {
                add("spark-pileup-few-" + size + "-" + reducers, "PileupSpark -R {I}/whole.fasta -I {I}/parts.bam -O {O}"
                        + " --spark-master local[1] --bam-partition-size " + size + " --num-reducers " + reducers);
            }
        }

        // Pairs on both sides of reads that have none, over several partitions, and the parts of reads with none.
        final String many = bases(80_000, 11);
        final StringBuilder mixed = new StringBuilder(header.replace("SO:coordinate", "SO:unsorted"));
        for (int at = 0; at < 800; at++) {
            final boolean alone = at >= 200 && at < 600;
            mixed.append(String.format("%s%03d\t%d\t*\t0\t0\t*\t*\t0\t0\t%s\t%s\tRG:Z:a%n", alone ? "u" : "p", alone ? at : at / 2,
                    alone ? 4 : at % 2 == 0 ? 77 : 141, many.substring(at * 100, at * 100 + 100), "I".repeat(100)));
        }
        sam("mixed", mixed.toString());
        for (final int pieces : new int[] {1, 2, 4, 7}) {
            add("mixed-" + pieces, "PathSeqFilterSpark -R {I}/whole.fasta -I {I}/mixed.bam --paired-output {O}.p.bam"
                    + " --unpaired-output {O}.u.bam --spark-master local[1] --bam-partition-size "
                    + (Files.size(DIR.resolve("in/mixed.bam")) / pieces + 1));
            add("loose-sharded-" + pieces, "PathSeqFilterSpark -R {I}/whole.fasta -I {I}/loose.bam --paired-output {O}.p.bam"
                    + " --unpaired-output {O} --sharded-output true --spark-master local[1] --bam-partition-size "
                    + (Files.size(DIR.resolve("in/loose.bam")) / pieces + 1));
        }
        // So few that the first of several partitions has none of the reads alone.
        for (final String name : List.of("a", "b", "c", "d", "e")) {
            final StringBuilder few = new StringBuilder(header.replace("SO:coordinate", "SO:unsorted"));
            for (int at = 0; at < 6; at++) {
                few.append(String.format("%s%d\t%d\t*\t0\t0\t*\t*\t0\t0\t%s\t%s\tRG:Z:a%n", name, at < 4 ? at / 2 : at,
                        at >= 4 ? 4 : at % 2 == 0 ? 77 : 141, many.substring(at * 100, at * 100 + 100), "I".repeat(100)));
            }
            sam("few-" + name, few.toString());
            add("few-" + name, "PathSeqFilterSpark -R {I}/whole.fasta -I {I}/few-" + name + ".bam --paired-output {O}.p.bam"
                    + " --unpaired-output {O}.u.bam --sharded-output true --spark-master local[1] --bam-partition-size "
                    + (Files.size(DIR.resolve("in/few-" + name + ".bam")) / 4 + 1));
        }
        // A text read in several splits and written as one.
        add("loose-text", "PrintReadsSpark -I {I}/loose.sam -O {O}.sam --spark-master local[1] --bam-partition-size "
                + (Files.size(DIR.resolve("in/loose.sam")) / 4 + 1));

        // Reads that share a name, a place and their flags, in another order than that of their hits.
        final StringBuilder hits = new StringBuilder(header);
        for (final int hit : new int[] {3, 1, 2}) {
            hits.append(read("h", "chr1", 101, one, "a").replace("h\t0", "h\t256").replace("RG:Z:a", "RG:Z:a\tHI:i:" + hit));
        }
        hits.append(read("h", "chr1", 501, one, "a"));
        sam("hits", hits.toString());
        add("hits", "MarkDuplicatesSpark -I {I}/hits.bam -O {O}.bam --spark-master local[1]");

        // Pairs whose first ends are at one place, by the place of their second.
        for (final int[] mates : new int[][] {{301, 401}, {401, 301}, {301, 301}}) {
            final StringBuilder tied = new StringBuilder(header.replace("SO:coordinate", "SO:duplicate"));
            for (int at = 0; at < 2; at++) {
                tied.append(read("p" + at, "chr1", 101, one, "a").replace("\t0\tchr1", "\t99\tchr1")
                        .replace("\t*\t0\t0\t", "\t=\t" + mates[at] + "\t" + (mates[at] - 51) + "\t").replace("RG:Z:a", "MC:Z:50M\tRG:Z:a"));
            }
            final String name = "duplicate-order-" + mates[0] + "-" + mates[1];
            text(name + ".sam", tied.toString());
            add(name, "PrintReads -I {I}/" + name + ".sam -O {O}.bam --create-output-bam-index false");
        }

        // Qualities past 93, which only the bytes of a BAM can hold, on either side of a comparison.
        for (final int quality : new int[] {40, 94, 200}) {
            try (final var in = htsjdk.samtools.SamReaderFactory.makeDefault().open(DIR.resolve("in/reads.bam"));
                 final var out = new htsjdk.samtools.SAMFileWriterFactory()
                         .makeBAMWriter(in.getFileHeader(), true, DIR.resolve("in/quality-" + quality + ".bam"))) {
                in.forEach(read -> {
                    final byte[] qualities = read.getBaseQualities().clone();
                    qualities[7] = (byte) quality;
                    read.setBaseQualities(qualities);
                    out.addAlignment(read);
                });
            }
        }
        for (final String pair : List.of("40 94", "94 40", "94 94", "40 200", "200 40")) {
            add("qualities-" + pair.replace(' ', '-'), "CompareBaseQualities {I}/quality-" + pair.replace(" ", ".bam {I}/quality-")
                    + ".bam -O {O}.txt");
        }

        // Runs of one base called one too long, by qualities worse than those of their `t0` tag.
        final StringBuilder flows = new StringBuilder(header.replace("PL:ILLUMINA", "PL:ULTIMA\tFO:TGCATGCATGCA"));
        for (int at = 0; at < 15; at++) {
            final int start = 1001 + at * 3;
            final StringBuilder called = new StringBuilder(one.substring(start - 1, start + 99));
            called.setCharAt(1050 - start, "CGTA".charAt("ACGT".indexOf(one.charAt(1049))));
            flows.append(String.format("f%02d\t0\tchr1\t%d\t60\t100M\t*\t0\t0\t%s\t%s\tRG:Z:a\ttp:B:c%s\tt0:Z:%s%n", at, start, called,
                    "+5".repeat(50), ",-1,0".repeat(50), "5?".repeat(50)));
        }
        sam("flows", flows.toString());
        // Reads over a base that they have not, whose quality in the reference model is the one no table has.
        final StringBuilder gapped = new StringBuilder(header.replace("PL:ILLUMINA", "PL:ULTIMA\tFO:TGCATGCATGCA"));
        for (int start = 1001; start < 1041; start += 2) {
            gapped.append(String.format("g%d\t0\tchr1\t%d\t60\t%dM1D%dM\t*\t0\t0\t%s\t%s\tRG:Z:a\ttp:B:c%s%n", start, start, 1060 - start,
                    start - 960, one.substring(start - 1, 1059) + one.substring(1060, start + 100), "I".repeat(100), ",0".repeat(100)));
        }
        sam("gapped", gapped.toString());
        for (final int lowest : new int[] {0, 1, 10}) {
            for (final String engine : List.of("PairHMM", "FlowBased")) {
                add("deletion-quality-" + lowest + "-" + engine, "HaplotypeCaller -R {I}/whole.fasta -I {I}/gapped.bam -L chr1:1001-1160"
                        + " -O {O}.vcf --reference-model-deletion-quality -1 --min-base-quality-score " + lowest
                        + " --likelihood-calculation-engine " + engine);
            }
        }
        // No flow order, of a sample with reads and of one ahead of it without.
        for (final String input : List.of("gaps", "unread")) {
            for (final String engine : List.of("FlowBased", "FlowBasedHMM")) {
                add("no-flow-order-" + input + "-" + engine, "HaplotypeCaller -R {I}/whole.fasta -I {I}/" + input
                        + ".bam -L chr1:1001-2100 -O {O}.vcf --likelihood-calculation-engine " + engine);
            }
        }

        // Haplotypes over two long runs of one base, the first of them where the span starts or just after.
        final StringBuilder runs = new StringBuilder(one.substring(0, 600));
        runs.replace(199, 207, "CAAAAAAA").replace(207, 208, "G").replace(229, 237, "TCCCCCCA");
        final String changed = runs.substring(0, 249) + "CGTA".charAt("ACGT".indexOf(runs.charAt(249))) + runs.substring(250);
        text("runs.fasta", ReferenceFilesDump.wrapped("chr1", runs.toString()));
        text("runs.fasta.fai", "chr1\t600\t6\t60\t61\n");
        text("runs.dict", "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:600\n");
        final String over = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:600\n@RG\tID:a\tSM:s\tLB:one\tPL:ILLUMINA\n";
        final StringBuilder covering = new StringBuilder(over);
        for (int start = 205; start < 248; start += 3) {
            covering.append(read("c" + start, "chr1", start, start % 2 == 0 ? runs.toString() : changed, "a"));
        }
        sam("runs", covering.toString());
        text("runs-calls.vcf", GVCF.replace("length=" + LONG, "length=600").replace("##contig=<ID=chr2,length=500>\n", "") + "chr1\t250\t.\t" + runs.charAt(249) + "\t" + changed.charAt(249) + "\t100\tPASS\t.\tGT\t0/1\n");
        ReferenceFilesDump.index(DIR.resolve("in/runs-calls.vcf"));
        // A base less of the second run, by how long a run is collapsed.
        final StringBuilder fewer = new StringBuilder(over);
        for (int start = 182; start < 230; start++) {
            fewer.append("f" + start + "\t0\tchr1\t" + start + "\t60\t" + (231 - start) + "M1D" + (start - 181) + "M\t*\t0\t0\t"
                    + runs.substring(start - 1, 230) + runs.substring(231, start + 50) + "\t" + "I".repeat(50) + "\tRG:Z:a\n");
        }
        sam("runs-fewer", fewer.toString());
        for (final String tool : List.of("HaplotypeCaller", "Mutect2")) {
            for (final String size : List.of("0", "4", "5", "6", "7", "12", "4 --flow-assembly-collapse-partial-mode")) {
                add("runs-fewer-" + tool + "-" + size.replace(' ', '-'), tool + " -R {I}/runs.fasta -I {I}/runs-fewer.bam -O {O}.vcf"
                        + " --create-output-variant-index false --flow-assembly-collapse-hmer-size " + size);
            }
        }
        // Reads at both ends of a contig, whose loci have no base on one side.
        final StringBuilder ends = new StringBuilder(over);
        for (int at = 0; at < 6; at++) {
            ends.append(read("e" + at, "chr1", 1, at % 2 == 0 ? runs.toString() : changed, "a"));
        }
        for (int at = 0; at < 6; at++) {
            ends.append(read("z" + at, "chr1", 551, at % 2 == 0 ? runs.toString() : changed, "a"));
        }
        sam("runs-ends", ends.toString());
        add("runs-ends", "Mutect2 -R {I}/runs.fasta -I {I}/runs-ends.bam -O {O}.vcf --create-output-variant-index false --f1r2-tar-gz {O}.tar.gz");
        add("runs-ends-pileup", CASES.get("runs-ends") + " --pileup-detection");
        for (final String size : List.of("0", "5", "7", "12")) {
            add("runs-fewer-bamout-" + size, CASES.get("runs-fewer-Mutect2-" + size) + " --bam-output {O}.bam");
        }
        for (final String fraction : List.of("0", "0.1", "0.5")) {
            add("somatic-blocks-" + fraction, "Mutect2 -R {I}/runs.fasta -I {I}/runs.bam -O {O}.vcf --create-output-variant-index false"
                    + " -ERC GVCF --minimum-allele-fraction " + fraction);
        }
        // Reads with another base that also differ elsewhere, by what a tag tells of it.
        for (final String tag : List.of("", "NM:i:0", "NM:i:30", "MZ:i:200", "MZ:i:0")) {
            final StringBuilder differing = new StringBuilder(over);
            for (int start = 205; start < 248; start += 3) {
                final StringBuilder bases = new StringBuilder(start % 2 == 0 ? runs.toString() : changed);
                for (int at = start; start % 2 == 1 && at < start + 50; at += 9 + start % 4) {
                    bases.setCharAt(at, "CGTA".charAt("ACGT".indexOf(bases.charAt(at))));
                }
                differing.append(read("d" + start, "chr1", start, bases.toString(), "a").replace("\n", (tag.isEmpty() ? "" : "\t" + tag) + "\n"));
            }
            final String name = "differing" + tag.replace(':', '-');
            sam(name, differing.toString());
            for (final String tool : List.of("HaplotypeCaller", "Mutect2")) {
                add(name + "-" + tool, tool + " -R {I}/runs.fasta -I {I}/" + name + ".bam -O {O}.vcf --create-output-variant-index false"
                        + " --pileup-detection --bam-output {O}.bam");
            }
        }
        // Clips that are the other strand of the reference at the far end of the fragment.
        final StringBuilder looped = new StringBuilder(over);
        final String ahead = reversed(runs.substring(389, 439));
        final String behind = reversed(runs.substring(299, 349));
        for (int at = 0; at < 12; at++) {
            looped.append("p" + at + "\t99\tchr1\t300\t60\t50S50M\t=\t" + 395 + "\t145\t" + ahead + runs.substring(299, 349)
                    + "\t" + "I".repeat(100) + "\tRG:Z:a\n");
        }
        for (int at = 0; at < 12; at++) {
            looped.append("p" + at + "\t147\tchr1\t395\t60\t50M50S\t=\t300\t-145\t" + runs.substring(394, 444) + behind
                    + "\t" + "I".repeat(100) + "\tRG:Z:a\n");
        }
        sam("looped", looped.toString());
        for (final String more : List.of("", " --ignore-itr-artifacts")) {
            add("looped" + more.replace(' ', '-'), "Mutect2 -R {I}/runs.fasta -I {I}/looped.bam -O {O}.vcf --create-output-variant-index false"
                    + " --bam-output {O}.bam -ERC BP_RESOLUTION" + more);
        }
        // Shards of no record, which end where the count of shards does.
        new Main().instanceMain(new String[] {"PrintReads", "-R", DIR.resolve("in/runs.fasta").toString(), "-I",
                DIR.resolve("in/runs.bam").toString(), "-O", DIR.resolve("in/runs.cram").toString()});
        for (final String count : List.of("-2", "-1", "1")) {
            add("empty-shards-" + count, "SplitCRAM -I {I}/runs.cram -O {O}-%04d.cram --shard-records 0 --shard-max-output-count " + count);
        }

        // What a resource holds of a site.
        final String[] site = call("chr1", one, 230_000).split("\t");
        final String other = call("chr1", one, 264_000).split("\t")[4];
        text("known.vcf", GVCF.replace("##contig=<ID=chr1", "##FILTER=<ID=low,Description=\"l\">\n##FILTER=<ID=far,Description=\"f\">\n##contig=<ID=chr1")
                + String.join("\t", "chr1", "230000", "rs9", site[3], site[4], "50", "low;far", "DP=7", "GT", "0/1") + "\n"
                + String.join("\t", "chr1", "264000", ".", call("chr1", one, 264_000).split("\t")[3], other, "50", "PASS", "DP=9", "GT", "0/1") + "\n");
        ReferenceFilesDump.index(DIR.resolve("in/known.vcf"));
        for (final String more : List.of("", " --resource-allele-concordance")) {
            add("expressions" + more.replace(' ', '-'), "VariantAnnotator -R {I}/whole.fasta -V {I}/near-calls.vcf --resource:known {I}/known.vcf"
                    + " -E known.ID -E known.ALT -E known.FILTER -E known.DP -E known.AF -O {O}.vcf --create-output-variant-index false" + more);
        }

        // A progress of every zeroth record.
        gvcf("later-calls", call("chr1", one, 300_000));
        gvcf("spread-calls", near + call("chr1", one, 350_000));
        text("their-calls.vcf", Files.readString(DIR.resolve("in/later-calls.vcf")).replace("FORMAT\ts\n", "FORMAT\tt\n"));
        for (final String shards : List.of("near later", "later near", "spread later", "near their")) {
            final String[] names = shards.split(" ");
            add("gather-zeroth-" + String.join("-", names), "GatherVcfsCloud -I {I}/" + names[0] + "-calls.vcf -I {I}/" + names[1]
                    + "-calls.vcf -O {O}.vcf --progress-logger-frequency 0");
        }

        // Two files, or two records of one, that tell of another reference base at a place.
        final String as = one.charAt(499) == 'A' ? "C" : "A";
        final String hom = "chr1\t500\t.\t%1$s\t%1$sT,<NON_REF>\t.\t.\tDP=30\tGT:DP:GQ:PL\t0/1:30:60:60,0,60,90,90,90\n";
        gvcf("base-one", hom.formatted(one.charAt(499)));
        text("base-two.vcf", (GVCF + hom.formatted(as)).replace("FORMAT\ts\n", "FORMAT\tt\n"));
        ReferenceFilesDump.index(DIR.resolve("in/base-two.vcf"));
        gvcf("base-both", hom.formatted(one.charAt(499)) + hom.formatted(as));
        add("bases-combined", "CombineGVCFs -R {I}/whole.fasta -V {I}/base-one.vcf -V {I}/base-two.vcf -O {O}.vcf");
        for (final String tool : List.of("CombineGVCFs", "GenotypeGVCFs", "ReblockGVCF")) {
            add("bases-both-" + tool, tool + " -R {I}/whole.fasta -V {I}/base-both.vcf -O {O}.vcf");
            add("no-non-ref-" + tool, tool + " -R {I}/whole.fasta -V {I}/known.vcf -O {O}.vcf");
        }
        for (final int start : new int[] {190, 200, 201}) {
            final StringBuilder haplotypes = new StringBuilder(over);
            for (final String bases : List.of(runs.toString(), changed)) {
                haplotypes.append("HC_").append(haplotypes.length()).append("\t0\tchr1\t").append(start).append("\t60\t100M\t*\t0\t0\t")
                        .append(bases, start - 1, start + 99).append('\t').append("I".repeat(100)).append("\tRG:Z:a\n");
            }
            sam("runs-" + start, haplotypes.toString());
            for (final String mode : List.of("0", "3", "4", "5", "6", "4 --flow-assembly-collapse-partial-mode")) {
                add("recaller-" + start + "-" + mode.replace(' ', '-'), "HaplotypeBasedVariantRecaller -R {I}/runs.fasta -I {I}/runs.bam"
                        + " --alleles-file-vcf {I}/runs-calls.vcf --haplotypes-file-bam {I}/runs-" + start + ".bam --matrix-file-csv {O}.csv"
                        + " --flow-assembly-collapse-hmer-size " + mode);
            }
        }
        for (final String more : List.of("", " --flow-use-t0-tag", " --flow-fill-empty-bins-value 0.0001",
                " --flow-use-t0-tag --flow-fill-empty-bins-value 0.0001")) {
            add("flows" + more.replace(' ', '-'), "FlowFeatureMapper -R {I}/whole.fasta -I {I}/flows.bam -O {O}.vcf"
                    + " --create-output-variant-index false" + more);
        }

        // A read, or its mate, on a contig that the header has not.
        for (final String kind : List.of("read", "mate")) {
            final String stray = read("s", kind.equals("read") ? "chr9" : "chr1", 101, one, "a");
            text("stray-" + kind + ".sam", header.replace("SO:coordinate", "SO:unsorted")
                    + (kind.equals("read") ? stray : stray.replace("\t0\tchr1", "\t1\tchr1").replace("\t*\t0\t0\t", "\tchr9\t301\t0\t")));
            for (final String tool : List.of("PrintReadsSpark", "PrintReadsSpark --read-filter GoodCigarReadFilter", "RevertSamSpark",
                    "MarkDuplicatesSpark", "SortSamSpark")) {
                add("stray-" + kind + "-" + tool.replace(' ', '_'), tool + " -I {I}/stray-" + kind + ".sam -O {O}.bam --spark-master local[1]");
            }
        }

        for (final var file : Files.list(DIR.resolve("in")).sorted().toList()) {
            System.out.println("file " + file.getFileName() + "=" + Base64.getEncoder().encodeToString(Files.readAllBytes(file)));
        }
        CASES.forEach((name, line) -> System.out.println("tool " + name + "\t" + line));
        for (final String name : CASES.keySet()) {
            if (name.matches(System.getProperty("edges", ".*"))) {
                run(name);
            }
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
            if (name.matches("(caller|refused|both)-.*")) {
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
                // One past those told is read as a count, for which GATK makes room: "chr2" would ask for 4 GB.
                final String name = contig > told ? "\1\1\1\1" : "chr" + contig;
                to.put((name + "\0").getBytes(StandardCharsets.UTF_8)).putInt(400_000 + contig);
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

    static String reversed(final String bases) {
        return htsjdk.samtools.util.SequenceUtil.reverseComplement(bases);
    }

    static byte[] joined(final byte[] one, final byte[] two) {
        final byte[] both = java.util.Arrays.copyOf(one, one.length + two.length);
        System.arraycopy(two, 0, both, one.length, two.length);
        return both;
    }

    static byte[] blocks(final String text) throws Exception {
        return blocks(text.getBytes(StandardCharsets.UTF_8));
    }

    static byte[] blocks(final byte[] text) throws Exception {
        final ByteArrayOutputStream bytes = new ByteArrayOutputStream();
        try (final BlockCompressedOutputStream out = new BlockCompressedOutputStream(bytes, (Path) null)) {
            out.write(text);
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
