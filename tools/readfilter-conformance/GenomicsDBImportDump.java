/*
 * GenomicsDBImport through Main: its refusals, and the workspace it writes.
 *
 * The importer is native: htsjdk's VCF encoder feeds each VariantContext to a fork of htslib, whose
 * records `VCF2Binary` turns into cells that `LoaderArrayWriter` orders and TileDB writes as gzipped
 * tiles. Two runs of the reference differ in three things only, and this dump masks exactly those:
 *
 *   - A FRAGMENT'S NAME is `__<uuid><thread id>_<milliseconds>`, so it is listed as `fragment-<n>`,
 *     numbered by that timestamp.
 *   - A BATCH'S ROW BOUNDS are in `genomicsdb_meta_<uuid>.json`, listed as `genomicsdb_meta_<n>.json`,
 *     numbered by their content.
 *   - THE COMMAND LINE IN vcfheader.vcf records its `Date`.
 *
 * `__array_schema.tdb` also holds the array's absolute path, which moves with the run's directory,
 * and is listed with that length-prefixed path reduced to the array's own name.
 *
 * Everything else, every tile of every attribute included, is compared byte for byte.
 *
 * Output:
 *
 *     input\t<name>\t<base64 of a fixture file>
 *     argv\t<label>\t<the command line, tab-separated, escaped>
 *     returned\t<label>\t<what the tool returned, escaped>
 *     stdout\t<label>\t<what the tool printed, escaped>
 *     error\t<label>\t<exception class>:<message, escaped, cwd masked>
 *     died\t<label>\t<the exit status of a JVM the library took down>
 *     place\t<label>\t<file of the workspace>\t<base64 of what is put there before the update>
 *     dir\t<label>\t<a directory under the run's output, masked>
 *     file\t<label>\t<path under the run's output, masked>\t<base64 of its masked bytes>
 *
 * A refused run's files are not listed: the reference stops inside the native loader having written
 * part of a workspace, and which part depends on its buffers.
 *
 * Usage: GenomicsDBImportDump
 */

import org.broadinstitute.hellbender.Main;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Base64;
import java.util.Comparator;
import java.util.List;
import java.util.stream.Collectors;
import java.util.stream.Stream;

public class GenomicsDBImportDump {

    static final Path DIR = Path.of("genomicsdb-dump");

    static final String HEADER = "##fileformat=VCFv4.2\n"
            + "##ALT=<ID=NON_REF,Description=\"Represents any possible alternative allele\">\n"
            + "##FILTER=<ID=PASS,Description=\"All filters passed\">\n"
            + "##FILTER=<ID=LowQual,Description=\"Low quality\">\n"
            + "##FILTER=<ID=FilterA,Description=\"a\">\n"
            + "##FILTER=<ID=FilterB,Description=\"b\">\n"
            + "##FILTER=<ID=zzz,Description=\"z\">\n"
            + "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"ad\">\n"
            + "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"dp\">\n"
            + "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"gq\">\n"
            + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"gt\">\n"
            + "##FORMAT=<ID=FT,Number=1,Type=String,Description=\"ft\">\n"
            + "##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"min dp\">\n"
            + "##FORMAT=<ID=PGT,Number=1,Type=String,Description=\"pgt\">\n"
            + "##FORMAT=<ID=PID,Number=1,Type=String,Description=\"pid\">\n"
            + "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"pl\">\n"
            + "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"ps\">\n"
            + "##FORMAT=<ID=SB,Number=4,Type=Integer,Description=\"sb\">\n"
            + "##FORMAT=<ID=XF,Number=R,Type=Float,Description=\"xf\">\n"
            + "##FORMAT=<ID=XI,Number=.,Type=Integer,Description=\"xi\">\n"
            + "##FORMAT=<ID=XS,Number=.,Type=String,Description=\"xs\">\n"
            + "##INFO=<ID=AS_QUALapprox,Number=1,Type=String,Description=\"x\">\n"
            + "##INFO=<ID=AS_RAW_BaseQRankSum,Number=1,Type=String,Description=\"x\">\n"
            + "##INFO=<ID=AS_RAW_MQ,Number=1,Type=String,Description=\"x\">\n"
            + "##INFO=<ID=AS_RAW_MQRankSum,Number=1,Type=String,Description=\"x\">\n"
            + "##INFO=<ID=AS_RAW_ReadPosRankSum,Number=1,Type=String,Description=\"x\">\n"
            + "##INFO=<ID=AS_SB_TABLE,Number=1,Type=String,Description=\"x\">\n"
            + "##INFO=<ID=AS_VarDP,Number=1,Type=String,Description=\"x\">\n"
            + "##INFO=<ID=BaseQRankSum,Number=1,Type=Float,Description=\"x\">\n"
            + "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"x\">\n"
            + "##INFO=<ID=END,Number=1,Type=Integer,Description=\"x\">\n"
            + "##INFO=<ID=F2,Number=2,Type=Float,Description=\"x\">\n"
            + "##INFO=<ID=FG,Number=G,Type=Integer,Description=\"x\">\n"
            + "##INFO=<ID=FLG,Number=0,Type=Flag,Description=\"x\">\n"
            + "##INFO=<ID=FR,Number=R,Type=Float,Description=\"x\">\n"
            + "##INFO=<ID=MLEAC,Number=A,Type=Integer,Description=\"x\">\n"
            + "##INFO=<ID=MLEAF,Number=A,Type=Float,Description=\"x\">\n"
            + "##INFO=<ID=MQ_DP,Number=1,Type=Integer,Description=\"x\">\n"
            + "##INFO=<ID=NF,Number=.,Type=Float,Description=\"x\">\n"
            + "##INFO=<ID=NI,Number=.,Type=Integer,Description=\"x\">\n"
            + "##INFO=<ID=QUALapprox,Number=1,Type=Integer,Description=\"x\">\n"
            + "##INFO=<ID=RAW_GT_COUNT,Number=3,Type=Integer,Description=\"x\">\n"
            + "##INFO=<ID=RAW_MQandDP,Number=2,Type=Integer,Description=\"x\">\n"
            + "##INFO=<ID=ReadPosRankSum,Number=1,Type=Float,Description=\"x\">\n"
            + "##INFO=<ID=TREE_SCORE,Number=1,Type=Float,Description=\"x\">\n"
            + "##INFO=<ID=TXT,Number=.,Type=String,Description=\"x\">\n"
            + "##INFO=<ID=VarDP,Number=1,Type=Integer,Description=\"x\">\n"
            + "##contig=<ID=chr1,length=100000>\n"
            + "##contig=<ID=chr2,length=50000>\n"
            + "##contig=<ID=chr3,length=2000>\n"
            + "##source=HaplotypeCaller\n";

    static final String BLOCK = "GT:DP:GQ:MIN_DP:PL";

    /** One line of a VCF: CHROM POS ID REF ALT QUAL FILTER INFO FORMAT sample. */
    static String line(final String contig, final int position, final String id, final String ref,
            final String alt, final String qual, final String filter, final String info,
            final String format, final String value) {
        return String.join("\t", contig, Integer.toString(position), id, ref, alt, qual, filter, info, format, value)
                + "\n";
    }

    static String block(final String contig, final int position, final int end, final String value) {
        return line(contig, position, ".", "A", "<NON_REF>", ".", ".", "END=" + end, BLOCK, value);
    }

    static String vcf(final String sample, final String header, final String... lines) {
        return header + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + sample + "\n"
                + String.join("", lines);
    }

    static String rich() {
        return vcf("A", HEADER,
                block("chr1", 1, 99, "0/0:10:30:9:0,30,450"),
                line("chr1", 100, "rs1", "C", "T,<NON_REF>", "50.64", "PASS",
                        "AS_RAW_BaseQRankSum=|0.5,1,-1.2,2|;AS_RAW_MQ=100.00|200.00|0.00;AS_RAW_MQRankSum=|1.5,1|;"
                                + "AS_RAW_ReadPosRankSum=|-0.7,3,2.0,1|;AS_SB_TABLE=1,2|3,4|0,0;AS_QUALapprox=|50|0;"
                                + "AS_VarDP=5|7|0;BaseQRankSum=0.5;DP=12;MLEAC=1,0;MLEAF=0.500,0.00;RAW_MQandDP=43200,12;"
                                + "ReadPosRankSum=-0.3;QUALapprox=50;VarDP=12;RAW_GT_COUNT=0,1,0;TREE_SCORE=1.25",
                        "GT:AD:DP:GQ:PL:SB", "0/1:5,7,0:12:50:50,0,70,65,91,156:1,2,3,4"),
                block("chr1", 101, 200, "0/0:11:33:10:0,33,495"),
                // A deletion with a spanning allele, its span overlapped by the next two records.
                line("chr1", 201, ".", "ATT", "A,*,<NON_REF>", "99.9", "LowQual;FilterB;FilterA;zzz",
                        "DP=9;FLG;NI=1,.,3;NF=1.5,.,2.5;FR=1,2,3,4;F2=.,0.5;FG=1,2,3,4,5,6,7,8,9,10;TXT=one,two",
                        "GT:AD:DP:GQ:PGT:PID:PL:PS:SB",
                        "0|1:1,8,0,0:9:20:0|1:201_A_T:100,0,20,110,30,130,120,40,140,150:201:0,1,4,4"),
                line("chr1", 202, ".", "T", "*,<NON_REF>", "1e-3", "FilterA", "DP=4", "GT:AD:GQ:PL",
                        "1/1:0,4,0:12:120,12,0,120,12,120"),
                line("chr1", 203, ".", "T", "G,<NON_REF>", "0", ".",
                        "F2=1,2;NI=.;NF=.;TXT=.;BaseQRankSum=NaN;ReadPosRankSum=Infinity", "GT:AD:FT:XF:XI:XS",
                        "./.:1,2,3:bad:1.5,.,2.5:1,.,3:a,b"),
                line("chr1", 300, ".", "T", "<NON_REF>", ".", ".", "END=400", "GT:DP:GQ:FT", ".:1:.:PASS"),
                line("chr1", 401, ".", "T", "A,<NON_REF>", ".", ".", "MLEAC=.,1;FG=1;TXT=", "GT:XS:XI", "1:single:7"),
                line("chr1", 402, ".", "TAA", "T,TA,<NON_REF>", ".", ".", "AS_RAW_MQ=1|2|3|4;AS_SB_TABLE=1|2|3|4",
                        "GT", "0|1|2"),
                line("chr1", 410, ".", "A", "ATT,<NON_REF>", ".", ".", "AS_RAW_BaseQRankSum=NaN,1|,|;AS_QUALapprox=0x10|010|-3",
                        "GT", "0/1"),
                line("chr1", 420, ".", "AC", "A,<NON_REF>", ".", ".", ".", "GT", "1/1"),
                block("chr2", 1, 500, "0/0:8:24:7:0,24,360"),
                line("chr2", 600, ".", "A", "C,<NON_REF>", ".", ".", "DP=3;AS_VarDP=1|.|0", "GT:AD:DP", "0/1:1,2,0:3"));
    }

    static String blocks() {
        return vcf("B", HEADER,
                block("chr1", 1, 149, "0/0:10:30:9:0,30,450"),
                block("chr1", 150, 1000, "0/0:10:30:9:0,30,450"),
                line("chr1", 1001, ".", "A", "C,<NON_REF>", "12.5", ".", "DP=5", "GT:AD:DP:GQ:PL",
                        "0/1:2,3,0:5:9:9,0,9,20,30,40"),
                block("chr1", 1002, 2500, "0/0:11:33:10:0,33,495"),
                block("chr2", 400, 700, "0/0:8:24:7:0,24,360"));
    }

    /** Blocks just ahead of the partition chr1:150-1500, and one running past its end. */
    static String around() {
        return vcf("C", HEADER,
                block("chr1", 140, 145, "0/0:1:1:1:0,1,2"),
                block("chr1", 146, 149, "0/0:1:1:1:0,1,2"),
                block("chr1", 150, 150, "0/0:1:1:1:0,1,2"),
                block("chr1", 151, 151, "0/0:1:1:1:0,1,2"),
                line("chr1", 152, ".", "ATC", "A,<NON_REF>", ".", ".", "DP=2", "GT:AD", "0/1:1,1,0"),
                block("chr1", 1490, 1600, "0/0:1:1:1:0,1,2"));
    }

    /** More than two tiles' worth of cells, the blocks counting twice. */
    static String many() {
        final StringBuilder lines = new StringBuilder();
        long state = 7;
        int position = 1;
        final String[] bases = {"A", "C", "G", "T"};
        while (position < 9000) {
            state = (state * 1103515245L + 12345L) & 0x7fffffffL;
            final int a = (int) (state >> 8);
            final int depth = a % 97;
            final int likelihood = a % 2999;
            if (a % 2 == 0) {
                final int end = position + (a % 13);
                lines.append(block("chr1", position, end,
                        "0/0:" + depth + ":" + (a % 89) + ":" + (a % 83) + ":0," + likelihood + "," + (likelihood * 2)));
                position = end + 1;
            } else {
                final String ref = bases[a % 4];
                final String alt = bases[(a + 1 + a % 3) % 4];
                lines.append(line("chr1", position, ".", ref, alt + ",<NON_REF>", (a % 900) + "." + (a % 90), ".",
                        "AS_RAW_MQ=" + (a % 99991) + ".00|" + (a % 9973) + ".00|0.00;DP=" + depth + ";RAW_MQandDP="
                                + (a % 99991) + "," + depth,
                        "GT:AD:DP:GQ:PL:SB",
                        "0/1:" + (a % 50) + "," + (a % 40) + ",0:" + depth + ":" + (a % 89) + ":" + likelihood
                                + ",0," + (a % 1999) + "," + (a % 1499) + "," + (a % 999) + "," + (a % 499)
                                + ":" + (a % 7) + "," + (a % 5) + "," + (a % 3) + "," + (a % 11)));
                position += 1;
            }
        }
        return vcf("BIG", HEADER, lines.toString());
    }

    static final String ONE = line("chr1", 5, ".", "A", "C,<NON_REF>", ".", ".", ".", "GT", "0/1");

    public static void main(final String[] args) throws Exception {
        if (args.length > 0) {
            run(args[0], Arrays.copyOfRange(args, 1, args.length));
            System.out.flush();
            System.exit(0);
        }
        Files.createDirectories(DIR);
        input("a.g.vcf", rich());
        input("b.g.vcf", blocks());
        input("c.g.vcf", around());
        input("d.g.vcf", vcf("D", HEADER, block("chr1", 10, 5000, "0/0:1:1:1:0,1,2")));
        input("big.g.vcf", many());
        input("eq.g.vcf", vcf("S=1&<x>'q", HEADER, ONE));
        input("nopass.g.vcf", vcf("NP", HEADER.replace("##FILTER=<ID=PASS,Description=\"All filters passed\">\n", ""),
                line("chr1", 5, ".", "A", "C,<NON_REF>", ".", "PASS", ".", "GT", "0/1"),
                line("chr1", 6, ".", "A", "C,<NON_REF>", ".", "FilterA", ".", "GT", "0/1")));
        final StringBuilder quals = new StringBuilder();
        int at = 10;
        for (final String qual : List.of("0.001", "0.005", "0.0049", "1e-3", "2.5e1", "1000000.5", "0.0", "3.14159265358979",
                "1e10", "9.999", "7e-5", "12345.678")) {
            quals.append(line("chr1", at++, ".", "A", "C,<NON_REF>", qual, ".", ".", "GT", "0/1"));
        }
        input("qual.g.vcf", vcf("Q", HEADER, quals.toString()));
        input("values.g.vcf", vcf("V", HEADER,
                line("chr1", 10, ".", "A", "C,<NON_REF>", ".", ".", "TXT=a,.,b", "GT", "0/1"),
                line("chr1", 11, ".", "A", "C,<NON_REF>", ".", ".", "TXT=.,b;FLG", "GT:XS", "0/1:.,b"),
                line("chr1", 12, ".", "A", "C,<NON_REF>", ".", ".", "TXT=a,b", "GT:XS", "0/1:a,."),
                line("chr1", 13, ".", "A", "C,<NON_REF>", ".", ".", "FLG=1", "GT:GQ:DP:PL", "0/1:120:007:."),
                line("chr1", 14, ".", "A", "C,<NON_REF>", ".", ".", "NI=1;NF=2.5;MLEAC=.,.;MLEAF=.,.;FR=.,.,.", "GT:XI:XF", "0/1:.,.:.,.,."),
                line("chr1", 15, ".", "A", "C,<NON_REF>", ".", ".", "F2=.,.;RAW_MQandDP=.,.;DP=007;BaseQRankSum=1.50", "GT:XF:XI", "0/1:1.50,2e0,.:+3,04"),
                line("chr1", 16, ".", "A", "C,<NON_REF>", ".", ".", ".", "GT:DP:GQ", "0/1"),
                line("chr1", 17, ".", "A", "C,<NON_REF>", ".", ".", ".", "GT:AD:DP", "./.:.:.")));
        // A block-compressed input, read through its tabix index.
        final ByteArrayOutputStream compressed = new ByteArrayOutputStream();
        try (htsjdk.samtools.util.BlockCompressedOutputStream stream =
                new htsjdk.samtools.util.BlockCompressedOutputStream(compressed, (java.nio.file.Path) null)) {
            stream.write(blocks().getBytes(StandardCharsets.UTF_8));
        }
        inputBytes("bgz.vcf.gz", compressed.toByteArray());
        input("again.g.vcf", vcf("A", HEADER, ONE));
        input("two.g.vcf", HEADER + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\tY\n"
                + "chr1\t5\t.\tA\tC,<NON_REF>\t.\t.\t.\tGT\t0/1\t0/0\n");
        input("mnp.g.vcf", vcf("M", HEADER, line("chr1", 5, ".", "AC", "GT,<NON_REF>", ".", ".", ".", "GT", "0/1")));
        input("nocontig.g.vcf", vcf("NC", HEADER.replaceAll("##contig[^\n]*\n", "")));
        input("noindex.g.vcf", vcf("NI", HEADER, ONE));
        input("extra.g.vcf", vcf("EX", HEADER.replace("##source=HaplotypeCaller",
                "##INFO=<ID=EXTRA,Number=1,Type=Integer,Description=\"e\">\n"
                        + "##FORMAT=<ID=DP2,Number=1,Type=Integer,Description=\"e\">\n##source=Other"),
                line("chr1", 5, ".", "A", "C,<NON_REF>", ".", ".", "EXTRA=3", "GT:DP2", "0/1:7")));
        input("map.txt", "zed\t" + at("b.g.vcf") + "\nalpha\t" + at("a.g.vcf") + "\t " + at("a.g.vcf.idx")
                + " \nmid dle\t" + at("c.g.vcf") + "\n");
        input("map_empty.txt", "");
        input("map_fields.txt", "a\tb\tc\td\n");
        input("map_space.txt", " a\t" + at("a.g.vcf") + "\n");
        input("map_index.txt", "a\t" + at("a.g.vcf") + "\t \n");
        input("map_twice.txt", "a\t" + at("a.g.vcf") + "\na\t" + at("b.g.vcf") + "\n");

        for (final String name : List.of("a", "b", "c", "d", "big", "eq", "again", "two", "mnp", "extra", "nopass", "qual", "values")) {
            final String[] index = {"IndexFeatureFile", "-I", at(name + ".g.vcf")};
            new Main().instanceMain(index);
        }
        new Main().instanceMain(new String[] {"IndexFeatureFile", "-I", at("bgz.vcf.gz")});

        final String a = at("a.g.vcf");
        final String b = at("b.g.vcf");
        final String c = at("c.g.vcf");
        final String d = at("d.g.vcf");

        // The workspace.
        ws("three-samples", "-V", a, "-V", b, "-V", c, "-L", "chr1", "-L", "chr2");
        ws("batches", "-V", a, "-V", b, "-V", c, "-V", d, "-L", "chr1", "-L", "chr2:1-3000", "--batch-size", "3");
        ws("one-per-batch", "-V", a, "-V", b, "-L", "chr3", "-L", "chr1:1-10", "--batch-size", "1");
        // One sample is the whole of a batch under one; of several, GATK's importer runs out of columns.
        for (final String size : new String[] {"-1", "-2"}) {
            ws("batch-of" + size + "-one-sample", "-V", a, "-L", "chr1", "--batch-size", size);
            ws("batch-of" + size + "-two-samples", "-V", a, "-V", b, "-L", "chr1", "--batch-size", size);
            ws("batch-of" + size + "-three-samples", "-V", a, "-V", b, "-V", c, "-L", "chr1", "--batch-size", size, "--consolidate");
        }
        ws("across-the-begin", "-V", a, "-V", b, "-V", c, "-V", d, "-L", "chr1:150-1500", "--batch-size", "2");
        ws("single-column", "-V", a, "-V", b, "-V", c, "-V", d, "-L", "chr1:151-151", "-L", "chr1:202-205");
        ws("only-a-spanning-block", "-V", d, "-L", "chr1:2000-2100");
        ws("several-tiles", "-V", at("big.g.vcf"), "-V", a, "-L", "chr1");
        ws("small-segment", "-V", at("big.g.vcf"), "-L", "chr1", "--genomicsdb-segment-size", "4096");
        ws("small-buffer", "-V", a, "-L", "chr1", "--genomicsdb-vcf-buffer-size", "1024");
        ws("sample-map", "--sample-name-map", at("map.txt"), "-L", "chr1:1-2000");
        ws("sample-map-validated", "--sample-name-map", at("map.txt"), "-L", "chr1:1-2000", "--validate-sample-name-map");
        ws("merged-intervals", "-V", a, "-V", b, "-L", "chr1:10-20", "-L", "chr1:100-200", "-L", "chr2:5-6", "--merge-input-intervals");
        ws("padding", "-V", a, "-L", "chr1:100-110", "-ip", "5", "-L", "chr1:300-300");
        ws("excluded", "-V", a, "-L", "chr1", "-XL", "chr1:50-60");
        ws("shared-posix", "-V", a, "-V", b, "-L", "chr1", "--genomicsdb-shared-posixfs-optimizations");
        ws("reader-threads", "-V", a, "-V", b, "-L", "chr1", "--reader-threads", "2");
        ws("reader-threads-two-intervals", "-V", a, "-V", b, "-L", "chr1", "-L", "chr2", "--reader-threads", "2",
                "--max-num-intervals-to-import-in-parallel", "2");
        ws("merged-fields", "-V", a, "-V", at("extra.g.vcf"), "-L", "chr1:1-100");
        ws("escaped-name", "-V", at("eq.g.vcf"), "-L", "chr1");
        ws("no-pass-line", "-V", at("nopass.g.vcf"), "-L", "chr1");
        ws("quals", "-V", at("qual.g.vcf"), "-L", "chr1");
        ws("values", "-V", at("values.g.vcf"), "-L", "chr1");
        ws("compressed", "-V", at("bgz.vcf.gz"), "-L", "chr1", "-L", "chr2");
        run("workspace-there", "-V", b, "--genomicsdb-workspace-path", out("workspace-there"), "-L", "chr1:1-10");
        run("workspace-not-overwritten", "-V", b, "--genomicsdb-workspace-path", out("workspace-there"), "-L", "chr1:1-10");
        run("workspace-overwritten", "-V", b, "--genomicsdb-workspace-path", out("workspace-there"), "-L", "chr1:1-20",
                "--overwrite-existing-genomicsdb-workspace");
        run("workspace-inside-a-workspace", "-V", b, "--genomicsdb-workspace-path", out("workspace-there") + "/inner", "-L", "chr1:1-10");

        // The arguments.
        run("no-input", "--genomicsdb-workspace-path", out("no-input"), "-L", "chr1");
        run("no-intervals", "-V", a, "--genomicsdb-workspace-path", out("no-intervals"));
        run("only-excluded", "-V", a, "--genomicsdb-workspace-path", out("only-excluded"), "-XL", "chr1:50-60");
        run("no-workspace", "-V", a, "-L", "chr1");
        run("two-workspaces", "-V", a, "--genomicsdb-workspace-path", out("two-workspaces"),
                "--genomicsdb-update-workspace-path", out("two-workspaces"), "-L", "chr1");
        run("variant-and-map", "-V", a, "--sample-name-map", at("map.txt"), "--genomicsdb-workspace-path",
                out("variant-and-map"), "-L", "chr1");
        run("overwrite-an-update", "-V", a, "--genomicsdb-update-workspace-path", out("overwrite-an-update"),
                "--overwrite-existing-genomicsdb-workspace", "-L", "chr1");
        run("avoid-nio", "--sample-name-map", at("map.txt"), "--genomicsdb-workspace-path", out("avoid-nio"),
                "-L", "chr1", "--avoid-nio");
        run("avoid-nio-no-header", "--sample-name-map", at("map.txt"), "--genomicsdb-workspace-path",
                out("avoid-nio-no-header"), "-L", "chr1", "--avoid-nio", "--bypass-feature-reader");
        run("bypass-plain-vcf", "-V", a, "--genomicsdb-workspace-path", out("bypass-plain-vcf"), "-L", "chr1",
                "--bypass-feature-reader");
        run("bypass-with-indices", "--sample-name-map", at("map.txt"), "--genomicsdb-workspace-path",
                out("bypass-with-indices"), "-L", "chr1", "--bypass-feature-reader");

        // The inputs.
        run("repeated-sample", "-V", a, "-V", at("again.g.vcf"), "--genomicsdb-workspace-path",
                out("repeated-sample"), "-L", "chr1");
        run("two-samples", "-V", at("two.g.vcf"), "--genomicsdb-workspace-path", out("two-samples"), "-L", "chr1");
        run("no-dictionary", "-V", at("nocontig.g.vcf"), "--genomicsdb-workspace-path", out("no-dictionary"), "-L", "chr1");
        run("unknown-contig", "-V", a, "--genomicsdb-workspace-path", out("unknown-contig"), "-L", "chr77");
        run("no-such-input", "-V", at("none.g.vcf"), "--genomicsdb-workspace-path", out("no-such-input"), "-L", "chr1");
        run("no-index", "-V", at("noindex.g.vcf"), "--genomicsdb-workspace-path", out("no-index"), "-L", "chr1");
        run("an-mnp", "-V", at("mnp.g.vcf"), "--genomicsdb-workspace-path", out("an-mnp"), "-L", "chr1");
        ws("an-mnp-outside", "-V", at("mnp.g.vcf"), "-L", "chr2");
        run("map-missing", "--sample-name-map", at("none.txt"), "--genomicsdb-workspace-path", out("map-missing"), "-L", "chr1");
        run("map-empty", "--sample-name-map", at("map_empty.txt"), "--genomicsdb-workspace-path", out("map-empty"), "-L", "chr1");
        run("map-fields", "--sample-name-map", at("map_fields.txt"), "--genomicsdb-workspace-path", out("map-fields"), "-L", "chr1");
        run("map-space", "--sample-name-map", at("map_space.txt"), "--genomicsdb-workspace-path", out("map-space"), "-L", "chr1");
        run("map-index", "--sample-name-map", at("map_index.txt"), "--genomicsdb-workspace-path", out("map-index"), "-L", "chr1");
        run("map-twice", "--sample-name-map", at("map_twice.txt"), "--genomicsdb-workspace-path", out("map-twice"), "-L", "chr1");

        // The workspace that is already there.
        run("workspace-exists", "-V", a, "--genomicsdb-workspace-path", DIR.toString(), "-L", "chr1");
        run("workspace-is-a-file", "-V", a, "--genomicsdb-workspace-path", at("map.txt"), "-L", "chr1");
        run("workspace-no-parent", "-V", a, "--genomicsdb-workspace-path", out("workspace-no-parent") + "/no/such", "-L", "chr1");

        later();

        // The importer leaves threads behind that instanceMain, unlike main, does not exit past.
        System.out.flush();
        System.exit(0);
    }

    /** Updates, a header beside the inputs, streams of several samples and sample columns as text. */
    static void later() throws Exception {
        final String a = at("a.g.vcf");
        final String b = at("b.g.vcf");
        final String c = at("c.g.vcf");
        final String d = at("d.g.vcf");
        final String[] both = {"-V", a, "-V", b, "-L", "chr1", "-L", "chr2"};
        update("update", both, "-V", c, "-V", d);
        update("update-batches", both, "-V", c, "-V", d, "--batch-size", "1");
        update("update-consolidated", both, "-V", c, "-V", d, "--consolidate");
        update("update-batches-consolidated", new String[] {"-V", a, "-V", b, "-V", at("big.g.vcf"), "-L", "chr1:150-5000",
                "--batch-size", "1"}, "-V", c, "-V", d, "--batch-size", "1", "--consolidate");
        update("update-outside-consolidated", new String[] {"-V", a, "-L", "chr3", "-L", "chr1:1-10"}, "-V", c, "--consolidate");
        update("update-merged-contigs-consolidated", new String[] {"-V", a, "-L", "chr1", "-L", "chr2", "-L", "chr3",
                "--merge-contigs-into-num-partitions", "2"}, "-V", b, "--consolidate");
        ws("consolidated", "-V", a, "-V", b, "-V", c, "-V", d, "-L", "chr1:150-1500", "--batch-size", "1", "--consolidate");
        ws("consolidated-one-batch", "-V", a, "-V", b, "-L", "chr1", "--consolidate");
        update("update-an-mnp", both, "-V", c, "-V", at("mnp.g.vcf"));

        // The workspace's own files, laid out by something else.
        final String[] one = {"-V", a, "-L", "chr1"};
        for (final String file : List.of("vidmap.json", "callset.json")) {
            final String label = "update-relaid-" + file.replace(".json", "");
            first(label, one);
            final Path held = Path.of(out(label)).resolve(file);
            // One line, and a number where the reference writes one as a string.
            final String text = Files.readString(held).replaceAll("\\s*\n\\s*", " ").replaceAll(": \"([0-9]+)\"([,}\\s])", ": $1$2");
            Files.writeString(held, text);
            System.out.printf("place\t%s\t%s\t%s%n", label, file,
                    Base64.getEncoder().encodeToString(text.getBytes(StandardCharsets.UTF_8)));
            run(label, "-V", c, "--genomicsdb-update-workspace-path", out(label));
        }

        first("update-callsets-reversed", both);
        final Path callsets = Path.of(out("update-callsets-reversed")).resolve("callset.json");
        final List<String> entries = java.util.regex.Pattern.compile("\\{\\s*\"sample_name\"[^}]*\\}")
                .matcher(Files.readString(callsets)).results().map(java.util.regex.MatchResult::group).collect(Collectors.toList());
        final String reversed = "{ \"callsets\": [" + entries.get(1) + ", " + entries.get(0) + "] }";
        Files.writeString(callsets, reversed);
        System.out.printf("place\tupdate-callsets-reversed\tcallset.json\t%s%n",
                Base64.getEncoder().encodeToString(reversed.getBytes(StandardCharsets.UTF_8)));
        run("update-callsets-reversed", "-V", c, "--genomicsdb-update-workspace-path", out("update-callsets-reversed"));

        // A header of its own.
        input("header.vcf", HEADER.replace("##source=HaplotypeCaller", "##INFO=<ID=EXTRA,Number=1,Type=Integer,Description=\"e\">\n"
                + "##source=Given") + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tANY\n");
        input("map_plain.txt", "zed\t" + at("b.g.vcf") + "\nalpha\t" + at("a.g.vcf") + "\n");
        final String header = at("header.vcf");
        final String absolute = Path.of(header).toAbsolutePath().toString();
        ws("header-with-a-map", "--sample-name-map", at("map_plain.txt"), "--header", absolute, "-L", "chr1");
        ws("header-relative", "--sample-name-map", at("map_plain.txt"), "--header", header, "-L", "chr1");
        ws("header-with-variant", "-V", a, "--header", absolute, "-L", "chr1");
        ws("header-with-variant-batches", "-V", a, "-V", b, "--header", absolute, "-L", "chr1", "--batch-size", "1");
        update("update-header-with-variant", one, "-V", c, "--header", absolute);

        // Streams of several samples.
        final String columns = HEADER + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\tY\tZ\n";
        input("three.g.vcf", columns
                + "chr1\t5\t.\tA\tC,<NON_REF>\t.\t.\tDP=9\tGT:AD:PGT\t0/1:3,4,0:0|1\t0/0:9,0,0:.\t1/1\n"
                + "chr1\t6\t.\tA\tG,<NON_REF>\t.\t.\t.\tGT\t0/0\t0|1\t./.\n"
                + "chr1\t8\t.\tA\t<NON_REF>\t.\t.\tEND=20\tGT:DP:GQ:MIN_DP:PL\t0/0:10:30:9:0,30,450\t0/0:1:3:1:0,3,45\t0/0:2:6:2:0,6,90\n");
        index("three.g.vcf");
        input("map_three.txt", "Y\t" + at("three.g.vcf") + "\nX\t" + at("three.g.vcf") + "\n");
        input("map_other.txt", "other\t" + at("three.g.vcf") + "\nalpha\t" + a + "\n");
        input("sites.g.vcf", HEADER + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                + "chr1\t5\t.\tA\tC,<NON_REF>\t.\t.\tDP=9\n");
        index("sites.g.vcf");
        input("map_sites.txt", "S\t" + at("sites.g.vcf") + "\n");
        ws("map-three-samples", "--sample-name-map", at("map_three.txt"), "-L", "chr1");
        ws("map-another-name", "--sample-name-map", at("map_other.txt"), "-L", "chr1");
        ws("map-no-sample", "--sample-name-map", at("map_sites.txt"), "-L", "chr1");

        // Sample columns that a parsed genotype does not give back: the stream carries their text.
        column("ad-missing-inside", "GT:AD", "0/1:1,.,0");
        column("pl-missing-inside", "GT:PL", "0/1:0,.,2,.,.,.");
        column("ad-all-missing", "GT:AD", "0/1:.,.,.");
        column("strings-missing", "GT:PGT:PID:FT", "0/1:.:.:.");
        column("list-missing", "GT:XS", "0/1:.");
        column("list-of-missing", "GT:XS", "0/1:.,.");
        column("ft-list", "GT:FT", "0/1:b;a;b");
        column("gt-allele-beyond", "GT", "0/7");
        column("gt-half-missing", "GT", "./1");
        column("gt-haploid", "GT", "1");
        column("gt-haploid-missing", "GT", ".");
        column("gt-triploid", "GT", "0/1/2");
        column("gt-mixed-phase", "GT", "0/1|2");
        column("gt-last", "DP:GT", "3:0/1");
        column("no-gt", "DP:GQ", "3:9");
        column("trailing-dropped", "GT:AD:DP:GQ:PL", "0/1:1,2,0");
        column("strings-dropped", "GT:PGT:AD:XS", "0/1");
        column("empty-value", "GT:AD:DP", "0/1::4");
        column("all-missing", "GT:AD:DP:GQ:PL:SB:XF", "./.:.:.:.:.:.:.");
        column("sb-missing", "GT:SB", "0/1:.,.,.,.");
        column("float-forms", "GT:XF", "0/1:1e-3,.5,-0");
        column("integer-forms", "GT:XI", "0/1:-1,+2,007");
        column("no-format", ".", ".");

        // What the library's VCF reader makes of a text it does not like, which can be the end of the
        // JVM: each in one of its own.
        alone("gt-leading-phase", "GT", "|0/1");
        alone("gt-letters", "GT", "0/x");
        alone("gt-empty", "GT:DP", ":3");
        alone("gt-dropped", "DP:GT", "3");
        alone("int-letters", "GT:XI", "0/1:1,x");
        alone("int-overflow", "GT:XI", "0/1:3000000000,1");
        alone("int-reserved", "GT:XI", "0/1:-2147483648,1");
        alone("float-letters", "GT:XF", "0/1:1,x,2");
        alone("float-names", "GT:XF", "0/1:nan,inf,-Infinity");
        alone("ad-short", "GT:AD", "0/1:1,2");
        alone("ad-long", "GT:AD", "0/1:1,2,3,4");
        alone("sb-short", "GT:SB", "0/1:1,2");
        alone("dp-two", "GT:DP", "0/1:3,4");
        alone("undeclared", "GT:ZZ", "0/1:3");
        alone("more-values", "GT:DP", "0/1:3:4");
        alone("repeated-key", "GT:DP:DP", "0/1:3:4");
        alone("one-dot", "GT:DP:AD", ".");
        alone("empty-list-item", "GT:XI", "0/1:1,,2");
        alone("trailing-comma", "GT:XI", "0/1:1,");
        input("three_missing.g.vcf", columns
                + "chr1\t5\t.\tA\tC,<NON_REF>\t.\t.\tDP=10;MQ_DP=11;RAW_MQandDP=100,8;AS_RAW_MQ=|2.00|0.00;"
                + "AS_SB_TABLE=1,2|3,4|5,0;AS_RAW_MQRankSum=|0.5,7|;AS_QUALapprox=|50|0;TREE_SCORE=1.5\t"
                + "GT:SB:DP:AD:PL:XF:PGT:XI:MIN_DP\t0/1:.:.:.:.:.:.:1:4\t0/1:1,2,3,4:5:1,2,3:0,1,2,3,4,5:1,2,3:0|1:1,2:5\t1\n");
        index("three_missing.g.vcf");
        input("map_missing.txt", "X\t" + at("three_missing.g.vcf") + "\n");
        ownJvm("map-three-missing", "--sample-name-map", at("map_missing.txt"), "-L", "chr1");
        // What a query does not add up is every sample's whole, and what it does is shared out.
        input("three_ranks.g.vcf", columns
                + "chr1\t5\t.\tA\tC,<NON_REF>\t.\t.\tDP=10;BaseQRankSum=1.5;ReadPosRankSum=nan;TREE_SCORE=2.5;NI=7,8;NF=2.5;"
                + "MLEAC=4,0;MLEAF=0.5,0.1;QUALapprox=100;VarDP=11;RAW_GT_COUNT=7,8,9;F2=1.5,2.5\tGT\t0/1\t0/1\t0/1\n");
        index("three_ranks.g.vcf");
        input("map_ranks.txt", "X\t" + at("three_ranks.g.vcf") + "\nY\t" + at("three_ranks.g.vcf") + "\n");
        ownJvm("map-three-ranks", "--sample-name-map", at("map_ranks.txt"), "-L", "chr1");
        // An INFO value is the record's own text to the library, whatever Java would make of it.
        for (final String value : List.of("nan", "-NaN", "+NAN", "inf", "-Infinity", "+INF", "infinity", "1e400",
                "1.5f", "1.5d", "0x1p3", "5.", ".5", "1e39", "1e-50", "-0", "1.5x",
                "1e", "2e+", "-", "+.5", "1e5e5", "x", "")) {
            info("float", "BaseQRankSum=" + value + ";F2=1," + value + ";NF=" + value + ",1," + value, value);
        }
        for (final String value : List.of("+5", "007", "0x10", "1.5", "2147483647", "2147483648", "-2147483648", "-2147483647",
                "-2147483641", "-2147483640", "99999999999999999999", "-", "-7x", "x", "")) {
            info("int", "MQ_DP=" + value + ";RAW_MQandDP=1," + value + ";RAW_GT_COUNT=" + value + ",1,2;NI=3," + value + ",4", value);
        }
        input("one_missing.g.vcf", vcf("S", HEADER, line("chr1", 5, ".", "A", "C,<NON_REF>", ".", ".",
                "AS_RAW_MQ=|2.00|0.00;AS_VarDP=|7|0", "GT", "0/1")));
        index("one_missing.g.vcf");
        ownJvm("one-missing", "-V", at("one_missing.g.vcf"), "-L", "chr1");
        ownJvm("merged-contigs-but-one", "-V", a, "-V", b, "-L", "chr1", "-L", "chr3", "--merge-contigs-into-num-partitions", "1");
        input("three_dropped.g.vcf", columns
                + "chr1\t5\t.\tA\tC,<NON_REF>\t.\t.\t.\tGT:PGT:DP:XI:XF:SB\t0/1\t0/0:0|1:3:1,2:1,2,3:1,2,3,4\t1:1|0\n"
                + "chr1\t6\t.\tA\tC,<NON_REF>\t.\t.\t.\tDP:GT\t3\t4:0/1\t5\n"
                + "chr1\t7\t.\tA\tC,<NON_REF>\t.\t.\t.\tGT:PGT\t0:\t0/1:0|1\t0/1/1:0|1|1\n"
                + "chr1\t8\t.\tA\tC,<NON_REF>\t.\t.\t.\tDP:XI:PGT\t3\t4\t5\n");
        index("three_dropped.g.vcf");
        input("three_dropped_floats.g.vcf", columns
                + "chr1\t8\t.\tA\tC,<NON_REF>\t.\t.\t.\tDP:XI:XF:PGT\t3\t4\t5\n");
        index("three_dropped_floats.g.vcf");
        input("map_dropped_floats.txt", "X\t" + at("three_dropped_floats.g.vcf") + "\n");
        input("map_dropped.txt", "X\t" + at("three_dropped.g.vcf") + "\n");
        input("three_without.g.vcf", columns
                + "chr1\t5\t.\tA\tC,<NON_REF>\t.\t.\t.\tDP:GT\t3\t4\t5\n");
        index("three_without.g.vcf");
        input("map_without.txt", "X\t" + at("three_without.g.vcf") + "\n");
        ownJvm("map-three-gt-dropped", "--sample-name-map", at("map_without.txt"), "-L", "chr1");
        input("three_short.g.vcf", columns
                + "chr1\t5\t.\tA\tC,<NON_REF>\t.\t.\t.\tGT:AD\t0/1:.\t0/0:.\t1/1:.\n");
        index("three_short.g.vcf");
        input("map_short.txt", "X\t" + at("three_short.g.vcf") + "\n");
        ownJvm("map-three-short", "--sample-name-map", at("map_short.txt"), "-L", "chr1");
        ownJvm("map-three-dropped", "--sample-name-map", at("map_dropped.txt"), "-L", "chr1");
        ownJvm("map-three-dropped-floats", "--sample-name-map", at("map_dropped_floats.txt"), "-L", "chr1");
        // Columns out of the names' order: htsjdk parses such genotypes as it reads them, and the
        // stream then has them encoded again.
        input("unsorted.g.vcf", HEADER + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tZ\tX\n"
                + "chr1\t5\t.\tA\tC,<NON_REF>\t.\t.\tDP=9\tGT:XI:AD:PGT:FT\t0/1:+7,08:3,4,0:.:b;a\t0/0:1:9,0,0:0|0:PASS\n"
                + "chr1\t8\t.\tA\t<NON_REF>\t.\t.\tEND=20\tGT:DP:GQ:MIN_DP:PL\t0|0:10:30:9:0,30,450\t0/0:1:3:1:0,3,45\n");
        index("unsorted.g.vcf");
        input("map_unsorted.txt", "X\t" + at("unsorted.g.vcf") + "\nZ\t" + at("unsorted.g.vcf") + "\n");
        ownJvm("map-unsorted", "--sample-name-map", at("map_unsorted.txt"), "-L", "chr1");
        input("info_short.g.vcf", vcf("S", HEADER, line("chr1", 5, ".", "A", "C,<NON_REF>", ".", ".", "MLEAC=1", "GT", "0/1")));
        index("info_short.g.vcf");
        ownJvm("info-short", "-V", at("info_short.g.vcf"), "-L", "chr1");
        // The one summed float, missing, of a single sample: its own bits, and no sum's.
        input("info_raw_mq.g.vcf", vcf("S", HEADER + "##INFO=<ID=RAW_MQ,Number=1,Type=Float,Description=\"x\">\n",
                line("chr1", 5, ".", "A", "C,<NON_REF>", ".", ".", "RAW_MQ=x", "GT", "0/1")));
        index("info_raw_mq.g.vcf");
        ownJvm("info-raw-mq", "-V", at("info_raw_mq.g.vcf"), "-L", "chr1");
    }

    /** One record with those INFO fields, in a JVM of its own. */
    static void info(final String kind, final String fields, final String value) throws Exception {
        final String label = "info-" + kind + "-" + (value.isEmpty() ? "empty" : value);
        input(label + ".g.vcf", vcf("S", HEADER, line("chr1", 5, ".", "A", "C,<NON_REF>", ".", ".", fields, "GT", "0/1")));
        index(label + ".g.vcf");
        ownJvm(label, "-V", at(label + ".g.vcf"), "-L", "chr1");
    }

    /** {@link #column} in a JVM of its own. */
    static void alone(final String label, final String format, final String value) throws Exception {
        final String name = columnFile(label, format, value);
        ownJvm("column-" + label, "-V", at(name), "-L", "chr1");
    }

    /** {@link #ws} in a JVM of its own, or {@code died\t<label>\t<exit status>}. */
    static void ownJvm(final String label, final String... rest) throws Exception {
        final List<String> argv = new ArrayList<>(Arrays.asList(rest));
        argv.add("--genomicsdb-workspace-path");
        argv.add(out(label));
        final List<String> command = new ArrayList<>(List.of(Path.of(System.getProperty("java.home"), "bin", "java").toString(),
                "-cp", System.getProperty("java.class.path"), "GenomicsDBImportDump", label));
        command.addAll(argv);
        final Path rows = Files.createTempFile("rows", ".txt");
        final int status = new ProcessBuilder(command).redirectOutput(rows.toFile())
                .redirectError(ProcessBuilder.Redirect.DISCARD).start().waitFor();
        if (status == 0) {
            System.out.print(Files.readString(rows));
        } else {
            argv.add(0, "GenomicsDBImport");
            System.out.printf("argv\t%s\t%s%n", label, ReferenceQueryDump.escape(masked(String.join("\t", argv))));
            System.out.printf("died\t%s\t%d%n", label, status);
        }
    }

    /** One record with that sample column, imported from a file of its own. */
    static void column(final String label, final String format, final String value) throws Exception {
        ws("column-" + label, "-V", at(columnFile(label, format, value)), "-L", "chr1");
    }

    static String columnFile(final String label, final String format, final String value) throws Exception {
        final String name = "column-" + label + ".g.vcf";
        input(name, vcf("S", HEADER, line("chr1", 5, ".", "A", "C,<NON_REF>", ".", ".", "DP=3", format, value)));
        index(name);
        return name;
    }

    static void index(final String name) {
        new Main().instanceMain(new String[] {"IndexFeatureFile", "-I", at(name)});
    }

    /** The import that makes the workspace of the update `label`. */
    static void first(final String label, final String... rest) throws Exception {
        final List<String> argv = new ArrayList<>(Arrays.asList(rest));
        argv.add("--genomicsdb-workspace-path");
        argv.add(out(label));
        Files.createDirectories(DIR.resolve("out").resolve(label));
        run(label + "-first", argv.toArray(new String[0]));
    }

    static void update(final String label, final String[] made, final String... rest) throws Exception {
        first(label, made);
        final List<String> argv = new ArrayList<>(Arrays.asList(rest));
        argv.add("--genomicsdb-update-workspace-path");
        argv.add(out(label));
        run(label, argv.toArray(new String[0]));
    }

    static String at(final String name) {
        return DIR.resolve(name).toString();
    }

    static String out(final String label) {
        return DIR.resolve("out").resolve(label).resolve("ws").toString();
    }

    static void input(final String name, final String content) throws Exception {
        inputBytes(name, content.getBytes(StandardCharsets.UTF_8));
    }

    static void inputBytes(final String name, final byte[] bytes) throws Exception {
        Files.write(DIR.resolve(name), bytes);
        System.out.printf("input\t%s\t%s%n", name, Base64.getEncoder().encodeToString(bytes));
    }

    /** A run with the workspace argument added, its label naming the directory. */
    static void ws(final String label, final String... rest) throws Exception {
        final List<String> argv = new ArrayList<>(Arrays.asList(rest));
        argv.add("--genomicsdb-workspace-path");
        argv.add(out(label));
        run(label, argv.toArray(new String[0]));
    }

    static void run(final String label, final String... rest) throws Exception {
        final List<String> argv = new ArrayList<>();
        argv.add("GenomicsDBImport");
        argv.addAll(Arrays.asList(rest));
        System.out.printf("argv\t%s\t%s%n", label, ReferenceQueryDump.escape(masked(String.join("\t", argv))));
        final Path outDir = DIR.resolve("out").resolve(label);
        Files.createDirectories(outDir);
        final ByteArrayOutputStream outBytes = new ByteArrayOutputStream();
        final PrintStream realOut = System.out;
        String failure = null;
        Object returned = null;
        try {
            System.setOut(new PrintStream(outBytes, true, StandardCharsets.UTF_8));
            try {
                returned = new Main().instanceMain(argv.toArray(new String[0]));
            } catch (final Exception e) {
                Throwable cause = e;
                while (cause.getCause() != null && cause.getCause() != cause) {
                    cause = cause.getCause();
                }
                failure = e.getClass().getName() + ":" + String.valueOf(cause.getMessage());
            }
        } finally {
            System.out.flush();
            System.setOut(realOut);
        }
        System.out.printf("stdout\t%s\t%s%n", label,
                ReferenceQueryDump.escape(masked(outBytes.toString(StandardCharsets.UTF_8))));
        if (failure != null) {
            System.out.printf("error\t%s\t%s%n", label, ReferenceQueryDump.escape(masked(failure)));
            return;
        }
        System.out.printf("returned\t%s\t%s%n", label, ReferenceQueryDump.escape(String.valueOf(returned)));
        final Path workspace = outDir.resolve("ws");
        if (!Files.isDirectory(workspace)) {
            return;
        }
        final List<Path> produced;
        try (Stream<Path> walk = Files.walk(workspace)) {
            produced = walk.filter(path -> !path.equals(workspace)).sorted().collect(Collectors.toList());
        }
        final List<String> rows = new ArrayList<>();
        for (final Path path : produced) {
            final String name = stableName(workspace, path);
            if (Files.isDirectory(path)) {
                rows.add(String.format("dir\t%s\t%s", label, name));
            } else {
                rows.add(String.format("file\t%s\t%s\t%s", label, name,
                        Base64.getEncoder().encodeToString(stableBytes(path))));
            }
        }
        rows.sort(Comparator.naturalOrder());
        rows.forEach(System.out::println);
    }

    /** The path relative to the workspace with each run's own names numbered. */
    static String stableName(final Path workspace, final Path path) throws Exception {
        final List<String> parts = new ArrayList<>();
        Path walked = workspace;
        for (final Path part : workspace.relativize(path)) {
            walked = walked.resolve(part);
            final String name = part.toString();
            if (name.startsWith("__") && Files.isDirectory(walked)) {
                parts.add("fragment-" + indexAmong(walked, fragments(walked.getParent())));
            } else if (name.startsWith("genomicsdb_meta_") && !name.equals("genomicsdb_meta_dir")
                    && !name.equals("genomicsdb_meta_column_bounds.json")) {
                parts.add("genomicsdb_meta_" + indexAmong(walked, metas(walked.getParent())) + ".json");
            } else {
                parts.add(name);
            }
        }
        return String.join("/", parts);
    }

    static int indexAmong(final Path one, final List<Path> all) {
        return all.indexOf(one);
    }

    static List<Path> fragments(final Path array) throws Exception {
        try (Stream<Path> list = Files.list(array)) {
            return list.filter(path -> Files.isDirectory(path) && path.getFileName().toString().startsWith("__"))
                    .sorted(Comparator.comparingLong(path -> {
                        final String name = path.getFileName().toString();
                        return Long.parseLong(name.substring(name.lastIndexOf('_') + 1));
                    }))
                    .collect(Collectors.toList());
        }
    }

    static List<Path> metas(final Path directory) throws Exception {
        try (Stream<Path> list = Files.list(directory)) {
            return list.filter(path -> path.getFileName().toString().startsWith("genomicsdb_meta_"))
                    .sorted(Comparator.comparing(path -> {
                        try {
                            return new String(Files.readAllBytes(path), StandardCharsets.UTF_8);
                        } catch (final Exception e) {
                            throw new IllegalStateException(e);
                        }
                    }))
                    .collect(Collectors.toList());
        }
    }

    static byte[] stableBytes(final Path path) throws Exception {
        final byte[] raw = Files.readAllBytes(path);
        final String name = path.getFileName().toString();
        if (name.equals("vcfheader.vcf")) {
            return masked(new String(raw, StandardCharsets.UTF_8).replaceAll("Date=\"[^\"]*\"", "Date=\"<masked>\""))
                    .getBytes(StandardCharsets.UTF_8);
        }
        if (name.equals("__array_schema.tdb")) {
            final int length = ByteBuffer.wrap(raw, 8, 4).order(ByteOrder.LITTLE_ENDIAN).getInt();
            final String array = new String(raw, 12, length, StandardCharsets.UTF_8);
            final byte[] base = array.substring(array.lastIndexOf('/') + 1).getBytes(StandardCharsets.UTF_8);
            final ByteArrayOutputStream out = new ByteArrayOutputStream();
            out.write(raw, 0, 8);
            out.write(base);
            out.write(raw, 12 + length, raw.length - 12 - length);
            return out.toByteArray();
        }
        return raw;
    }

    static String masked(final String text) {
        return text.replace(Path.of("").toAbsolutePath() + "/", "<cwd>/");
    }
}
