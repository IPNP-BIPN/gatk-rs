/*
 * PathSeqBuildKmers's output, taken from the reference.
 *
 * A host reference turned into the k-mer set PathSeq subtracts against. The output is a Kryo
 * serialisation, so what is printed here is the set read back: every k-mer as the long it is stored
 * as, in order, with the bases that long spells.
 *
 * Eleven behaviours this is built to catch.
 *
 *   - A K-MER IS TWO BITS PER BASE, A=0 C=1 G=2 T=3, the first base in the HIGH bits, and the long
 *     is the whole of it;
 *   - THE SET IS CANONICAL: a k-mer whose middle base is G or T is replaced by its reverse
 *     complement, which is why the size must be odd, and an even size is refused by canonical()
 *     itself rather than by the argument parser;
 *   - MASKING IS AN AND WITH A LONG BUILT FROM THE MASKED POSITIONS, and the positions are counted
 *     from the START of the k-mer, so masking position 0 clears the first base's bits;
 *   - MASKING HAPPENS AFTER CANONICALISATION, so which bases a mask clears depends on which strand
 *     won;
 *   - A MASK INDEX OUTSIDE THE K-MER IS REFUSED with the index it was given;
 *   - ANY BASE THAT IS NOT ACGT RESTARTS THE COUNT, the valid-base counter being set to -1 and
 *     then incremented, so a k-mer is emitted only after k good bases in a row and an N costs a
 *     whole window;
 *   - LOWER CASE COUNTS, a and A being the same base;
 *   - --kmer-spacing IS APPLIED BY REWINDING THE VALID-BASE COUNTER to kSize - spacing, so a
 *     spacing of one is every position and a spacing of k is non-overlapping windows;
 *   - THE SET HOLDS EACH DISTINCT LONG ONCE, however many places it came from;
 *   - A K LONGER THAN EVERY CONTIG PRODUCES NOTHING AND IS THEN REFUSED BY THE SET ITSELF, so no
 *     empty set is ever written;
 *   - AND A BLOOM FILTER ANSWERS THE SAME QUESTIONS with a theoretical false positive probability
 *     the tool computes and reports.
 *
 * Output:
 *
 *     fixture\t<name>=<the whole file, escaped>
 *     count\t<label>=<number of distinct k-mers>
 *     kmer\t<label>\t<long>\t<bases>
 *     bloom\t<label>\t<key>=<value>
 *     error\t<label>\t<exception class>:<message>
 *
 * Then what stands beside the FASTA and in it: which reader htsjdk picks (a `.fai`, and a `.gzi`
 * where the file is BGZF), what each makes of an index, a dictionary or a file that is damaged or
 * another's, each run with its files:
 *
 *     file\t<label>\t<name>=<base64>
 *     set\t<label>=<base64 of the file written>
 *     refused\t<label>=<exception class>:<message>
 *
 * Then one block of BGZF, of each kind of deflate block, with one bit of its data turned or its data
 * cut short, read under an index (igzip) and without one (the JDK's zlib). `n` is the bit, or the
 * bytes left; the digest is SHA-256's first eight bytes, of the set written:
 *
 *     block\t<name>=<base64 of the file>
 *     bit|cut\t<name>\t<indexed|alone>\t<n>=<digest, or exception class:message>
 *
 * Last, blocks written bit by bit, whole as they are: `made\t<name>\t<indexed|alone>\t0=` the same.
 *
 * Usage: PathSeqBuildKmersDump
 */

import org.broadinstitute.hellbender.tools.spark.pathseq.PSKmerBloomFilter;
import org.broadinstitute.hellbender.tools.spark.pathseq.PSKmerCollection;
import org.broadinstitute.hellbender.tools.spark.pathseq.PSKmerSet;
import org.broadinstitute.hellbender.tools.spark.pathseq.PSKmerUtils;
import org.broadinstitute.hellbender.tools.spark.pathseq.PathSeqBuildKmers;
import org.broadinstitute.hellbender.tools.spark.utils.LongIterator;
import org.broadinstitute.hellbender.tools.spark.sv.utils.SVKmerShort;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

public class PathSeqBuildKmersDump {

    /**
     * Two contigs: one plain, one carrying an N and a lower-case run, both short enough that every
     * k-mer can be printed.
     */
    static final String CONTIG_ONE = "ACGTTGCAAGGCTTACCATGG";
    static final String CONTIG_TWO = "ACGTNACGTacgtTTTTT";

    public static void main(final String[] args) throws Exception {
        final Path dir = Path.of("pathseq-kmers-dump").toAbsolutePath();
        PrintReadsDump.emptyDirectory(dir);
        Files.createDirectories(dir);

        System.out.println("# PathSeqBuildKmersDump: a host reference turned into a k-mer set");

        final Path fasta = writeReference(dir);

        run(dir, "k5", fasta, 5, "", 1, 0);
        run(dir, "k5-mask-middle", fasta, 5, "2", 1, 0);
        run(dir, "k5-mask-first-and-last", fasta, 5, "0,4", 1, 0);
        run(dir, "k5-spacing-three", fasta, 5, "", 3, 0);
        run(dir, "k5-spacing-five", fasta, 5, "", 5, 0);
        run(dir, "k7", fasta, 7, "", 1, 0);
        run(dir, "k5-bloom", fasta, 5, "", 1, 0.01);
        // An even k, which canonical() refuses.
        run(dir, "even-k", fasta, 4, "", 1, 0);
        // A mask index the k-mer does not have.
        run(dir, "mask-out-of-range", fasta, 5, "9", 1, 0);
        // A k longer than either contig, which produces nothing at all.
        run(dir, "k-longer-than-reference", fasta, 31, "", 1, 0);
        files(dir);
        damagedBlocks(dir);
        madeBlocks(dir);
    }

    // ------------------------------------------------ what stands beside the FASTA, and in it

    static final String ONE = "ACGTTGCAAGGCTTACCGATNNacgatcgrykTTGACCATGCAGT";
    static final String TWO = "GGATCCATTGCAACGTACGGTTAACCGGATATCCGCGTAATGC";
    static final String TEXT = record("one", ONE, 10, "\n") + record("two", TWO, 10, "\n");

    static String record(final String name, final String bases, final int width, final String end) {
        final StringBuilder text = new StringBuilder(">" + name + end);
        for (int at = 0; at < bases.length(); at += width) {
            text.append(bases, at, Math.min(bases.length(), at + width)).append(end);
        }
        return text.toString();
    }

    static byte[] ascii(final String text) {
        return text.getBytes(StandardCharsets.ISO_8859_1);
    }

    /** Blocks of `size` bytes, so that a short text has several. */
    static byte[] bgzf(final String text, final int size) throws Exception {
        final java.io.ByteArrayOutputStream bytes = new java.io.ByteArrayOutputStream();
        try (htsjdk.samtools.util.BlockCompressedOutputStream out =
                new htsjdk.samtools.util.BlockCompressedOutputStream(bytes, (Path) null)) {
            for (int at = 0; at < text.length(); at += size) {
                out.write(ascii(text.substring(at, Math.min(text.length(), at + size))));
                out.flush();
            }
        }
        return bytes.toByteArray();
    }

    static byte[] gzip(final String text) throws Exception {
        final java.io.ByteArrayOutputStream bytes = new java.io.ByteArrayOutputStream();
        try (java.util.zip.GZIPOutputStream out = new java.util.zip.GZIPOutputStream(bytes)) {
            out.write(ascii(text));
        }
        return bytes.toByteArray();
    }

    static byte[] joined(final byte[] first, final byte[] second) {
        final byte[] both = Arrays.copyOf(first, first.length + second.length);
        System.arraycopy(second, 0, both, first.length, second.length);
        return both;
    }

    /** The `.gzi` of these blocks: a count, then the two offsets of each. */
    static byte[] gzi(final long count, final long... offsets) {
        final java.nio.ByteBuffer buffer = java.nio.ByteBuffer.allocate(8 + 8 * offsets.length)
                .order(java.nio.ByteOrder.LITTLE_ENDIAN).putLong(count);
        for (final long offset : offsets) {
            buffer.putLong(offset);
        }
        return buffer.array();
    }

    /** The offsets htsjdk finds in a BGZF file, for the cases that alter them. */
    static long[] blocks(final Path dir, final byte[] bgzf) throws Exception {
        final Path file = dir.resolve("blocks.gz");
        Files.write(file, bgzf);
        final java.io.ByteArrayOutputStream out = new java.io.ByteArrayOutputStream();
        htsjdk.samtools.util.GZIIndex.buildIndex(file).writeIndex(out);
        final java.nio.ByteBuffer buffer = java.nio.ByteBuffer.wrap(out.toByteArray())
                .order(java.nio.ByteOrder.LITTLE_ENDIAN);
        final long[] offsets = new long[2 * (int) buffer.getLong()];
        for (int i = 0; i < offsets.length; i++) {
            offsets[i] = buffer.getLong();
        }
        return offsets;
    }

    static long[] with(final long[] offsets, final int at, final long value) {
        final long[] copy = offsets.clone();
        copy[at] = value;
        return copy;
    }

    static String dict(final Object... contigs) {
        final StringBuilder text = new StringBuilder("@HD\tVN:1.6\n");
        for (int i = 0; i < contigs.length; i += 2) {
            text.append("@SQ\tSN:").append(contigs[i]).append("\tLN:").append(contigs[i + 1]).append("\n");
        }
        return text.toString();
    }

    static void files(final Path dir) throws Exception {
        final int one = ONE.length();
        final int two = TWO.length();
        final String fai = "one\t" + one + "\t5\t10\t11\ntwo\t" + two + "\t" + (one + 15) + "\t10\t11\n";
        final String dict = dict("one", one, "two", two);
        final byte[] packed = bgzf(TEXT, 13);
        final long[] at = blocks(dir, packed);
        final long n = at.length / 2;
        final byte[] index = gzi(n, at);
        final String gz = "host.fasta.gz";

        file(dir, "plain-alone", "host.fasta", TEXT);
        file(dir, "plain-fai", "host.fasta", TEXT, "host.fasta.fai", fai, "host.dict", dict);
        file(dir, "bgzf-indexed", gz, packed, gz + ".fai", fai, gz + ".gzi", index, "host.dict", dict);
        file(dir, "bgzf-no-dict", gz, packed, gz + ".fai", fai, gz + ".gzi", index);
        file(dir, "bgzf-no-gzi", gz, packed, gz + ".fai", fai, "host.dict", dict);
        file(dir, "bgzf-no-fai", gz, packed, gz + ".gzi", index, "host.dict", dict);
        file(dir, "bgzf-alone", gz, packed);
        file(dir, "bgzf-one-block", gz, bgzf(TEXT, 1000), gz + ".fai", fai, gz + ".gzi", gzi(0));
        file(dir, "bgzf-named-plain", "host.fasta", packed);
        file(dir, "bgzf-named-plain-fai", "host.fasta", packed, "host.fasta.fai", fai);
        file(dir, "gzip-alone", gz, gzip(TEXT));
        file(dir, "gzip-fai", gz, gzip(TEXT), gz + ".fai", fai);
        file(dir, "gzip-fai-short", gz, gzip(TEXT), gz + ".fai", "one\t400\t5\t10\t11\n");
        file(dir, "gzip-gzi", gz, gzip(TEXT), gz + ".fai", fai, gz + ".gzi", index);
        file(dir, "gzip-two-members", gz, joined(gzip(TEXT.substring(0, 30)), gzip(TEXT.substring(30))));
        file(dir, "gzip-then-junk", gz, joined(gzip(TEXT), ascii("not a member, and long enough")));
        file(dir, "gzip-cut", gz, Arrays.copyOf(gzip(TEXT), 60));
        file(dir, "gzip-not", gz, TEXT);
        file(dir, "gzip-empty", gz, "");

        // A .gzi that is damaged, or another file's.
        final Object[][] indexes = {
            {"empty", ascii("")}, {"four-bytes", new byte[4]}, {"short", gzi(n, Arrays.copyOf(at, 3))},
            {"none", gzi(0)}, {"negative-count", gzi(-1, at)}, {"wide-count", gzi(1L << 33, at)},
            {"first-only", gzi(1, at)}, {"more-than-said", gzi(n - 1, at)},
            {"with-first-block", gzi(n + 1, joinedLongs(new long[] {0, 0}, at))},
            {"out-of-order", gzi(2, at[2], at[3], at[0], at[1])}, {"twice", gzi(2, at[0], at[1], at[0], at[1])},
            {"negative-offset", gzi(n, with(at, 0, -5))}, {"negative-uncompressed", gzi(n, with(at, 1, -5))},
            {"uncompressed-early", gzi(n, with(at, 3, at[3] - 2))},
            {"uncompressed-late", gzi(n, with(at, 3, at[3] + 2))},
            {"uncompressed-far", gzi(1, at[0], 1L << 40)},
            {"compressed-mid-block", gzi(n, with(at, 2, at[2] + 3))},
            {"compressed-next", gzi(1, at[2], at[1])},
            {"compressed-past-end", gzi(1, 100000, at[1])},
            {"compressed-huge", gzi(1, 1L << 50, at[1])},
            {"other-file", gzi(2, 70, 40, 140, 80)},
            // Each offset just inside and just outside what is taken.
            {"compressed-same", gzi(2, at[0], at[1], at[0], at[3])},
            {"uncompressed-same", gzi(2, at[0], at[1], at[2], at[1])},
            {"compressed-zero", gzi(1, 0, at[1])}, {"uncompressed-zero", gzi(1, at[0], 0)},
            {"compressed-widest", gzi(1, (1L << 48) - 1, at[1])}, {"compressed-too-wide", gzi(1, 1L << 48, at[1])},
        };
        for (final Object[] index2 : indexes) {
            file(dir, "gzi-" + index2[0], gz, packed, gz + ".fai", fai, gz + ".gzi", index2[1]);
        }
        file(dir, "gzi-wide-block", gz, bgzf(TEXT, 13), gz + ".fai", "one\t44\t70005\t10\t11\n", gz + ".gzi",
                gzi(0));
        for (final long place : new long[] {65535, 65536, Integer.MAX_VALUE, Integer.MAX_VALUE + 1L}) {
            file(dir, "gzi-place-" + place, gz, packed, gz + ".fai", "one\t44\t" + place + "\t10\t11\n",
                    gz + ".gzi", gzi(0));
        }
        // A BGZF file that is damaged under a sound index.
        file(dir, "bgzf-cut", gz, Arrays.copyOf(packed, (int) at[4] + 9), gz + ".fai", fai, gz + ".gzi", index);
        file(dir, "bgzf-cut-at-block", gz, Arrays.copyOf(packed, (int) at[4]), gz + ".fai", fai, gz + ".gzi", index);
        for (final int offset : new int[] {0, 16, 20, 28}) {
            final byte[] damaged = packed.clone();
            damaged[(int) at[4] + offset] ^= 0x55;
            file(dir, "bgzf-damaged-" + offset, gz, damaged, gz + ".fai", fai, gz + ".gzi", index);
        }
        // The size is taken as an int, and an array of the last two is more than the JVM makes.
        for (final long size : new long[] {2147483646L, 2147483647L, 2147483648L, 4294967295L, 4294967296L,
                4294967298L, 4294967301L, 4294967311L, 6442450943L, Long.MAX_VALUE}) {
            file(dir, "fai-size-" + size, "host.fasta", ascii(TEXT), "host.fasta.fai", "one\t" + size + "\t5\t10\t11\n");
        }
        // The damaged block is read only for where the contig begins in the first, or begins itself.
        for (final int size : new int[] {68, 5}) {
            final byte[] small = bgzf(TEXT, size);
            final long[] places = blocks(dir, small);
            small[(int) places[0] + 20] ^= 0x55;
            file(dir, "bgzf-damaged-second-of-" + size, gz, small, gz + ".fai", fai, gz + ".gzi",
                    gzi(places.length / 2, places));
        }

        // The .fai.
        final String[][] fais = {
            {"empty", ""}, {"blank-line", fai.replace("two", "\ntwo")}, {"blank-end", fai + "\n\n"},
            {"crlf", fai.replace("\n", "\r\n")}, {"no-end", fai.trim()}, {"short-line", "one\t44\t5\t10\n"},
            {"letters", "one\tx\t5\t10\t11\n"}, {"more-columns", fai.replace("\t11\n", "\t11\t7\n")},
            {"described", fai.replace("one", "one two three")}, {"spaces", fai.replace('\t', ' ')},
            {"twice", fai + "one\t3\t5\t10\t11\n"}, {"one-of-two", fai.substring(fai.indexOf("two"))},
            {"reversed", fai.substring(fai.indexOf("two")) + fai.substring(0, fai.indexOf("two"))},
            {"renamed", fai.replace("two", "deux")}, {"wide-size", "one\t99999999999999999999\t5\t10\t11\n"},
            {"wide-line", "one\t44\t5\t4294967296\t11\n"}, {"zero-line", "one\t44\t5\t0\t0\n"},
            {"zero-size", "one\t0\t5\t10\t11\n"}, {"zero-both", "one\t0\t5\t0\t0\n"},
            {"shifted", "one\t44\t8\t10\t11\n"}, {"past-end", "one\t300\t5\t10\t11\n"},
            {"starts-past-end", "one\t44\t5000\t10\t11\n"}, {"shorter", "one\t20\t5\t10\t11\n"},
            {"other-width", "one\t44\t5\t12\t13\n"}, {"no-terminator", "one\t44\t5\t10\t10\n"},
            {"wide-terminator", "one\t44\t5\t8\t11\n"},
            {"no-bytes", "one\t44\t5\t10\t0\n"}, {"no-bytes-no-size", "one\t0\t5\t10\t0\n"},
            {"no-bases", "one\t44\t5\t0\t11\n"}, {"one-base", "one\t1\t5\t10\t11\n"},
            // Lines of more bases than bytes, which move the reader's buffer back: to its start, and before it.
            {"back-to-start", "one\t14\t5\t10\t3\n"}, {"back-past-start", "one\t7\t5\t10\t3\n"},
            {"back-limit", "one\t5\t5\t10\t3\n"},
        };
        for (final String[] other : fais) {
            file(dir, "fai-" + other[0], "host.fasta", TEXT, "host.fasta.fai", other[1]);
            file(dir, "fai-bgzf-" + other[0], gz, packed, gz + ".fai", other[1], gz + ".gzi", index);
        }

        // The dictionary, with an index and without.
        final String[][] dictionaries = {
            {"one-of-two", dict("one", one)}, {"three", dict("one", one, "two", two, "three", 9)},
            {"renamed", dict("one", one, "deux", two)}, {"shorter", dict("one", one - 6, "two", two)},
            {"longer", dict("one", one + 6, "two", two)}, {"last-shorter", dict("one", one, "two", two - 6)},
            {"at-line-end", dict("one", 40, "two", two)}, {"no-contig", dict()}, {"empty", ""},
        };
        for (final String[] other : dictionaries) {
            file(dir, "dict-" + other[0], "host.fasta", TEXT, "host.dict", other[1]);
            file(dir, "dict-fai-" + other[0], "host.fasta", TEXT, "host.fasta.fai", fai, "host.dict", other[1]);
        }
        file(dir, "dict-named-whole", "host.fasta", TEXT, "host.fasta.dict", dict("one", one));
        file(dir, "dict-both-names", "host.fasta", TEXT, "host.fasta.dict", dict("one", one), "host.dict", dict);

        // The text, read from its start.
        final String[][] texts = {
            {"crlf", TEXT.replace("\n", "\r\n")}, {"cr", TEXT.replace('\n', '\r')}, {"empty", ""},
            {"blank-lines", TEXT.replace("\n", "\n\n")}, {"no-end", TEXT.trim()},
            {"trailing-spaces", TEXT.replace("\n", " \t\n")}, {"inner-space", ">one\nACGT ACGTTGA\nCCA\n"},
            {"described", TEXT.replace("one", "one of two").replace(">two", "> two\tx")},
            {"no-name", ">\nACGTTGCA\n"}, {"blank-name", "> \nACGTTGCA\n"},
            {"no-header", "ACGTTGCA\n>one\nACGTACC\n"}, {"comment", ";c\n" + TEXT},
            {"high-byte", "\u00e9\n" + TEXT}, {"long-name", ">" + "n".repeat(4096) + "\nACGTTGCA\n"},
            {"longer-name", ">" + "n".repeat(4097) + "\nACGTTGCA\n"},
            {"twice", TEXT + record("one", "TTTTTCCCCCAAAAAGATTACA", 10, "\n")},
            {"empty-sequence", ">none\n" + TEXT}, {"empty-last", TEXT + ">none\n"},
            {"spaces-only", ">none\n  \n" + TEXT}, {"split-kmer", ">a\nACGT\n>b\nTGCA\n>c\nACGTTGC\n"},
        };
        for (final String[] other : texts) {
            file(dir, "text-" + other[0], "host.fasta", other[1]);
        }
        file(dir, "crlf-fai", "host.fasta", TEXT.replace("\n", "\r\n"), "host.fasta.fai",
                "one\t" + one + "\t6\t10\t12\n");

        for (final String name : new String[] {"host.fa", "host.txt", "host.fna", "host.fas", "host.fasta.bgz",
                "host.FASTA", "host.fast", "host"}) {
            file(dir, "name-" + name, name, TEXT);
        }

        // Where the reader's buffer of 131072 bytes ends: in a line, at its end, in its terminator, or a few
        // bases before the sequence's. Only the bases around that place are not A, so every k-mer counts.
        final Object[][] edges = {
            {"in-line", 60, "\n", 200}, {"last-bases", 60, "\n", 5}, {"at-terminator", 2, "\n", 200},
            {"in-terminator", 1, "\r\n", 200}, {"after-line", 62, "\r\n", 200},
        };
        for (final Object[] edge : edges) {
            final int width = (int) edge[1];
            final int bytes = width + ((String) edge[2]).length();
            final int before = 131072 / bytes * width + Math.min(131072 % bytes, width);
            final String bases = "A".repeat(before - 22) + ONE + "A".repeat(200);
            final String text = record("w", bases.substring(0, before + (int) edge[3]), width, (String) edge[2]);
            final String line = "w\t" + (before + (int) edge[3]) + "\t" + (2 + ((String) edge[2]).length()) + "\t"
                    + width + "\t" + bytes + "\n";
            file(dir, "edge-" + edge[0], "host.fasta", text, "host.fasta.fai", line);
        }

        // Longer than the reader's buffer of 131072 bytes, a k-mer in five thousand.
        final StringBuilder wide = new StringBuilder();
        for (int i = 0; i < 300000; i++) {
            wide.append("ACGT".charAt((i * 7 + i / 5 + i % 997 % 13) % 4));
        }
        for (final int width : new int[] {60, 97, 300000}) {
            for (final String end : new String[] {"\n", "\r\n"}) {
                final String text = record("w", wide.toString(), width, end);
                final String line = "w\t300000\t" + (2 + end.length()) + "\t" + width + "\t"
                        + (width + end.length()) + "\n";
                final String label = "wide-" + width + (end.length() == 1 ? "" : "-crlf");
                file(dir, label, "host.fasta", text, "host.fasta.fai", line);
                final byte[] blocks = bgzf(text, 50000);
                final long[] offsets = blocks(dir, blocks);
                file(dir, label + "-bgzf", gz, blocks, gz + ".fai", line, gz + ".gzi",
                        gzi(offsets.length / 2, offsets));
            }
        }
    }

    static void damagedBlocks(final Path dir) throws Exception {
        final java.util.Random random = new java.util.Random(20261225L);
        final StringBuilder repeats = new StringBuilder();
        while (repeats.length() < 3000) {
            final int from = repeats.length() < 40 ? 0 : random.nextInt(repeats.length() - 30);
            if (repeats.length() < 40 || random.nextInt(3) == 0) {
                for (int i = 0; i < 12; i++) {
                    repeats.append("ACGTacgtNRYK".charAt(random.nextInt(12)));
                }
            } else {
                repeats.append(repeats.substring(from, Math.min(repeats.length(), from + 3 + random.nextInt(140))));
            }
        }
        final String mixed = repeats.toString();
        final int fast = java.util.zip.Deflater.DEFAULT_STRATEGY, codes = java.util.zip.Deflater.HUFFMAN_ONLY;
        damagedBlock(dir, "stored", mixed.substring(0, 60), 0, fast, 1);
        damagedBlock(dir, "fixed", mixed.substring(0, 20) + mixed.substring(0, 20), 9, fast, 1);
        damagedBlock(dir, "dynamic", mixed, 9, fast, 1);
        damagedBlock(dir, "codes-only", mixed.substring(0, 400), 9, codes, 1);
        damagedBlock(dir, "one-base", "A".repeat(1500), 9, fast, 1);
        damagedBlock(dir, "three-blocks", mixed.substring(0, 900), 9, fast, 3);
    }

    /** `bases`, on one line, as the only block of a BGZF file, its deflate blocks `parts` and an empty one. */
    static void damagedBlock(final Path dir, final String name, final String bases, final int level,
                             final int strategy, final int parts) throws Exception {
        final byte[] text = ascii(">c\n" + bases + "\n");
        final java.util.zip.Deflater deflater = new java.util.zip.Deflater(level, true);
        deflater.setStrategy(strategy);
        final byte[] room = new byte[65536];
        int size = 0;
        for (int part = 0; part < parts; part++) {
            final int from = text.length * part / parts;
            deflater.setInput(text, from, text.length * (part + 1) / parts - from);
            if (part + 1 < parts) {
                size += deflater.deflate(room, size, room.length - size, java.util.zip.Deflater.SYNC_FLUSH);
            }
        }
        deflater.finish();
        size += deflater.deflate(room, size, room.length - size);
        final byte[] data = Arrays.copyOf(room, size);
        System.out.printf("block\t%s=%s%n", name, java.util.Base64.getEncoder().encodeToString(block(data, text)));
        final Path here = dir.resolve("blocks").resolve(name);
        for (final String how : new String[] {"indexed", "alone"}) {
            Files.createDirectories(here.resolve(how));
            for (int bit = 0; bit < 8 * size; bit += bit < 600 ? 1 : 1 + size / 40) {
                final byte[] damaged = data.clone();
                damaged[bit / 8] ^= 1 << bit % 8;
                damaged(here.resolve(how), "bit\t" + name + "\t" + how + "\t" + bit, block(damaged, text), bases.length());
            }
            for (int left = 0; left < size; left += 1 + size / 40) {
                damaged(here.resolve(how), "cut\t" + name + "\t" + how + "\t" + left,
                        block(Arrays.copyOf(data, left), text), bases.length());
            }
        }
    }

    /** Deflate data written a bit at a time. */
    static final class Bits {
        private final java.util.BitSet bits = new java.util.BitSet();
        private int size;

        /** A number, its lowest bit first. */
        Bits number(final int value, final int count) {
            for (int i = 0; i < count; i++) {
                bits.set(size++, (value >> i & 1) == 1);
            }
            return this;
        }

        /** A code, its highest bit first. */
        Bits code(final int value, final int count) {
            for (int i = count - 1; i >= 0; i--) {
                bits.set(size++, (value >> i & 1) == 1);
            }
            return this;
        }

        /** A symbol of the fixed code of literals and lengths. */
        Bits fixed(final int symbol) {
            return symbol < 144 ? code(0x30 + symbol, 8) : symbol < 280 ? code(symbol - 256, 7) : code(symbol - 88, 8);
        }

        byte[] bytes() {
            return Arrays.copyOf(bits.toByteArray(), (size + 7) / 8);
        }
    }

    /**
     * A block whose header counts `literals` and `distances` codes, and whose first symbol is a match
     * before anything was written. The header repeats a length with 16 where `repeat` says so.
     */
    static byte[] dynamic(final int literals, final int distances, final boolean repeat) {
        final int[] lengths = new int[literals + distances];
        final int[] used = {'\n', '>', 'A', 'C', 'G', 'K', 'N', 'R', 'T', 'Y', 'a', 'c', 'g', 't', 256, 257};
        for (final int symbol : used) {
            lengths[symbol] = 4;
        }
        lengths[literals] = 1;
        lengths[literals + 1] = 1;
        final Bits bits = new Bits().number(1, 1).number(2, 2)
                .number(literals - 257, 5).number(distances - 1, 5).number(15, 4);
        // The lengths 0 to 13 have codes of four bits, 14 to 17 of five.
        for (final int length : new int[] {16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15}) {
            bits.number(length < 14 ? 4 : length < 18 ? 5 : 0, 3);
        }
        for (int at = 0; at < lengths.length; at++) {
            int same = 0;
            while (repeat && at > 0 && same < 6 && at + same < lengths.length && lengths[at + same] == lengths[at - 1]) {
                same++;
            }
            if (same < 3) {
                bits.code(lengths[at], 4);
            } else {
                bits.code(30, 5).number(same - 3, 2);
                at += same - 1;
            }
        }
        return bits.code(15, 4).code(0, 1).code(0, 4).bytes();
    }

    /** A block that writes 65536 bytes and `more`, then ends in a refusal, in itself or in `another` block. */
    static byte[] window(final int more, final boolean another) {
        final Bits bits = new Bits().number(another ? 0 : 1, 1).number(1, 2).fixed('>').fixed('c').fixed('\n').fixed('A');
        int left = 65531 + more;
        for (; left >= 258; left -= 258) {
            bits.fixed(285).code(0, 5);
        }
        for (; left > 0; left--) {
            bits.fixed('A');
        }
        bits.fixed('\n');
        // The third type of block is none, and neither is the length 286.
        return (another ? bits.fixed(256).number(7, 3) : bits.fixed(286)).bytes();
    }

    static void madeBlocks(final Path dir) throws Exception {
        final String text = "ACGTACGTAC", window = "A".repeat(65532);
        made(dir, "codes-286-30", text, dynamic(286, 30, false));
        made(dir, "codes-287-30", text, dynamic(287, 30, false));
        made(dir, "codes-286-31", text, dynamic(286, 31, false));
        made(dir, "codes-repeated", text, dynamic(286, 30, true));
        made(dir, "one-too-far", text, new Bits().number(1, 1).number(1, 2).fixed('>').fixed(257).code(1, 5).bytes());
        // A stored block, then one of no type.
        made(dir, "stored-next", text, joined(joined(new byte[] {0, 14, 0, (byte) 241, (byte) 255},
                ascii(">c\n" + text + "\n")), new byte[] {7}));
        // Where igzip hands over what it has, a refusal further on is not met.
        for (final int more : new int[] {-1, 0, 1, 2, 29, 30, 31, 258, 287, 288, 289, 290, 547, 1000}) {
            made(dir, "window" + more, window, window(more, false));
            made(dir, "window" + more + "-next", window, window(more, true));
        }
    }

    static void made(final Path dir, final String name, final String bases, final byte[] data) throws Exception {
        final byte[] file = block(data, ascii(">c\n" + bases + "\n"));
        System.out.printf("block\t%s=%s%n", name, java.util.Base64.getEncoder().encodeToString(file));
        for (final String how : new String[] {"indexed", "alone"}) {
            final Path here = dir.resolve("blocks").resolve(name).resolve(how);
            Files.createDirectories(here);
            damaged(here, "made\t" + name + "\t" + how + "\t0", file, bases.length());
        }
    }

    /** The block these data make, with the checks of `text`, and the empty block that ends a file. */
    static byte[] block(final byte[] data, final byte[] text) throws Exception {
        final java.util.zip.CRC32 crc = new java.util.zip.CRC32();
        crc.update(text);
        return joined(java.nio.ByteBuffer.allocate(data.length + 26).order(java.nio.ByteOrder.LITTLE_ENDIAN)
                .put(new byte[] {31, (byte) 139, 8, 4, 0, 0, 0, 0, 0, (byte) 255, 6, 0, 66, 67, 2, 0})
                .putShort((short) (data.length + 25)).put(data).putInt((int) crc.getValue()).putInt(text.length)
                .array(), bgzf("", 1));
    }

    static void damaged(final Path here, final String label, final byte[] file, final int bases) throws Exception {
        final Path fasta = here.resolve("host.fasta.gz");
        Files.write(fasta, file);
        if (here.endsWith("indexed")) {
            Files.writeString(here.resolve("host.fasta.gz.fai"), "c\t" + bases + "\t3\t" + bases + "\t" + (bases + 1) + "\n");
            Files.write(here.resolve("host.fasta.gz.gzi"), gzi(0));
        }
        final Path out = here.resolve("out.hss");
        Files.deleteIfExists(out);
        String said;
        try {
            new PathSeqBuildKmers().instanceMain(new String[] {
                    "--reference", fasta.toString(), "--output", out.toString(), "--kmer-size", "5"});
            said = java.util.HexFormat.of().formatHex(java.security.MessageDigest.getInstance("SHA-256")
                    .digest(Files.readAllBytes(out)), 0, 8);
        } catch (final Exception | Error e) {
            said = e.getClass().getName() + ":" + ReferenceQueryDump.escape(masked(String.valueOf(e.getMessage()), here));
        }
        System.out.println(label + "=" + said);
    }

    static long[] joinedLongs(final long[] first, final long[] second) {
        final long[] both = Arrays.copyOf(first, first.length + second.length);
        System.arraycopy(second, 0, both, first.length, second.length);
        return both;
    }

    /** A run over files of its own, the first of them the reference: they and the set are printed whole. */
    static void file(final Path dir, final String label, final Object... files) throws Exception {
        final Path here = dir.resolve("files").resolve(label);
        Files.createDirectories(here);
        for (int i = 0; i < files.length; i += 2) {
            final byte[] bytes = files[i + 1] instanceof String ? ascii((String) files[i + 1])
                    : (byte[]) files[i + 1];
            Files.write(here.resolve((String) files[i]), bytes);
            System.out.printf("file\t%s\t%s=%s%n", label, files[i],
                    java.util.Base64.getEncoder().encodeToString(bytes));
        }
        final Path out = here.resolve("out.hss");
        try {
            new PathSeqBuildKmers().instanceMain(new String[] {
                    "--reference", here.resolve((String) files[0]).toString(), "--output", out.toString(),
                    "--kmer-size", "5", "--kmer-spacing", label.startsWith("wide") ? "5000" : "1"});
            System.out.printf("set\t%s=%s%n", label,
                    java.util.Base64.getEncoder().encodeToString(Files.readAllBytes(out)));
        } catch (final Exception | Error e) {
            System.out.printf("refused\t%s=%s:%s%n", label, e.getClass().getName(),
                    ReferenceQueryDump.escape(masked(String.valueOf(e.getMessage()), here)));
        }
    }

    static Path writeReference(final Path dir) throws Exception {
        final Path fasta = dir.resolve("host.fasta");
        Files.writeString(fasta, ">one\n" + CONTIG_ONE + "\n>two\n" + CONTIG_TWO + "\n",
                StandardCharsets.UTF_8);
        htsjdk.samtools.reference.FastaSequenceIndexCreator.create(fasta, true);
        new picard.sam.CreateSequenceDictionary().instanceMain(new String[] {
                "R=" + fasta, "O=" + dir.resolve("host.dict")});
        System.out.printf("fixture\tone=%s%n", CONTIG_ONE);
        System.out.printf("fixture\ttwo=%s%n", CONTIG_TWO);
        return fasta;
    }

    static void run(final Path dir, final String label, final Path fasta, final int kmerSize,
                    final String mask, final int spacing, final double bloomFpp) throws Exception {
        final Path out = dir.resolve(label + (bloomFpp > 0 ? ".bfi" : ".hss"));
        final List<String> argv = new ArrayList<>(Arrays.asList(
                "--reference", fasta.toString(),
                "--output", out.toString(),
                "--kmer-size", Integer.toString(kmerSize),
                "--kmer-mask", mask,
                "--kmer-spacing", Integer.toString(spacing),
                "--bloom-false-positive-probability", Double.toString(bloomFpp)));
        try {
            new PathSeqBuildKmers().instanceMain(argv.toArray(new String[0]));
        } catch (final Exception | AssertionError e) {
            System.out.printf("error\t%s\t%s:%s%n", label, e.getClass().getName(),
                    ReferenceQueryDump.escape(masked(String.valueOf(e.getMessage()), dir)));
            return;
        }
        final PSKmerCollection collection = PSKmerUtils.readKmerFilter(out.toString());
        if (collection instanceof PSKmerBloomFilter) {
            final PSKmerBloomFilter filter = (PSKmerBloomFilter) collection;
            System.out.printf("bloom\t%s\tkmer-size=%d%n", label, filter.kmerSize());
            System.out.printf("bloom\t%s\tfalse-positive-probability=%s%n", label,
                    Double.toString(filter.getFalsePositiveProbability()));
            // Every k-mer the plain set holds must be in the filter, and a few that are not in the
            // reference at all are asked as well.
            for (final long value : sortedKmers(dir, label, fasta, filter.kmerSize())) {
                System.out.printf("bloom\t%s\tcontains-%d=%b%n", label, value,
                        filter.contains(new SVKmerShort(value)));
            }
            return;
        }
        final PSKmerSet set = (PSKmerSet) collection;
        final List<Long> values = new ArrayList<>();
        final LongIterator iterator = set.iterator();
        while (iterator.hasNext()) {
            values.add(iterator.next());
        }
        values.sort(Long::compareTo);
        System.out.printf("count\t%s=%d%n", label, values.size());
        for (final long value : values) {
            System.out.printf("kmer\t%s\t%d\t%s%n", label, value,
                    new SVKmerShort(value).toString(kmerSize));
        }
    }

    /** The k-mers of the plain run of the same size, which the Bloom filter is asked about. */
    static List<Long> sortedKmers(final Path dir, final String label, final Path fasta,
                                  final int kmerSize) throws Exception {
        final Path plain = dir.resolve("k" + kmerSize + ".hss");
        final List<Long> values = new ArrayList<>();
        if (!Files.exists(plain)) {
            return values;
        }
        final PSKmerSet set = (PSKmerSet) PSKmerUtils.readKmerFilter(plain.toString());
        final LongIterator iterator = set.iterator();
        while (iterator.hasNext()) {
            values.add(iterator.next());
        }
        values.sort(Long::compareTo);
        return values;
    }

    static String masked(final String text, final Path dir) {
        return text.replace(dir.toString(), "<dir>");
    }
}
