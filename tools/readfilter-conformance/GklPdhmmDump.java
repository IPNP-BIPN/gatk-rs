/*
 * GKL's native partially determined PairHMM, the kernel --dragen-pd-pair-hmm-implementation
 * AVX_LOGLESS_CACHING loads, pair by pair and through HaplotypeCaller.
 *
 * The library holds three computations. SCALAR is the Java recurrence over GKL's own tables and
 * logarithm. AVX2 and AVX512 add a cell's three terms in another order and start every row outside
 * a deletion, where Java keeps the state the row before ended in; the AVX-512 build also fuses its
 * multiply-adds. Both leave the pairs that do not fill a vector, at the end of each batch, to the
 * scalar code, so the memory limit, which sizes the batches, moves bits. Likelihoods are printed as
 * raw bits.
 *
 * Needs libgomp.so.1, which the pinned image lacks. The levels come from -Dpdhmm.levels, since
 * AVX512 throws where the CPU has none.
 *
 * Output:
 *
 *     read\t<case>\t<bases>\t<qualities>\t<insertion>\t<deletion>\t<gap continuation>   (hex bytes)
 *     hap\t<case>\t<bases>\t<alternate bytes>
 *     lk\t<case>\t<level>\t<memory limit>\t<threads>=<raw bits of read 0 by haplotype 0, 1, ...>
 *     lkerror\t<case>\t<level>\t<memory limit>\t<threads>=<class>:<message>
 *     fasta, sam, out, file, error: HcPdhmmDump's
 *
 * Usage: GklPdhmmDump
 */
import com.intel.gkl.pdhmm.IntelPDHMM;
import org.broadinstitute.gatk.nativebindings.pdhmm.HaplotypeDataHolder;
import org.broadinstitute.gatk.nativebindings.pdhmm.PDHMMNativeArguments;
import org.broadinstitute.gatk.nativebindings.pdhmm.ReadDataHolder;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCaller;
import org.broadinstitute.hellbender.tools.walkers.mutect.Mutect2;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Random;

public class GklPdhmmDump {
    static final int SNP = 1, DEL_START = 2, DEL_END = 4;
    static final int[] BASE_FLAGS = {8, 16, 32, 64}; // A C G T

    public static void main(final String[] args) throws Exception {
        final List<String> levels = List.of(System.getProperty("pdhmm.levels", "SCALAR,AVX2").split(","));
        System.out.println("# GklPdhmmDump: GKL's native PDPairHMM at " + levels);
        kernels(levels);
        callers(levels);
    }

    static byte[] bases(final Random random, final int length) {
        final byte[] out = new byte[length];
        for (int i = 0; i < length; i++) {
            out[i] = (byte) "ACGT".charAt(random.nextInt(4));
        }
        return out;
    }

    /** A haplotype cut from `source`, with possible SNPs and deletions; `tail` ends its last row. */
    static HaplotypeDataHolder haplotype(final Random random, final byte[] source, final int length, final int tail) {
        final HaplotypeDataHolder hap = new HaplotypeDataHolder();
        final int start = random.nextInt(source.length - length + 1);
        hap.haplotypeBases = java.util.Arrays.copyOfRange(source, start, start + length);
        hap.haplotypePDBases = new byte[length];
        for (int i = 0; i < length; i++) {
            if (random.nextInt(12) == 0) {
                hap.haplotypePDBases[i] |= SNP | BASE_FLAGS[random.nextInt(4)] | BASE_FLAGS[random.nextInt(4)];
            }
        }
        for (int i = 5 + random.nextInt(10); i + 12 < length; i += 15 + random.nextInt(30)) {
            hap.haplotypePDBases[i] |= DEL_START;
            hap.haplotypePDBases[i + random.nextInt(8)] |= DEL_END;
        }
        // The row may end just after a deletion, or inside one.
        if (tail == 1) {
            hap.haplotypePDBases[length - 3] |= DEL_START;
            hap.haplotypePDBases[length - 1] |= DEL_END;
        } else if (tail == 2) {
            hap.haplotypePDBases[length - 2] |= DEL_START;
        }
        return hap;
    }

    static ReadDataHolder read(final Random random, final byte[] source, final int length, final int low, final int high) {
        final ReadDataHolder read = new ReadDataHolder();
        final int start = random.nextInt(source.length - length + 1);
        read.readBases = java.util.Arrays.copyOfRange(source, start, start + length);
        read.readQuals = new byte[length];
        read.insertionGOP = new byte[length];
        read.deletionGOP = new byte[length];
        read.overallGCP = new byte[length];
        for (int i = 0; i < length; i++) {
            if (random.nextInt(25) == 0) {
                read.readBases[i] = (byte) "ACGTN".charAt(random.nextInt(5));
            }
            for (final byte[] quals : List.of(read.readQuals, read.insertionGOP, read.deletionGOP, read.overallGCP)) {
                quals[i] = (byte) (low + random.nextInt(high - low + 1));
            }
        }
        return read;
    }

    static void kernels(final List<String> levels) {
        final Random random = new Random(20261225L);
        final byte[] source = bases(random, 700);
        final List<HaplotypeDataHolder> haps = new ArrayList<>();
        final List<ReadDataHolder> reads = new ArrayList<>();
        for (int i = 0; i < 7; i++) {
            haps.add(haplotype(random, source, 60 + random.nextInt(240), i % 3));
        }
        for (final int length : new int[]{1, 2, 3, 4, 5, 9, 36, 50, 76, 100, 101, 151, 250}) {
            reads.add(read(random, source, length, 6, 60));
        }
        print("mixed", reads, haps);
        for (final String level : levels) {
            likelihoods("mixed", level, 1024, 1, reads, haps);
            likelihoods("mixed", level, 1024, 4, reads, haps);
        }

        // Every quality the tables hold; a gap this likely can bring a likelihood over one.
        final List<ReadDataHolder> any = new ArrayList<>();
        for (int i = 0; i < 24; i++) {
            any.add(read(random, source, 120, 0, 127));
        }
        final List<HaplotypeDataHolder> two = haps.subList(0, 2);
        print("any-quality", any, two);
        for (final String level : levels) {
            likelihoods("any-quality", level, 1024, 1, any, two);
        }

        // A megabyte holds 423 of these 480 pairs, so the serial code gets other pairs than at 2.
        final List<HaplotypeDataHolder> longHaps = new ArrayList<>();
        final List<ReadDataHolder> longReads = new ArrayList<>();
        for (int i = 0; i < 12; i++) {
            longHaps.add(haplotype(random, source, 600 - 3 * i, i % 3));
        }
        for (int i = 0; i < 40; i++) {
            longReads.add(read(random, source, 250 - i, 10, 45));
        }
        print("batches", longReads, longHaps);
        for (final String level : levels) {
            likelihoods("batches", level, 1, 1, longReads, longHaps);
            likelihoods("batches", level, 2, 1, longReads, longHaps);
        }

        // A batch's status is its last failure's, and the first batch that fails ends the call: an
        // unknown base (o) and a likelihood over one (f) in the same batch, then in two. The last
        // read is the serial code's at the vector levels.
        final Random other = new Random(20261226L);
        for (final int[] failing : new int[][]{{3, 20}, {20, 3}, {3, 38}, {38, 3}, {39, 3}}) {
            final List<ReadDataHolder> some = new ArrayList<>(longReads);
            final ReadDataHolder unknown = read(other, source, 200, 10, 45);
            for (int j = 0; j < 200; j += 3) {
                unknown.readBases[j] = '*';
            }
            some.set(failing[0], unknown);
            final ReadDataHolder over = read(other, source, 200, 60, 60);
            java.util.Arrays.fill(over.readBases, (byte) 'N');
            java.util.Arrays.fill(over.overallGCP, (byte) 1);
            java.util.Arrays.fill(over.insertionGOP, (byte) 0);
            java.util.Arrays.fill(over.deletionGOP, (byte) 0);
            some.set(failing[1], over);
            final String name = "failing-o" + failing[0] + "-f" + failing[1];
            print(name, some, longHaps);
            for (final String level : levels) {
                likelihoods(name, level, 1, 1, some, longHaps);
            }
        }
        // A gap quality below zero, and a haplotype so long that a megabyte does not hold one pair.
        final List<ReadDataHolder> negative = List.of(read(other, source, 30, 10, 45));
        negative.get(0).insertionGOP[7] = -1;
        final List<HaplotypeDataHolder> endlessHap = List.of(new HaplotypeDataHolder());
        endlessHap.get(0).haplotypeBases = "A".repeat(530_000).getBytes();
        endlessHap.get(0).haplotypePDBases = new byte[530_000];
        print("negative-quality", negative, longHaps.subList(1, 2));
        print("no-room", longReads.subList(0, 1), endlessHap);
        for (final String level : levels) {
            // No caller gives a negative quality, whose refusal the vector levels may drop.
            if (level.equals("SCALAR")) {
                likelihoods("negative-quality", level, 1024, 1, negative, longHaps.subList(1, 2));
            }
            likelihoods("no-room", level, 1, 1, longReads.subList(0, 1), endlessHap);
        }

        // Under a possible SNP the vector code takes any byte but C, G and T, in either case, for A.
        final List<ReadDataHolder> odd = new ArrayList<>();
        for (int i = 0; i < 8; i++) {
            final ReadDataHolder read = read(random, source, 80, 10, 45);
            for (int j = i % 2; j < 80; j += 3) {
                read.readBases[j] = i < 4 ? (byte) Character.toLowerCase((char) read.readBases[j]) : (byte) "RYKM=*.n".charAt(j % 8);
            }
            odd.add(read);
        }
        print("lower-case", odd.subList(0, 4), two);
        print("odd-bases", odd, two);
        for (final String level : levels) {
            likelihoods("lower-case", level, 1024, 1, odd.subList(0, 4), two);
            likelihoods("odd-bases", level, 1024, 1, odd, two);
        }

        // Fewer pairs than a vector holds: the serial code has them all, and nobody reads its status.
        // Then a gap that never ends, whose likelihood is zero, and one that starts for nothing in a
        // read that matches everywhere, whose likelihood is over one, then over what a double holds.
        final List<ReadDataHolder> endless = new ArrayList<>(), free = new ArrayList<>();
        for (int i = 0; i < 9; i++) {
            for (final List<ReadDataHolder> into : List.of(endless, free)) {
                final ReadDataHolder read = read(random, source, 2 + 5 * i, 60, 60);
                java.util.Arrays.fill(read.readBases, (byte) 'N');
                java.util.Arrays.fill(read.overallGCP, (byte) (into == free ? 1 : 0));
                java.util.Arrays.fill(read.insertionGOP, (byte) 0);
                java.util.Arrays.fill(read.deletionGOP, (byte) 0);
                into.add(read);
            }
        }
        final List<HaplotypeDataHolder> one = haps.subList(1, 2);
        print("odd-tail", odd.subList(5, 8), one);
        print("no-likelihood", endless, one);
        print("above-zero", free, one);
        for (final String level : levels) {
            likelihoods("odd-tail", level, 1024, 1, odd.subList(5, 8), one);
            likelihoods("no-likelihood", level, 1024, 1, endless, one);
            likelihoods("above-zero", level, 1024, 1, free, one);
        }
    }

    static void print(final String name, final List<ReadDataHolder> reads, final List<HaplotypeDataHolder> haps) {
        for (final ReadDataHolder r : reads) {
            System.out.printf("read\t%s\t%s\t%s\t%s\t%s\t%s%n", name, new String(r.readBases), hex(r.readQuals),
                    hex(r.insertionGOP), hex(r.deletionGOP), hex(r.overallGCP));
        }
        for (final HaplotypeDataHolder h : haps) {
            System.out.printf("hap\t%s\t%s\t%s%n", name, new String(h.haplotypeBases), hex(h.haplotypePDBases));
        }
    }

    static String hex(final byte[] bytes) {
        return java.util.HexFormat.of().formatHex(bytes);
    }

    static void likelihoods(final String name, final String level, final int megabytes, final int threads,
                            final List<ReadDataHolder> reads, final List<HaplotypeDataHolder> haps) {
        final String key = name + "\t" + level + "\t" + megabytes + "\t" + threads;
        final IntelPDHMM gkl = new IntelPDHMM();
        if (!gkl.load(null)) {
            throw new IllegalStateException("GKL did not load");
        }
        final PDHMMNativeArguments arguments = new PDHMMNativeArguments();
        arguments.maxNumberOfThreads = threads;
        arguments.avxLevel = PDHMMNativeArguments.AVXLevel.valueOf(level);
        arguments.openMPSetting = PDHMMNativeArguments.OpenMPSetting.FASTEST_AVAILABLE;
        arguments.setMaxMemoryInMB(megabytes);
        gkl.initialize(arguments);
        final double[] out = new double[reads.size() * haps.size()];
        try {
            gkl.computeLikelihoods(reads.toArray(new ReadDataHolder[0]), haps.toArray(new HaplotypeDataHolder[0]), out);
        } catch (final RuntimeException e) {
            System.out.printf("lkerror\t%s=%s:%s%n", key, e.getClass().getName(), e.getMessage());
            return;
        }
        final StringBuilder text = new StringBuilder();
        for (final double value : out) {
            text.append(text.length() == 0 ? "" : ",").append(String.format("%016x", Double.doubleToRawLongBits(value)));
        }
        System.out.printf("lk\t%s=%s%n", key, text);
    }

    static void callers(final List<String> levels) throws Exception {
        final Path dir = Path.of("gkl-pdhmm-dump").toAbsolutePath();
        PrintReadsDump.emptyDirectory(dir);
        Files.createDirectories(dir);
        // HcEndToEndDump's contigs and reads, from the same seed.
        final Random random = new Random(20261010L);
        final String[] references = new String[HcEndToEndDump.CONTIGS.length];
        for (int c = 0; c < HcEndToEndDump.CONTIGS.length; c++) {
            final StringBuilder ref = new StringBuilder();
            for (int i = 0; i < HcEndToEndDump.LENGTHS[c]; i++) {
                ref.append("ACGT".charAt(random.nextInt(4)));
            }
            references[c] = ref.toString();
            System.out.printf("fasta\te2e:%s=%s%n", HcEndToEndDump.CONTIGS[c], references[c]);
        }
        final Path fasta = HcEndToEndDump.writeReference(dir, references);
        final Path bam = HcLinkedGraphDump.bam(dir, "e2e", HcEndToEndDump.sam(references, random));

        // The other kernels this image can load stay the Java ones.
        final List<String> java = List.of("--pair-hmm-implementation", "LOGLESS_CACHING", "--smith-waterman", "JAVA",
                "--dragen-pd-pair-hmm-implementation", "AVX_LOGLESS_CACHING");
        final List<String> pd = HcPileupDump.concat(java, List.of("--use-pdhmm", "--pileup-detection",
                "--pileup-detection-enable-indel-pileup-calling"));
        final String level = "--native-dragen-pd-pair-avx-level";
        for (final String one : levels) {
            final String label = "hc-" + one.toLowerCase();
            final List<String> at = HcPileupDump.concat(pd, List.of(level, one));
            HcAllAnnotationsDump.run(dir, label, HaplotypeCaller::new, bam, fasta, at);
            withFile(dir, label + "-overlap", "--pdhmm-results-file", bam, fasta,
                    HcPileupDump.concat(at, List.of("--use-pdhmm-overlap-optimization", "-L", "chr1:1190-1240")));
            withFile(dir, label + "-genotyper", "--debug-genotyper-output", bam, fasta,
                    HcPileupDump.concat(at, List.of("-L", "chr1:1150-1300")));
        }
        if (!levels.contains("SCALAR")) {
            return;
        }
        HcAllAnnotationsDump.run(dir, "hc-no-pdhmm", HaplotypeCaller::new, bam, fasta, java);
        HcAllAnnotationsDump.run(dir, "mutect2", Mutect2::new, bam, fasta, HcPileupDump.concat(pd, List.of("-L", "chr2")));
        final List<String> scalar = HcPileupDump.concat(pd, List.of(level, "SCALAR", "-L", "chr2:360-440"));
        for (final String[] more : new String[][]{
                {"memory-one", "--native-dragen-pd-pair-memory-limit", "1"},
                {"memory-zero", "--native-dragen-pd-pair-memory-limit", "0"},
                {"memory-negative", "--native-dragen-pd-pair-memory-limit", "-1"},
                {"threads-one", "--native-dragen-pd-pair-hmm-threads", "1"},
                {"threads-zero", "--native-dragen-pd-pair-hmm-threads", "0"},
                {"openmp-on", "--native-dragen-pd-pair-open-mp-settings", "ENABLE"},
                {"openmp-off", "--native-dragen-pd-pair-open-mp-settings", "DISABLE"},
        }) {
            HcAllAnnotationsDump.run(dir, more[0], HaplotypeCaller::new, bam, fasta,
                    HcPileupDump.concat(scalar, List.of(more[1], more[2])));
        }
        // A read whose distance to a haplotype's alleles is the margin, a margin of none, a sample
        // without a read, and GKL's other PairHMM beside this one.
        withFile(dir, "margin", "--pdhmm-results-file", bam, fasta,
                HcPileupDump.concat(scalar, List.of("--use-pdhmm-overlap-optimization")));
        withFile(dir, "margin-zero", "--pdhmm-results-file", bam, fasta, HcPileupDump.concat(scalar,
                List.of("--use-pdhmm-overlap-optimization", "--allele-informative-reads-overlap-margin", "0")));
        withFile(dir, "sample-without-reads", "--pdhmm-results-file", bam, fasta,
                HcPileupDump.concat(scalar, List.of("--read-filter", "SampleReadFilter", "--sample", "s1")));
        withFile(dir, "native-pair-hmm", "--pdhmm-results-file", bam, fasta, scalar.stream()
                .map(word -> word.equals("LOGLESS_CACHING") ? "AVX_LOGLESS_CACHING" : word).toList());
        HcAllAnnotationsDump.run(dir, "memory-zero-no-pdhmm", HaplotypeCaller::new, bam, fasta,
                HcPileupDump.concat(java, List.of("-L", "chr2:360-440", "--native-dragen-pd-pair-memory-limit", "0")));
    }

    /** A HaplotypeCaller run, then the file `argument` names. */
    static void withFile(final Path dir, final String label, final String argument, final Path bam, final Path fasta,
                         final List<String> extra) throws Exception {
        final Path file = dir.resolve("file-" + label + ".txt");
        HcAllAnnotationsDump.run(dir, label, HaplotypeCaller::new, bam, fasta,
                HcPileupDump.concat(extra, List.of(argument, file.toString())));
        System.out.printf("file\t%s=%s%n", label, ReferenceQueryDump.escape(Files.readString(file)));
    }
}
