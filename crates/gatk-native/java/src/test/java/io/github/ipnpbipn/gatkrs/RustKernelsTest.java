package io.github.ipnpbipn.gatkrs;

import htsjdk.samtools.util.BlockCompressedInputStream;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import htsjdk.samtools.util.zip.DeflaterFactory;
import htsjdk.samtools.util.zip.InflaterFactory;
import org.broadinstitute.gatk.nativebindings.pairhmm.HaplotypeDataHolder;
import org.broadinstitute.gatk.nativebindings.pairhmm.ReadDataHolder;
import org.broadinstitute.gatk.nativebindings.smithwaterman.SWNativeAlignerResult;
import org.broadinstitute.gatk.nativebindings.smithwaterman.SWOverhangStrategy;
import org.broadinstitute.gatk.nativebindings.smithwaterman.SWParameters;
import org.broadinstitute.hellbender.utils.bwa.BwaMemIndex;
import org.testng.Assert;
import org.testng.annotations.Test;

import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Random;
import java.util.zip.Inflater;

public class RustKernelsTest {
    private static byte[] sample(final int n, final long seed) {
        final Random random = new Random(seed);
        final byte[] out = new byte[n];
        for (int i = 0; i < n; i++) out[i] = (byte) "ACGTN\t\n0123".charAt(random.nextInt(random.nextBoolean() ? 4 : 11));
        return out;
    }

    @Test
    public void deflatedBlocksInflateWithTheJdkAndWithRust() throws Exception {
        final byte[] data = sample(60000, 1);
        for (int level = -1; level <= 9; level++) {
            final RustDeflater deflater = new RustDeflater(level);
            deflater.setInput(data, 0, data.length);
            deflater.finish();
            final byte[] compressed = new byte[70000];
            final int n = deflater.deflate(compressed, 0, compressed.length);
            Assert.assertTrue(deflater.finished());
            final Inflater jdk = new Inflater(true);
            jdk.setInput(compressed, 0, n);
            final byte[] back = new byte[data.length];
            Assert.assertEquals(jdk.inflate(back), data.length, "level " + level);
            Assert.assertEquals(back, data);
            final RustInflater rust = new RustInflater();
            rust.setInput(compressed, 0, n);
            Arrays.fill(back, (byte) 0);
            Assert.assertEquals(rust.inflate(back, 0, back.length), data.length);
            Assert.assertEquals(back, data);
        }
    }

    @Test
    public void aBlockThatDoesNotFitLeavesTheDeflaterUnfinished() {
        final byte[] data = sample(1000, 2);
        final RustDeflater deflater = new RustDeflater(5);
        deflater.setInput(data, 0, data.length);
        deflater.finish();
        Assert.assertEquals(deflater.deflate(new byte[10], 0, 10), 0);
        Assert.assertFalse(deflater.finished());
    }

    @Test
    public void bgzfRoundTripsThroughTheFactories() throws Exception {
        final byte[] data = sample(300000, 3);
        final ByteArrayOutputStream file = new ByteArrayOutputStream();
        try (BlockCompressedOutputStream out = new BlockCompressedOutputStream(file, (java.nio.file.Path) null, 2, new RustDeflaterFactory())) {
            out.write(data);
        }
        final ByteArrayOutputStream jdkFile = new ByteArrayOutputStream();
        try (BlockCompressedOutputStream out = new BlockCompressedOutputStream(jdkFile, (java.nio.file.Path) null, 2, new DeflaterFactory())) {
            out.write(data);
        }
        for (final InflaterFactory inflaters : new InflaterFactory[]{new InflaterFactory(), new RustInflaterFactory()}) {
            try (BlockCompressedInputStream in = new BlockCompressedInputStream(new ByteArrayInputStream(file.toByteArray()), inflaters)) {
                Assert.assertEquals(in.readAllBytes(), data);
            }
            try (BlockCompressedInputStream in = new BlockCompressedInputStream(new ByteArrayInputStream(jdkFile.toByteArray()), inflaters)) {
                Assert.assertEquals(in.readAllBytes(), data);
            }
        }
    }

    @Test(expectedExceptions = java.util.zip.DataFormatException.class)
    public void aCorruptBlockIsADataFormatException() throws Exception {
        final RustInflater rust = new RustInflater();
        rust.setInput(new byte[]{(byte) 0xff, (byte) 0xff, (byte) 0xff}, 0, 3);
        rust.inflate(new byte[100], 0, 100);
    }

    @Test
    public void smithWatermanFindsAnExactMatch() {
        final SWNativeAlignerResult result = new RustSmithWaterman().align("AAACCCGGGTTT".getBytes(), "CCCGGG".getBytes(),
                new SWParameters(200, -150, -260, -11), SWOverhangStrategy.SOFTCLIP);
        Assert.assertEquals(result.cigar, "6M");
        Assert.assertEquals(result.alignment_offset, 3);
    }

    @Test
    public void pairHmmFillsEveryCellReadMajor() {
        final RustPairHmm hmm = new RustPairHmm();
        Assert.assertTrue(hmm.load(null));
        final ReadDataHolder[] reads = new ReadDataHolder[3];
        for (int i = 0; i < reads.length; i++) {
            final ReadDataHolder r = new ReadDataHolder();
            r.readBases = Arrays.copyOfRange("ACGTACGTAC".getBytes(), i, 10);
            final int n = r.readBases.length;
            r.readQuals = new byte[n]; Arrays.fill(r.readQuals, (byte) 30);
            r.insertionGOP = new byte[n]; Arrays.fill(r.insertionGOP, (byte) 45);
            r.deletionGOP = new byte[n]; Arrays.fill(r.deletionGOP, (byte) 45);
            r.overallGCP = new byte[n]; Arrays.fill(r.overallGCP, (byte) 10);
            reads[i] = r;
        }
        final HaplotypeDataHolder[] haps = new HaplotypeDataHolder[2];
        haps[0] = new HaplotypeDataHolder(); haps[0].haplotypeBases = "TTACGTACGTACTT".getBytes();
        haps[1] = new HaplotypeDataHolder(); haps[1].haplotypeBases = "GGGGGGGGGGGG".getBytes();
        final double[] out = new double[6];
        hmm.computeLikelihoods(reads, haps, out);
        for (int r = 0; r < 3; r++) {
            Assert.assertTrue(out[r * 2] < 0 && out[r * 2 + 1] < out[r * 2], Arrays.toString(out));
        }
    }

    @Test
    public void theBwaImageOfAFastaIsWritten() throws Exception {
        RustNativeLibrary.load();
        final Path fasta = Files.createTempFile("bwa", ".fasta");
        final Path image = Files.createTempFile("bwa", ".img");
        try {
            Files.writeString(fasta, ">one\nACGTACGGTTCAGCATTGCA\n");
            Assert.assertTrue(BwaMemIndex.createIndexImageFile(fasta.toString(), image.toString()));
            Assert.assertTrue(Files.size(image) > 0);
            // BWA takes the space for an ambiguous base, and cannot read back what it wrote of it.
            Files.writeString(fasta, ">one\nACGT ACGGTT\n");
            final IllegalStateException refused = Assert.expectThrows(IllegalStateException.class,
                    () -> BwaMemIndex.createIndexImageFile(fasta.toString(), image.toString()));
            Assert.assertTrue(refused.getMessage().startsWith("[bns_restore_core] Parse error"), refused.getMessage());
        } finally {
            Files.delete(fasta);
            Files.delete(image);
        }
    }

    @Test(expectedExceptions = IllegalStateException.class)
    public void aRustErrorIsAJavaException() {
        // Quality arrays shorter than the bases are refused in Rust, and must not kill the JVM.
        final ReadDataHolder r = new ReadDataHolder();
        r.readBases = "ACGT".getBytes();
        r.readQuals = r.insertionGOP = r.deletionGOP = r.overallGCP = new byte[2];
        final HaplotypeDataHolder h = new HaplotypeDataHolder();
        h.haplotypeBases = "ACGT".getBytes();
        new RustPairHmm().computeLikelihoods(new ReadDataHolder[]{r}, new HaplotypeDataHolder[]{h}, new double[1]);
    }
}
