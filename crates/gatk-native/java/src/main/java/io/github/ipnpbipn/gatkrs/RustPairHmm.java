package io.github.ipnpbipn.gatkrs;

import org.broadinstitute.gatk.nativebindings.pairhmm.HaplotypeDataHolder;
import org.broadinstitute.gatk.nativebindings.pairhmm.PairHMMNativeArguments;
import org.broadinstitute.gatk.nativebindings.pairhmm.PairHMMNativeBinding;
import org.broadinstitute.gatk.nativebindings.pairhmm.ReadDataHolder;

import java.io.File;

/**
 * The PairHMM of GATK's {@code LoglessPairHMM}, in double precision for every pair, so its
 * likelihoods are the bits of {@code --pair-hmm-implementation LOGLESS_CACHING} on every CPU.
 * Stateless: {@link #initialize} and {@link #done} have nothing to do.
 */
public final class RustPairHmm implements PairHMMNativeBinding {
    @Override
    public boolean load(final File tmpDir) {
        return RustNativeLibrary.isSupported();
    }

    @Override
    public void initialize(final PairHMMNativeArguments args) {}

    @Override
    public void computeLikelihoods(final ReadDataHolder[] reads, final HaplotypeDataHolder[] haplotypes, final double[] likelihoods) {
        final int n = reads.length;
        final byte[][] bases = new byte[n][], quals = new byte[n][], ins = new byte[n][], del = new byte[n][], gcp = new byte[n][];
        for (int i = 0; i < n; i++) {
            bases[i] = reads[i].readBases;
            quals[i] = reads[i].readQuals;
            ins[i] = reads[i].insertionGOP;
            del[i] = reads[i].deletionGOP;
            gcp[i] = reads[i].overallGCP;
        }
        final byte[][] haps = new byte[haplotypes.length][];
        for (int h = 0; h < haps.length; h++) haps[h] = haplotypes[h].haplotypeBases;
        computeLikelihoodsNative(bases, quals, ins, del, gcp, haps, likelihoods);
    }

    @Override
    public void done() {}

    private static native void computeLikelihoodsNative(byte[][] bases, byte[][] quals, byte[][] insertionGOP,
            byte[][] deletionGOP, byte[][] overallGCP, byte[][] haplotypes, double[] likelihoods);
}
