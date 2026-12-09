package io.github.ipnpbipn.gatkrs;

import org.broadinstitute.gatk.nativebindings.smithwaterman.SWAlignerNativeBinding;
import org.broadinstitute.gatk.nativebindings.smithwaterman.SWNativeAlignerResult;
import org.broadinstitute.gatk.nativebindings.smithwaterman.SWOverhangStrategy;
import org.broadinstitute.gatk.nativebindings.smithwaterman.SWParameters;

import java.io.File;

/** The Smith-Waterman of GATK's {@code SmithWatermanJavaAligner}: integer arithmetic, the same answer everywhere. */
public final class RustSmithWaterman implements SWAlignerNativeBinding {
    @Override
    public boolean load(final File tmpDir) {
        return RustNativeLibrary.isSupported();
    }

    @Override
    public SWNativeAlignerResult align(final byte[] ref, final byte[] alt, final SWParameters parameters, final SWOverhangStrategy overhangStrategy) {
        final int[] offset = new int[1];
        final String cigar = alignNative(ref, alt, parameters.getMatchValue(), parameters.getMismatchPenalty(),
                parameters.getGapOpenPenalty(), parameters.getGapExtendPenalty(), overhangStrategy.ordinal(), offset);
        return new SWNativeAlignerResult(cigar, offset[0]);
    }

    private static native String alignNative(byte[] ref, byte[] alt, int match, int mismatch, int gapOpen, int gapExtend,
            int overhangStrategy, int[] offset);
}
