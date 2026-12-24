package org.broadinstitute.hellbender.utils.pairhmm;

import com.intel.gkl.pdhmm.IntelPDHMM;
import java.io.*;
import java.util.*;
import org.broadinstitute.gatk.nativebindings.pdhmm.PDHMMNativeArguments;

/** Every pair of a --pdhmm-results-file through GATK's Java kernel and GKL's, compared bit by bit. */
public final class PdhmmBits {
    static byte[] quals(String s) { byte[] b = s.getBytes(); for (int i = 0; i < b.length; i++) b[i] -= 33; return b; }

    public static void main(String[] a) throws Exception {
        List<byte[][]> rows = new ArrayList<>();
        try (BufferedReader in = new BufferedReader(new FileReader(a[0]))) {
            for (String l; (l = in.readLine()) != null; ) {
                String[] f = l.split("\t", -1);
                if (f.length != 8 || !f[1].startsWith("[")) continue;
                String[] p = f[1].substring(1, f[1].length() - 1).split(", ");
                byte[] pd = new byte[p.length];
                for (int i = 0; i < p.length; i++) pd[i] = Byte.parseByte(p[i]);
                rows.add(new byte[][]{f[0].getBytes(), pd, f[2].getBytes(), quals(f[3]), quals(f[4]), quals(f[5]), quals(f[6])});
            }
        }
        int n = rows.size(), H = 0, R = 0;
        for (byte[][] r : rows) { H = Math.max(H, r[0].length); R = Math.max(R, r[2].length); }
        double[] java = new double[n];
        LoglessPDPairHMM hmm = new LoglessPDPairHMM();
        hmm.initialize(R, H);
        for (int i = 0; i < n; i++) {
            byte[][] r = rows.get(i);
            java[i] = hmm.computeReadLikelihoodGivenHaplotypeLog10(r[0], r[1], r[2], r[3], r[4], r[5], r[6], true, null, null);
        }
        double[][] all = new double[4][];
        for (PDHMMNativeArguments.AVXLevel level : PDHMMNativeArguments.AVXLevel.values()) {
            IntelPDHMM gkl = new IntelPDHMM();
            if (!gkl.load(null)) throw new IllegalStateException("GKL did not load");
            PDHMMNativeArguments args = new PDHMMNativeArguments();
            args.maxNumberOfThreads = 1;
            args.avxLevel = level;
            args.setMaxMemoryInMB(512);
            try { gkl.initialize(args); } catch (IllegalStateException e) { System.out.println(level + ": " + e.getMessage()); continue; }
            double[] got = all[level.ordinal()] = new double[n];
            int B = 803; // not a multiple of either SIMD width, so the remainder is measured too
            for (int s = 0; s < n; s += B) {
                int t = Math.min(B, n - s);
                byte[][] flat = new byte[7][];
                for (int k = 0; k < 7; k++) flat[k] = new byte[t * (k < 2 ? H : R)];
                long[] hl = new long[t], rl = new long[t];
                for (int i = 0; i < t; i++) {
                    byte[][] r = rows.get(s + i);
                    hl[i] = r[0].length; rl[i] = r[2].length;
                    for (int k = 0; k < 7; k++) System.arraycopy(r[k], 0, flat[k], i * (k < 2 ? H : R), r[k].length);
                }
                System.arraycopy(gkl.computePDHMM(flat[0], flat[1], flat[2], flat[3], flat[4], flat[5], flat[6], hl, rl, t, H, R), 0, got, s, t);
            }
            long same = 0, text = 0, ulp = 0; double abs = 0;
            for (int i = 0; i < n; i++) {
                if (Double.doubleToRawLongBits(got[i]) == Double.doubleToRawLongBits(java[i])) same++;
                if (String.format("%e", got[i]).equals(String.format("%e", java[i]))) text++;
                ulp = Math.max(ulp, Math.abs(Double.doubleToRawLongBits(got[i]) - Double.doubleToRawLongBits(java[i])));
                abs = Math.max(abs, Math.abs(got[i] - java[i]));
            }
            System.out.println(level + ": " + n + " pairs, " + same + " same bits as Java, " + text + " same %e, largest " + ulp + " ulp, " + abs);
        }
        for (int x = 1; x < 4; x++) for (int y = x + 1; y < 4; y++) if (all[x] != null && all[y] != null) {
            long same = 0;
            for (int i = 0; i < n; i++) if (Double.doubleToRawLongBits(all[x][i]) == Double.doubleToRawLongBits(all[y][i])) same++;
            System.out.println(PDHMMNativeArguments.AVXLevel.values()[x] + " and " + PDHMMNativeArguments.AVXLevel.values()[y] + ": " + same + " of " + n + " the same bits");
        }
    }
}
