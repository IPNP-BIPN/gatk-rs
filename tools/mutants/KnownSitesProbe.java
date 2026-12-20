import htsjdk.samtools.SAMFileHeader;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.read.ArtificialReadUtils;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.recalibration.BaseRecalibrationEngine;
import java.lang.reflect.Method;
import java.util.Collections;

public class KnownSitesProbe {
    public static void main(String[] args) throws Exception {
        SAMFileHeader header = ArtificialReadUtils.createArtificialSamHeader(1, 1, 1000);
        Method m = BaseRecalibrationEngine.class.getDeclaredMethod("calculateKnownSites", GATKRead.class, Iterable.class);
        m.setAccessible(true);
        String[][] cases = {
            {"10M", "100", "95", "100"}, {"10M", "100", "109", "115"}, {"10M", "100", "110", "120"},
            {"10M", "100", "101", "102"}, {"5M2D5M", "100", "105", "107"}, {"5M2D5M", "100", "106", "106"},
            {"2S8M", "100", "98", "99"}, {"8M2S", "100", "108", "109"}, {"5M5I", "100", "104", "104"},
            {"3M4I3M", "100", "103", "104"}, {"10M", "100", "50", "200"}, {"4M2N4M", "100", "104", "105"},
        };
        for (String[] c : cases) {
            int len = 0;
            for (String part : c[0].split("(?<=[A-Z])")) {
                char op = part.charAt(part.length() - 1);
                if ("MIS=X".indexOf(op) >= 0) len += Integer.parseInt(part.substring(0, part.length() - 1));
            }
            byte[] bases = new byte[len]; byte[] quals = new byte[len];
            java.util.Arrays.fill(bases, (byte) 'A'); java.util.Arrays.fill(quals, (byte) 30);
            GATKRead read = ArtificialReadUtils.createArtificialRead(header, "r", 0, Integer.parseInt(c[1]), bases, quals, c[0]);
            boolean[] out = (boolean[]) m.invoke(null, read, Collections.singletonList(
                new SimpleInterval(read.getContig(), Integer.parseInt(c[2]), Integer.parseInt(c[3]))));
            StringBuilder sb = new StringBuilder();
            for (boolean b : out) sb.append(b ? '1' : '0');
            System.out.println(c[0] + "\t" + c[1] + "\t" + c[2] + "\t" + c[3] + "\t" + sb);
        }
    }
}
