/*
 * The JVM's own java.lang.Math on this machine: for the six functions decision 0052 names, a digest
 * of Math's bits over fixed inputs, and how many differ from StrictMath (fdlibm). Run on every
 * platform of .github/workflows/platforms.yml, it measures whether the reference itself prints the
 * same last digits on x86 (AVX2, AVX-512) and on arm64: the gap the port follows on x86's side.
 *
 * Usage: java JavaMathProbe.java > java_math.json
 */

import java.nio.ByteBuffer;
import java.security.MessageDigest;
import java.util.HexFormat;
import java.util.SplittableRandom;
import java.util.function.DoubleBinaryOperator;

public final class JavaMathProbe {
    static final int N = 1_000_000;

    // Inputs drawn from one seed per function, so every platform computes the same points.
    static String probe(String name, long seed, DoubleBinaryOperator math, DoubleBinaryOperator strict,
                        double lo, double hi, double lo2, double hi2) throws Exception {
        SplittableRandom random = new SplittableRandom(seed);
        MessageDigest sha = MessageDigest.getInstance("SHA-256");
        ByteBuffer bits = ByteBuffer.allocate(8);
        long differ = 0;
        for (int i = 0; i < N; i++) {
            double x = lo + (hi - lo) * random.nextDouble();
            double y = lo2 + (hi2 - lo2) * random.nextDouble();
            double m = math.applyAsDouble(x, y);
            if (Double.doubleToRawLongBits(m) != Double.doubleToRawLongBits(strict.applyAsDouble(x, y))) {
                differ++;
            }
            sha.update(bits.clear().putLong(Double.doubleToRawLongBits(m)).array());
        }
        return String.format("  \"%s\": {\"n\": %d, \"math_ne_strict\": %d, \"sha256\": \"%s\"}",
                name, N, differ, HexFormat.of().formatHex(sha.digest()));
    }

    public static void main(String[] args) throws Exception {
        String[] rows = {
            // log and log10 over magnitudes 1e-300..1e300, through exp of a uniform exponent.
            probe("log", 1, (x, y) -> Math.log(StrictMath.exp(x)), (x, y) -> StrictMath.log(StrictMath.exp(x)), -690, 690, 0, 0),
            probe("log10", 2, (x, y) -> Math.log10(StrictMath.exp(x)), (x, y) -> StrictMath.log10(StrictMath.exp(x)), -690, 690, 0, 0),
            probe("exp", 3, (x, y) -> Math.exp(x), (x, y) -> StrictMath.exp(x), -745, 709, 0, 0),
            probe("pow", 4, Math::pow, StrictMath::pow, 0, 100, -50, 50),
            // GATK's own shape: 10^(-q/10) for qualities and likelihoods.
            probe("pow10", 5, (x, y) -> Math.pow(10, y), (x, y) -> StrictMath.pow(10, y), 0, 0, -30, 1),
            probe("log1p", 6, (x, y) -> Math.log1p(x), (x, y) -> StrictMath.log1p(x), -0.999, 10, 0, 0),
            probe("expm1", 7, (x, y) -> Math.expm1(x), (x, y) -> StrictMath.expm1(x), -40, 40, 0, 0),
        };
        System.out.println("{");
        System.out.printf("  \"java\": \"%s %s\",%n", System.getProperty("java.vm.name"), System.getProperty("java.runtime.version"));
        System.out.printf("  \"os_arch\": \"%s\",%n", System.getProperty("os.arch"));
        System.out.println(String.join(",\n", rows));
        System.out.println("}");
    }
}
