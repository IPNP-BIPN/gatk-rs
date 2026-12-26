import org.apache.commons.math3.distribution.BinomialDistribution;
import org.apache.commons.math3.distribution.PoissonDistribution;
import org.apache.commons.math3.special.Gamma;
import org.apache.commons.math3.util.CombinatoricsUtils;
import org.apache.commons.math3.util.ContinuedFraction;

/**
 * What Commons Math says where the filters of FilterMutectCalls, NuMTFilterTool and
 * ValidateBasicSomaticShortMutations let its exceptions out.
 *
 * Output: {@code <what> <arguments>\t<class>: <message>}.
 */
public final class CommonsMathMessagesDump {
    interface Computed {
        Object value();
    }

    public static void main(final String[] arguments) {
        for (final int trials : new int[]{-1, -999, -1000, -1234567}) {
            said("trials " + trials, () -> new BinomialDistribution(null, trials, 0.5));
        }
        for (final double p : new double[]{-0.5, 1.5, 1234.56789, -1e-5, 1.0005, 1.0015, 5.0 / 3, 999999.9996, 1e20,
                Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY}) {
            said("probability " + p, () -> new BinomialDistribution(null, 10, p));
            said("poisson-probability " + p, () -> new PoissonDistribution(2).inverseCumulativeProbability(p));
        }
        for (final double mean : new double[]{0, -0.5, -1234.56789}) {
            said("mean " + mean, () -> new PoissonDistribution(mean));
        }
        said("gamma-small -0.75 -0.5", () -> Gamma.logGamma1p(-0.75));
        said("gamma-large 1.75 1.5", () -> Gamma.logGamma1p(1.75));
        for (final double x : new double[]{0.3333333, 12345.678}) {
            said("unconverged 5 " + x, () -> fraction(1).evaluate(x, 1e-15, 5));
            said("not-a-number 5 " + x, () -> fraction(Double.NaN).evaluate(x, 1e-15, 5));
        }
        for (final int[] pair : new int[][]{{2, 3}, {1200, 3456}, {-2, -3}, {-2000, -3000}, {70, 35}, {4000, 2000}}) {
            said("choose " + pair[0] + " " + pair[1], () -> CombinatoricsUtils.binomialCoefficient(pair[0], pair[1]));
        }
    }

    static ContinuedFraction fraction(final double a) {
        return new ContinuedFraction() {
            @Override
            protected double getA(final int n, final double x) {
                return a;
            }

            @Override
            protected double getB(final int n, final double x) {
                return n % 2 == 0 ? 1 : -3;
            }
        };
    }

    static void said(final String what, final Computed computed) {
        try {
            computed.value();
            System.out.println(what + "\tok");
        } catch (final RuntimeException e) {
            System.out.println(what + "\t" + e.getClass().getName() + ": " + e.getMessage());
        }
    }
}
