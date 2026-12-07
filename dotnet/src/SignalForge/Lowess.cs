namespace SignalForge;

public static partial class Dsp
{
    /// <summary>Cleveland's robust locally weighted line over windows of <paramref name="span"/> samples, with
    /// <paramref name="iterations"/> bisquare robustness passes (conventions: LOWESS; ADR 0713).</summary>
    /// <param name="samples">Finite samples at 0, 1, …, at least 2.</param>
    /// <param name="span">The number of samples in each window, from 2 to the number of samples.</param>
    /// <param name="iterations">The number of robustness passes, at least 0.</param>
    /// <returns>The smoothed values, one per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] Lowess(ReadOnlySpan<double> samples, int span, int iterations = 3)
    {
        int n = samples.Length, k = span;
        if (n < 2)
            throw new ArgumentException("there must be at least 2 samples", nameof(samples));
        double peak = 0;
        foreach (double v in samples)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("samples must be finite", nameof(samples));
            peak = Math.Max(peak, Math.Abs(v));
        }
        if (k < 2 || k > n)
            throw new ArgumentOutOfRangeException(nameof(span), "span must be from 2 to the number of samples");
        ArgumentOutOfRangeException.ThrowIfNegative(iterations);
        // at a power-of-2 scale near 1, so no sum can overflow; the result scales back exactly
        int e = peak > 0 ? Math.ILogB(peak) + 1 : 0;
        var y = new double[n];
        double top = 0;
        for (int i = 0; i < n; i++)
        {
            y[i] = Math.ScaleB(samples[i], -e);
            top = Math.Max(top, Math.Abs(y[i]));
        }
        double stop = Math.ScaleB(top, -36);
        var delta = new double[n];
        Array.Fill(delta, 1.0);
        var fit = new double[n];
        for (int step = 0; ; step++)
        {
            for (int i = 0; i < n; i++)
                fit[i] = LowessFit(y, delta, k, i);
            if (step == iterations)
                break;
            var r = new double[n];
            var a = new double[n];
            for (int i = 0; i < n; i++)
            {
                r[i] = y[i] - fit[i];
                a[i] = Math.Abs(r[i]);
            }
            Array.Sort(a);
            double s6 = 6.0 * (n % 2 == 1 ? a[n / 2] : (a[n / 2 - 1] + a[n / 2]) / 2);
            if (s6 <= stop)
                break;
            for (int i = 0; i < n; i++)
            {
                double u = r[i] / s6;
                delta[i] = Math.Abs(u) < 1 ? (1.0 - u * u) * (1.0 - u * u) : 0.0;
            }
        }
        for (int i = 0; i < n; i++)
            fit[i] = Math.ScaleB(fit[i], e);
        return fit;
    }

    // The window's weighted line at i, by Givens rotations of the rows sqrt(w)(1, d | y) taken in
    // order (conventions: LOWESS; ADR 0727).
    private static double LowessFit(double[] y, double[] delta, int k, int i)
    {
        int n = y.Length;
        int lo = Math.Min(Math.Max(i - k / 2, 0), n - k);
        int h = Math.Max(i - lo, lo + k - 1 - i);
        double r00 = 0, r01 = 0, r11 = 0, b0 = 0, b1 = 0;
        int m = 0;
        for (int j = 0; j < k; j++)
        {
            double d = lo + j - i;
            double q = Math.Abs(d) / h;
            double t = 1.0 - q * q * q;
            double w = delta[lo + j] * (t * t * t);
            if (w > 0)
                m++;
            double s = Math.Sqrt(w);
            double x1 = s * d, xb = s * y[lo + j];
            // a row of weight 0 meets c = 1, s = 0 and changes nothing
            (r00, double c, double sn) = Givens(r00, s);
            (r01, x1) = (c * r01 + sn * x1, c * x1 - sn * r01);
            (b0, xb) = (c * b0 + sn * xb, c * xb - sn * b0);
            (r11, c, sn) = Givens(r11, x1);
            b1 = c * b1 + sn * xb;
        }
        // one sample with weight above 0 fixes only a constant, none leaves the sample itself
        return m >= 2 ? (b0 - r01 * (b1 / r11)) / r00 : m == 1 ? b0 / r00 : y[i];
    }

    // hypot(a, b) and the rotation (c, s) taking (a, b) to it, (1, 0) where both are 0.
    private static (double R, double C, double S) Givens(double a, double b)
    {
        double r = double.Hypot(a, b);
        return r > 0 ? (r, a / r, b / r) : (0.0, 1.0, 0.0);
    }
}
