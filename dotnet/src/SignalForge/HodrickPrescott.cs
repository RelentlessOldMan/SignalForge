namespace SignalForge;

public static partial class Dsp
{
    /// <summary>Hodrick–Prescott trend: the <c>t</c> minimising
    /// <c>Σ (x − t)² + smoothing·Σ (D₂t)²</c>, <c>D₂</c> the second difference (conventions:
    /// Hodrick–Prescott filter; ADR 0710). The Whittaker–Eilers smoother of order 2 (ADR 0715).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="smoothing">The weight λ of the second differences, finite and at least 0.</param>
    /// <returns>The trend, one value per sample; the cycle is <c>samples − trend</c>.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] HodrickPrescott(ReadOnlySpan<double> samples, double smoothing) =>
        WhittakerEilers(samples, smoothing, 2);

    /// <summary>Whittaker–Eilers smoother: the <c>t</c> minimising <c>Σ (x − t)² + smoothing·Σ (D_d t)²</c>,
    /// <c>D_d</c> the difference of order <paramref name="order"/> (conventions: Whittaker–Eilers smoother;
    /// ADR 0715).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="smoothing">The weight λ of the differences, finite and at least 0.</param>
    /// <param name="order">The order of the differences, from 1 to 6.</param>
    /// <returns>The trend, one value per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] WhittakerEilers(ReadOnlySpan<double> samples, double smoothing, int order = 2) =>
        Smooth(samples, smoothing, order, null);

    /// <summary>Weighted Whittaker–Eilers smoother: the <c>t</c> minimising
    /// <c>Σ w·(x − t)² + smoothing·Σ (D_d t)²</c>, a weight of 0 marking a gap (conventions: Whittaker–Eilers
    /// smoother; ADR 0715, ADR 0720).</summary>
    /// <param name="samples">Finite samples, at least one; a gap's sample is ignored but must be finite.</param>
    /// <param name="smoothing">The weight λ of the differences, finite and at least 0.</param>
    /// <param name="weights">One finite weight at least 0 per sample; at least <paramref name="order"/> above 0 when
    /// there is a difference to smooth.</param>
    /// <param name="order">The order of the differences, from 1 to 6.</param>
    /// <returns>The trend, one value per sample, filled in across the gaps.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] WhittakerEilers(ReadOnlySpan<double> samples, double smoothing,
        ReadOnlySpan<double> weights, int order = 2)
    {
        if (weights.Length != samples.Length)
            throw new ArgumentException("weights must be as long as samples", nameof(weights));
        foreach (double v in weights)
        {
            if (!(v >= 0) || !double.IsFinite(v))
                throw new ArgumentOutOfRangeException(nameof(weights), "weights must be finite and at least 0");
        }
        return Smooth(samples, smoothing, order, weights.ToArray());
    }

    private static double[] Smooth(ReadOnlySpan<double> samples, double smoothing, int order, double[]? weights)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(order, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(order, 6);
        if (!(smoothing >= 0) || !double.IsFinite(smoothing))
            throw new ArgumentOutOfRangeException(nameof(smoothing), "smoothing must be finite and at least 0");
        if (samples.IsEmpty)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        double peak = 0;
        foreach (double v in samples)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("samples must be finite", nameof(samples));
            peak = Math.Max(peak, Math.Abs(v));
        }
        int n = samples.Length, d = order;
        if (n <= d || smoothing == 0)
            return samples.ToArray();
        if (weights is not null && weights.Count(v => v > 0) < d)
            throw new ArgumentException("at least order weights must be above 0", nameof(weights));
        if (peak == 0)
            return samples.ToArray();
        // at a power-of-2 scale near 1, so the differences cannot overflow
        int e = Math.ILogB(peak) + 1;
        var y = new double[n];
        for (int i = 0; i < n; i++)
            y[i] = Math.ScaleB(samples[i], -e);
        if (weights is not null)
        {
            double[] trend = WeightedTrend(y, weights, smoothing, d);
            for (int i = 0; i < n; i++)
                trend[i] = Math.ScaleB(trend[i], e);
            return trend;
        }
        // the difference coefficients, and the band of D_d D_dᵀ: (−1)ᵏ C(2d, d + k)
        var diff = new double[d + 1];
        var band = new double[d + 1];
        for (int j = 0; j <= d; j++)
        {
            diff[j] = ((d - j) % 2 == 0 ? 1 : -1) * Binomial(d, j);
            band[j] = (j % 2 == 0 ? 1 : -1) * Binomial(2 * d, d + j);
        }
        // the cycle is D_dᵀ(I/λ + D_d D_dᵀ)⁻¹D_d y; for λ ≤ 1 the inverse is λ(I + λD_d D_dᵀ)⁻¹, so no λ
        // multiplies the samples
        double a = smoothing <= 1 ? 1.0 : 1.0 / smoothing;
        double b = smoothing <= 1 ? smoothing : 1.0;
        int m = n - d;
        var rows = new double[m, d + 1];
        var rhs = new double[m];
        for (int i = 0; i < m; i++)
        {
            rows[i, 0] = a + band[0] * b;
            for (int q = 1; q <= d; q++)
                rows[i, q] = band[q] * b;
            double v = diff[0] * y[i];
            for (int j = 1; j <= d; j++)
                v += diff[j] * y[i + j];
            rhs[i] = v;
        }
        double[] z = BandLdlSolve(rows, rhs);
        // zz[d + i] = z[i], with d zeros either side
        var zz = new double[m + 2 * d];
        z.CopyTo(zz, d);
        if (smoothing <= 1)
        {
            for (int i = d; i < m + d; i++)
                zz[i] *= smoothing;
        }
        var t = new double[n];
        for (int i = 0; i < n; i++)
        {
            double c = diff[0] * zz[i + d];
            for (int j = 1; j <= d; j++)
                c += diff[j] * zz[i + d - j];
            t[i] = Math.ScaleB(y[i] - c, e);
        }
        return t;
    }

    // (W + λD_dᵀD_d)t = Wy solved directly (ADR 0720); for λ > 1 as (W/λ + D_dᵀD_d)t = (W/λ)y
    private static double[] WeightedTrend(double[] y, double[] weights, double smoothing, int d)
    {
        int n = y.Length;
        var diff = new int[d + 1];
        for (int j = 0; j <= d; j++)
            diff[j] = ((d - j) % 2 == 0 ? 1 : -1) * (int)Binomial(d, j);
        var rows = new double[n, d + 1];
        var c = new double[n];
        for (int i = 0; i < n; i++)
        {
            c[i] = smoothing <= 1 ? weights[i] : weights[i] / smoothing;
            for (int q = 0; q <= d; q++)
            {
                // D_dᵀD_d[i, i − q]: the rows k of D_d covering both columns, an exact integer sum
                long s = 0;
                for (int k = Math.Max(0, i - d); k <= Math.Min(n - d - 1, i - q); k++)
                    s += diff[i - k] * diff[i - q - k];
                rows[i, q] = smoothing <= 1 ? s * smoothing : s;
            }
            rows[i, 0] += c[i];
        }
        var rhs = new double[n];
        for (int i = 0; i < n; i++)
            rhs[i] = c[i] * y[i];
        return BandLdlSolve(rows, rhs, true);
    }

    // solves Az = rhs for a symmetric banded A given as rows[i, q] = A[i, i − q], by banded LDLᵀ with sums from the
    // nearest term outwards (ADRs 0710, 0715, 0720); with strict, a pivot not above 0 throws: A is singular or
    // indefinite in doubles
    private static double[] BandLdlSolve(double[,] rows, double[] rhs, bool strict = false)
    {
        int m = rows.GetLength(0), d = rows.GetLength(1) - 1;
        var dd = new double[m];
        var low = new double[m, d + 1];
        for (int i = 0; i < m; i++)
        {
            for (int q = Math.Min(i, d); q > 0; q--)
            {
                int j = i - q;
                double v = rows[i, q];
                for (int k = j - 1; k >= Math.Max(i - d, 0); k--)
                    v -= low[i, i - k] * low[j, j - k] * dd[k];
                low[i, q] = v / dd[j];
            }
            double s = rows[i, 0];
            for (int k = i - 1; k >= Math.Max(i - d, 0); k--)
                s -= low[i, i - k] * low[i, i - k] * dd[k];
            if (strict && !(s > 0))
                throw new ArgumentException(
                    "the weighted system is singular in doubles: smoothing too large for the weights");
            dd[i] = s;
        }
        var w = new double[m];
        for (int i = 0; i < m; i++)
        {
            double v = rhs[i];
            for (int k = i - 1; k >= Math.Max(i - d, 0); k--)
                v -= low[i, i - k] * w[k];
            w[i] = v;
        }
        var z = new double[m];
        for (int i = m - 1; i >= 0; i--)
        {
            double v = w[i] / dd[i];
            for (int k = i + 1; k <= Math.Min(i + d, m - 1); k++)
                v -= low[k, k - i] * z[k];
            z[i] = v;
        }
        return z;
    }

    private static double Binomial(int n, int k)
    {
        double c = 1;
        for (int i = 1; i <= k; i++)
            c = c * (n - k + i) / i;
        return c;
    }
}
