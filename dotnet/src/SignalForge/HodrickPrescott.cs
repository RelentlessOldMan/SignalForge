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
    public static double[] WhittakerEilers(ReadOnlySpan<double> samples, double smoothing, int order = 2)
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
        if (n <= d || smoothing == 0 || peak == 0)
            return samples.ToArray();
        // at a power-of-2 scale near 1, so the differences cannot overflow
        int e = Math.ILogB(peak) + 1;
        var y = new double[n];
        for (int i = 0; i < n; i++)
            y[i] = Math.ScaleB(samples[i], -e);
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
        double m0 = a + band[0] * b;
        var off = new double[d + 1];
        for (int q = 0; q <= d; q++)
            off[q] = band[q] * b;
        // banded LDLᵀ: low[i, q] = L[i, i − q]; sums run from the nearest term outwards
        var dd = new double[m];
        var low = new double[m, d + 1];
        for (int i = 0; i < m; i++)
        {
            for (int q = Math.Min(i, d); q > 0; q--)
            {
                int j = i - q;
                double v = off[q];
                for (int k = j - 1; k >= Math.Max(i - d, 0); k--)
                    v -= low[i, i - k] * low[j, j - k] * dd[k];
                low[i, q] = v / dd[j];
            }
            double s = m0;
            for (int k = i - 1; k >= Math.Max(i - d, 0); k--)
                s -= low[i, i - k] * low[i, i - k] * dd[k];
            dd[i] = s;
        }
        var w = new double[m];
        for (int i = 0; i < m; i++)
        {
            double v = diff[0] * y[i];
            for (int j = 1; j <= d; j++)
                v += diff[j] * y[i + j];
            for (int k = i - 1; k >= Math.Max(i - d, 0); k--)
                v -= low[i, i - k] * w[k];
            w[i] = v;
        }
        // zz[d + i] = z[i], with d zeros either side
        var zz = new double[m + 2 * d];
        for (int i = m - 1; i >= 0; i--)
        {
            double v = w[i] / dd[i];
            for (int k = i + 1; k <= Math.Min(i + d, m - 1); k++)
                v -= low[k, k - i] * zz[d + k];
            zz[d + i] = v;
        }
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

    private static double Binomial(int n, int k)
    {
        double c = 1;
        for (int i = 1; i <= k; i++)
            c = c * (n - k + i) / i;
        return c;
    }
}
