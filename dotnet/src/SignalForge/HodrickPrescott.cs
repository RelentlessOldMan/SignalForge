namespace SignalForge;

public static partial class Dsp
{
    /// <summary>Hodrick–Prescott trend: the <c>t</c> minimising
    /// <c>Σ (x − t)² + smoothing·Σ (D₂t)²</c>, <c>D₂</c> the second difference (conventions:
    /// Hodrick–Prescott filter; ADR 0710).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="smoothing">The weight λ of the second differences, finite and at least 0.</param>
    /// <returns>The trend, one value per sample; the cycle is <c>samples − trend</c>.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] HodrickPrescott(ReadOnlySpan<double> samples, double smoothing)
    {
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
        int n = samples.Length;
        if (n < 3 || smoothing == 0 || peak == 0)
            return samples.ToArray();
        // at a power-of-2 scale near 1, so the second differences cannot overflow
        int e = Math.ILogB(peak) + 1;
        var y = new double[n];
        for (int i = 0; i < n; i++)
            y[i] = Math.ScaleB(samples[i], -e);
        // the cycle is D₂ᵀ(I/λ + D₂D₂ᵀ)⁻¹D₂y; for λ ≤ 1 the inverse is λ(I + λD₂D₂ᵀ)⁻¹, so the
        // matrix entries stay below 7 either way
        double a = smoothing <= 1 ? 1.0 : 1.0 / smoothing;
        double b = smoothing <= 1 ? smoothing : 1.0;
        int m = n - 2;
        double d0 = a + 6.0 * b, e1 = -4.0 * b, e2 = b;
        // LDLᵀ of the pentadiagonal matrix: l1[i] = L[i, i−1], l2[i] = L[i, i−2]
        var dd = new double[m];
        var l1 = new double[m];
        var l2 = new double[m];
        for (int i = 0; i < m; i++)
        {
            if (i >= 2)
            {
                l2[i] = e2 / dd[i - 2];
                l1[i] = (e1 - l2[i] * l1[i - 1] * dd[i - 2]) / dd[i - 1];
                dd[i] = d0 - l1[i] * l1[i] * dd[i - 1] - l2[i] * l2[i] * dd[i - 2];
            }
            else if (i == 1)
            {
                l1[i] = e1 / dd[0];
                dd[i] = d0 - l1[i] * l1[i] * dd[0];
            }
            else
            {
                dd[i] = d0;
            }
        }
        var w = new double[m];
        for (int i = 0; i < m; i++)
        {
            double v = y[i] - 2.0 * y[i + 1] + y[i + 2];
            if (i >= 1)
                v -= l1[i] * w[i - 1];
            if (i >= 2)
                v -= l2[i] * w[i - 2];
            w[i] = v;
        }
        var zz = new double[m + 4];
        for (int i = m - 1; i >= 0; i--)
        {
            double v = w[i] / dd[i];
            if (i + 1 < m)
                v -= l1[i + 1] * zz[i + 3];
            if (i + 2 < m)
                v -= l2[i + 2] * zz[i + 4];
            zz[i + 2] = v;
        }
        if (smoothing <= 1)
        {
            for (int i = 2; i < m + 2; i++)
                zz[i] *= smoothing;
        }
        var t = new double[n];
        for (int j = 0; j < n; j++)
        {
            double cycle = zz[j + 2] - 2.0 * zz[j + 1] + zz[j];
            t[j] = Math.ScaleB(y[j] - cycle, e);
        }
        return t;
    }
}
