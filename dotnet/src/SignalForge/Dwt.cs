namespace SignalForge;

/// <summary>The wavelets of the discrete wavelet transform (conventions: Discrete wavelet
/// transform; ADR 0736).</summary>
public enum Wavelet
{
    /// <summary>Haar: scaling filter <c>(1, 1)/√2</c>.</summary>
    Haar,

    /// <summary>Daubechies 2: scaling filter <c>(1 + √3, 3 + √3, 3 − √3, 1 − √3)/(4√2)</c>.</summary>
    Db2,
}

/// <summary>The approximation and detail coefficients of one level of a discrete wavelet
/// transform (conventions: Discrete wavelet transform; ADR 0736).</summary>
/// <param name="Approximation">The scaling filter's coefficients, half as many as the samples.</param>
/// <param name="Detail">The wavelet filter's coefficients, half as many as the samples.</param>
public sealed record Dwt(double[] Approximation, double[] Detail);

/// <summary>How <see cref="Dsp.WaveletDenoise"/> shrinks a detail coefficient (conventions: Wavelet
/// denoising; ADR 0744).</summary>
public enum ThresholdMode
{
    /// <summary>0 where <c>|c| ≤ λ</c>, else <c>c − λ·sign(c)</c>.</summary>
    Soft,

    /// <summary>0 where <c>|c| ≤ λ</c>, else <c>c</c>.</summary>
    Hard,
}

/// <summary>Denoised samples, the threshold used and the noise level estimated from the finest
/// detail (conventions: Wavelet denoising; ADR 0744).</summary>
/// <param name="Samples">The denoised samples.</param>
/// <param name="Threshold">The threshold the details were shrunk by; infinite where past the doubles.</param>
/// <param name="Noise">The noise level, <c>κ·median(|d_1|)</c>; infinite where past the doubles.</param>
public sealed record WaveletDenoise(double[] Samples, double Threshold, double Noise);

public static partial class Dsp
{
    /// <summary>One level of the orthonormal discrete wavelet transform, extended periodically:
    /// <c>a_k = Σ h_j x[(2k + j) mod N]</c> and <c>d_k = Σ g_j x[(2k + j) mod N]</c>
    /// (conventions: Discrete wavelet transform; ADR 0736).</summary>
    /// <param name="samples">Real, finite samples, an even number, at least 2.</param>
    /// <param name="wavelet">The wavelet.</param>
    /// <returns>The approximation and detail coefficients.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Dwt Dwt(ReadOnlySpan<double> samples, Wavelet wavelet)
    {
        (double[] h, double[] g) = WaveletFilters(wavelet);
        if (samples.IsEmpty)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        WaveletFinite(samples, nameof(samples));
        int n = samples.Length;
        if (n % 2 != 0)
            throw new ArgumentException("samples must have an even length", nameof(samples));
        int e = WaveletExponent(samples, []);
        double[] xs = new double[n];
        for (int i = 0; i < n; i++)
            xs[i] = Math.ScaleB(samples[i], -e); // so a partial sum overflows only where the result does
        double[] a = new double[n / 2];
        double[] d = new double[n / 2];
        for (int j = 0; j < h.Length; j++)
        {
            for (int k = 0; k < n / 2; k++)
            {
                double v = xs[((2 * k) + j) % n];
                a[k] += h[j] * v;
                d[k] += g[j] * v;
            }
        }
        for (int k = 0; k < n / 2; k++)
        {
            a[k] = Math.ScaleB(a[k], e);
            d[k] = Math.ScaleB(d[k], e);
        }
        return new Dwt(a, d);
    }

    /// <summary>The samples whose <see cref="Dwt(ReadOnlySpan{double}, Wavelet)"/> is
    /// <c>(approximation, detail)</c>, the transform's transpose:
    /// <c>x[(2k + j) mod N] += h_j a_k + g_j d_k</c> (conventions: Discrete wavelet transform;
    /// ADR 0736).</summary>
    /// <param name="approximation">Real, finite approximation coefficients, at least one.</param>
    /// <param name="detail">Real, finite detail coefficients, as many as the approximation's.</param>
    /// <param name="wavelet">The wavelet.</param>
    /// <returns>The samples, twice as many as the approximation coefficients.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] Idwt(ReadOnlySpan<double> approximation, ReadOnlySpan<double> detail, Wavelet wavelet)
    {
        (double[] h, double[] g) = WaveletFilters(wavelet);
        if (approximation.IsEmpty)
            throw new ArgumentException("approximation must not be empty", nameof(approximation));
        if (detail.IsEmpty)
            throw new ArgumentException("detail must not be empty", nameof(detail));
        // before anything reads or allocates: 2·half would wrap past int.MaxValue
        if (approximation.Length > Array.MaxLength / 2)
            throw new ArgumentException("approximation is too long: the samples would not fit in an array", nameof(approximation));
        WaveletFinite(approximation, nameof(approximation));
        WaveletFinite(detail, nameof(detail));
        if (approximation.Length != detail.Length)
            throw new ArgumentException("approximation and detail must have the same length", nameof(detail));
        int half = approximation.Length;
        int n = 2 * half;
        int e = WaveletExponent(approximation, detail);
        double[] a = new double[half];
        double[] d = new double[half];
        for (int k = 0; k < half; k++)
        {
            a[k] = Math.ScaleB(approximation[k], -e);
            d[k] = Math.ScaleB(detail[k], -e);
        }
        double[] y = new double[n];
        for (int j = 0; j < h.Length; j++)
        {
            for (int k = 0; k < half; k++)
                y[((2 * k) + j) % n] += (h[j] * a[k]) + (g[j] * d[k]);
        }
        for (int i = 0; i < n; i++)
            y[i] = Math.ScaleB(y[i], e);
        return y;
    }

    /// <summary><paramref name="levels"/> levels of the discrete wavelet transform,
    /// <c>[a_L, d_L, d_{L−1}, …, d_1]</c>, coarsest first: <c>(a_1, d_1)</c> is
    /// <see cref="Dwt(ReadOnlySpan{double}, Wavelet)"/> of the samples and <c>(a_l, d_l)</c> that of
    /// <c>a_{l−1}</c>, on samples below 1 scaled by a power of 2 so no level rounds to the subnormals
    /// (conventions: Multilevel discrete wavelet transform; ADRs 0741 and 0743).</summary>
    /// <param name="samples">Real, finite samples, a nonzero number divisible by <c>2^levels</c>.</param>
    /// <param name="wavelet">The wavelet.</param>
    /// <param name="levels">The number of levels, at least 1.</param>
    /// <returns>The <c>levels + 1</c> coefficient arrays.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or an approximation before the last level is
    /// past the doubles.</exception>
    public static double[][] DwtMultilevel(ReadOnlySpan<double> samples, Wavelet wavelet, int levels)
    {
        WaveletFilters(wavelet);
        WaveletFinite(samples, nameof(samples));
        ArgumentOutOfRangeException.ThrowIfLessThan(levels, 1);
        if (samples.IsEmpty || levels >= 31 || samples.Length % (1 << levels) != 0)
            throw new ArgumentException("samples must have a nonzero length divisible by 2^levels", nameof(samples));
        double[][] c = new double[levels + 1][];
        int s = MultilevelExponent([samples.ToArray()]);
        double[] a = ScaleAll(samples.ToArray(), -s);
        for (int level = 0; level < levels; level++)
        {
            if (level > 0)
                PastTheDoubles(a);
            Dwt t = Dwt(a, wavelet);
            a = t.Approximation;
            c[levels - level] = ScaleAll(t.Detail, s);
        }
        c[0] = ScaleAll(a, s);
        return c;
    }

    /// <summary>The samples whose <see cref="DwtMultilevel"/> is <paramref name="coefficients"/>: from
    /// <c>a = coefficients[0]</c>, <c>a = Idwt(a, d)</c> for each later array <c>d</c> in turn, scaled as
    /// <see cref="DwtMultilevel"/> (conventions: Multilevel discrete wavelet transform; ADRs 0741 and
    /// 0743).</summary>
    /// <param name="coefficients">At least two real, finite arrays, the first two of the same nonzero
    /// length and each later one twice the one before.</param>
    /// <param name="wavelet">The wavelet.</param>
    /// <returns>The samples, as many as the last array's length times 2.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or an approximation before the last level is
    /// past the doubles.</exception>
    public static double[] IdwtMultilevel(IReadOnlyList<double[]> coefficients, Wavelet wavelet)
    {
        WaveletFilters(wavelet);
        ArgumentNullException.ThrowIfNull(coefficients);
        if (coefficients.Count < 2)
            throw new ArgumentException("coefficients must hold at least two arrays", nameof(coefficients));
        for (int i = 0; i < coefficients.Count; i++)
        {
            if (coefficients[i] is null)
                throw new ArgumentNullException(nameof(coefficients), "coefficients must not hold null");
            WaveletFinite(coefficients[i], nameof(coefficients));
        }
        if (coefficients[0].Length == 0 || coefficients[1].Length != coefficients[0].Length)
            throw new ArgumentException("the first two coefficient arrays must have the same nonzero length", nameof(coefficients));
        for (int i = 2; i < coefficients.Count; i++)
        {
            if ((long)coefficients[i].Length != 2L * coefficients[i - 1].Length)
                throw new ArgumentException("each later coefficient array must be twice as long as the one before", nameof(coefficients));
        }
        int s = MultilevelExponent(coefficients);
        double[] a = ScaleAll(coefficients[0], -s);
        for (int i = 1; i < coefficients.Count; i++)
        {
            if (i > 1)
                PastTheDoubles(a);
            a = Idwt(a, ScaleAll(coefficients[i], -s), wavelet);
        }
        return ScaleAll(a, s);
    }

    private static int MultilevelExponent(IReadOnlyList<double[]> arrays)
    {
        // the power of 2 that brings a largest magnitude below 1 up to [1, 2), so no level between
        // rounds to the subnormals; exact both ways where nothing is subnormal (ADR 0743)
        double top = 0;
        foreach (double[] v in arrays)
        {
            foreach (double x in v)
                top = Math.Max(top, Math.Abs(x));
        }
        return top > 0 ? Math.Min(Math.ILogB(top), 0) : 0;
    }

    private static double[] ScaleAll(double[] values, int e)
    {
        double[] y = new double[values.Length];
        for (int i = 0; i < y.Length; i++)
            y[i] = Math.ScaleB(values[i], e);
        return y;
    }

    /// <summary>Wavelet shrinkage: <see cref="DwtMultilevel"/>, every detail coefficient shrunk by the
    /// threshold, the approximation kept, then <see cref="IdwtMultilevel"/>. The noise is
    /// <c>κ·median(|d_1|)</c>, <c>κ = 1/Φ⁻¹(3/4)</c>; the threshold, unless given,
    /// <c>noise·√(2 ln N)</c>; all on the samples scaled by the power of 2 that puts their largest magnitude in
    /// <c>[2^960, 2^961)</c>,
    /// scaled back once; a denoised sample past the doubles is infinite (conventions: Wavelet denoising;
    /// ADRs 0744, 0745, 0747 and 0749).</summary>
    /// <param name="samples">Real, finite samples, a nonzero number divisible by <c>2^levels</c>.</param>
    /// <param name="wavelet">The wavelet.</param>
    /// <param name="levels">The number of levels, at least 1.</param>
    /// <param name="threshold">The threshold, finite and at least 0; null for the universal threshold.</param>
    /// <param name="mode">Soft or hard shrinkage.</param>
    /// <returns>The denoised samples, the threshold and the noise level.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static WaveletDenoise WaveletDenoise(ReadOnlySpan<double> samples, Wavelet wavelet, int levels,
        double? threshold = null, ThresholdMode mode = ThresholdMode.Soft)
    {
        WaveletFinite(samples, nameof(samples));
        // on the samples scaled so their largest magnitude is in [2^960, 2^961): no coefficient, at most √N times
        // it, nor the median or threshold, leaves the doubles, and a sample 2^1982 below the top is still normal;
        // scaled back once (ADRs 0745 and 0747)
        double top = 0;
        foreach (double v in samples)
            top = Math.Max(top, Math.Abs(v));
        int s = top > 0 ? Math.ILogB(top) - DenoiseTop : 0;
        double[][] c = DwtMultilevel(ScaleAll(samples.ToArray(), -s), wavelet, levels);
        if (mode is not (ThresholdMode.Soft or ThresholdMode.Hard))
            throw new ArgumentException("mode must be Soft or Hard", nameof(mode));
        double[] m = new double[c[^1].Length];
        for (int i = 0; i < m.Length; i++)
            m[i] = Math.Abs(c[^1][i]);
        Array.Sort(m);
        int k = m.Length;
        double med = k % 2 == 1 ? m[k / 2] : (m[(k / 2) - 1] + m[k / 2]) / 2;
        double noise = MadScale * med;
        double lam;
        double? given = null;
        if (threshold is null)
        {
            lam = noise * Math.Sqrt(2 * Math.Log(2 * c[^1].Length));
        }
        else
        {
            given = threshold.Value + 0.0; // −0 reported as 0
            if (!double.IsFinite(given.Value))
                throw new ArgumentException("threshold must be a finite number", nameof(threshold));
            if (given < 0)
                throw new ArgumentException("threshold must be at least 0", nameof(threshold));
            lam = Math.ScaleB(given.Value, -s);
        }
        for (int i = 1; i < c.Length; i++)
        {
            for (int j = 0; j < c[i].Length; j++)
            {
                double v = c[i][j];
                c[i][j] = Math.Abs(v) <= lam ? 0 : mode == ThresholdMode.Soft ? v - (lam * Math.Sign(v)) : v;
            }
        }
        return new WaveletDenoise(ScaleAll(IdwtMultilevel(c, wavelet), s), given ?? Math.ScaleB(lam, s), Math.ScaleB(noise, s));
    }

    private const int DenoiseTop = 960; // WaveletDenoise's scaled top exponent (ADR 0747)

    private static void PastTheDoubles(double[] values)
    {
        foreach (double v in values)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("an approximation before the last level is past the doubles", nameof(values));
        }
    }

    private static (double[] H, double[] G) WaveletFilters(Wavelet wavelet)
    {
        // the orthonormal scaling filter h and the wavelet filter g_j = (-1)^j h_{L-1-j}
        double s2 = Math.Sqrt(2.0);
        double[] h;
        if (wavelet == Wavelet.Haar)
        {
            h = [1 / s2, 1 / s2];
        }
        else if (wavelet == Wavelet.Db2)
        {
            double s3 = Math.Sqrt(3.0);
            h = [(1 + s3) / (4 * s2), (3 + s3) / (4 * s2), (3 - s3) / (4 * s2), (1 - s3) / (4 * s2)];
        }
        else
        {
            throw new ArgumentException("wavelet must be Haar or Db2", nameof(wavelet));
        }
        double[] g = new double[h.Length];
        for (int j = 0; j < h.Length; j++)
            g[j] = j % 2 == 0 ? h[h.Length - 1 - j] : -h[h.Length - 1 - j];
        return (h, g);
    }

    private static void WaveletFinite(ReadOnlySpan<double> values, string name)
    {
        foreach (double v in values)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException($"{name} must be finite", name);
        }
    }

    private static int WaveletExponent(ReadOnlySpan<double> first, ReadOnlySpan<double> second)
    {
        // the power of 2 to scale by: up to a largest magnitude in [1, 2) below 1, exact; down by 1
        // from 2^1023, so every partial sum, at most sum |h| < 1.7 times it, fits; else 0, so no
        // sample loses digits to a large one (ADR 0740)
        double top = 0;
        foreach (double v in first)
            top = Math.Max(top, Math.Abs(v));
        foreach (double v in second)
            top = Math.Max(top, Math.Abs(v));
        int e = top > 0 ? Math.ILogB(top) : 0;
        return Math.Min(e, 0) + Math.Max(e - 1022, 0);
    }
}
