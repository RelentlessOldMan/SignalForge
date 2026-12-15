namespace SignalForge;

/// <summary>The wavelets of the discrete wavelet transform (conventions: Discrete wavelet
/// transform; ADR 0736).</summary>
public enum Wavelet
{
    /// <summary>Haar: scaling filter <c>(1, 1)/√2</c>.</summary>
    Haar,

    /// <summary>Daubechies 2: scaling filter <c>(1 + √3, 3 + √3, 3 − √3, 1 − √3)/(4√2)</c>.</summary>
    Db2,

    /// <summary>Daubechies 3: 6 taps from the spectral factorization (ADR 0756).</summary>
    Db3,

    /// <summary>Daubechies 4: 8 taps from the spectral factorization (ADR 0756).</summary>
    Db4,

    /// <summary>Daubechies 5: 10 taps from the spectral factorization (ADR 0756).</summary>
    Db5,

    /// <summary>Daubechies 6: 12 taps from the spectral factorization (ADR 0756).</summary>
    Db6,

    /// <summary>Daubechies 7: 14 taps from the spectral factorization (ADR 0756).</summary>
    Db7,

    /// <summary>Daubechies 8: 16 taps from the spectral factorization (ADR 0756).</summary>
    Db8,

    /// <summary>Daubechies 9: 18 taps from the spectral factorization (ADR 0756).</summary>
    Db9,

    /// <summary>Daubechies 10: 20 taps from the spectral factorization (ADR 0756).</summary>
    Db10,
}

/// <summary>The approximation and detail coefficients of one level of a discrete wavelet
/// transform (conventions: Discrete wavelet transform; ADR 0736).</summary>
/// <param name="Approximation">The scaling filter's coefficients, half as many as the samples.</param>
/// <param name="Detail">The wavelet filter's coefficients, half as many as the samples.</param>
public sealed record Dwt(double[] Approximation, double[] Detail);

/// <summary>One level of a two-dimensional discrete wavelet transform: low or high down the columns, then along
/// the rows (conventions: Two-dimensional discrete wavelet transform; ADR 0760).</summary>
/// <param name="Approximation">Low, low.</param>
/// <param name="Horizontal">High down the columns, low along the rows: horizontal edges.</param>
/// <param name="Vertical">Low down the columns, high along the rows: vertical edges.</param>
/// <param name="Diagonal">High, high.</param>
public sealed record Dwt2(double[][] Approximation, double[][] Horizontal, double[][] Vertical, double[][] Diagonal);

/// <summary>Several levels of a two-dimensional discrete wavelet transform (conventions: Multilevel
/// two-dimensional discrete wavelet transform; ADR 0761).</summary>
/// <param name="Approximation">The coarsest approximation.</param>
/// <param name="Horizontal">Each level's horizontal detail, coarsest first.</param>
/// <param name="Vertical">Each level's vertical detail, coarsest first.</param>
/// <param name="Diagonal">Each level's diagonal detail, coarsest first.</param>
public sealed record Dwt2Multilevel(double[][] Approximation, double[][][] Horizontal, double[][][] Vertical,
    double[][][] Diagonal);

/// <summary>Several levels of a two-dimensional stationary wavelet transform, every array the samples' shape
/// (conventions: Two-dimensional stationary wavelet transform; ADR 0762).</summary>
/// <param name="Approximation">The coarsest approximation.</param>
/// <param name="Horizontal">Each level's horizontal detail, coarsest first.</param>
/// <param name="Vertical">Each level's vertical detail, coarsest first.</param>
/// <param name="Diagonal">Each level's diagonal detail, coarsest first.</param>
public sealed record Swt2(double[][] Approximation, double[][][] Horizontal, double[][][] Vertical,
    double[][][] Diagonal);

/// <summary>How <see cref="Dsp.WaveletDenoise"/> shrinks a detail coefficient (conventions: Wavelet
/// denoising; ADR 0744).</summary>
public enum ThresholdMode
{
    /// <summary>0 where <c>|c| ≤ λ</c>, else <c>c − λ·sign(c)</c>.</summary>
    Soft,

    /// <summary>0 where <c>|c| ≤ λ</c>, else <c>c</c>.</summary>
    Hard,
}

/// <summary>The order of the nodes of <see cref="Dsp.Wpt"/> (conventions: Wavelet packet transform;
/// ADR 0759).</summary>
public enum PacketOrder
{
    /// <summary>Node <c>n</c>'s bits from the top are its path, 0 the approximation and 1 the detail.</summary>
    Natural,

    /// <summary>Position <c>p</c> holds natural node <c>p XOR (p >> 1)</c>: the bands from low to high.</summary>
    Frequency,
}

/// <summary>Denoised samples, the threshold used and the noise level estimated from the finest
/// detail (conventions: Wavelet denoising; ADR 0744).</summary>
/// <param name="Samples">The denoised samples.</param>
/// <param name="Threshold">The threshold the details were shrunk by; infinite where past the doubles.</param>
/// <param name="Noise">The noise level, <c>κ·median(|d_1|)</c>; infinite where past the doubles.</param>
public sealed record WaveletDenoise(double[] Samples, double Threshold, double Noise);

/// <summary>Denoised two-dimensional samples, the threshold used and the noise level estimated from the finest
/// diagonal detail (conventions: Two-dimensional wavelet denoising; ADR 0763).</summary>
/// <param name="Samples">The denoised samples.</param>
/// <param name="Threshold">The threshold the details were shrunk by; infinite where past the doubles.</param>
/// <param name="Noise">The noise level, <c>κ·median(|d_1|)</c> over the finest diagonal detail; infinite where past
/// the doubles.</param>
public sealed record WaveletDenoise2(double[][] Samples, double Threshold, double Noise);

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
                PastTheDoubles(a, nameof(samples));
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
                PastTheDoubles(a, nameof(coefficients));
            a = Idwt(a, ScaleAll(coefficients[i], -s), wavelet);
        }
        return ScaleAll(a, s);
    }

    /// <summary><paramref name="levels"/> levels of the stationary (undecimated) wavelet transform, periodic,
    /// <c>[a_L, d_L, d_{L−1}, …, d_1]</c>, each as long as the samples: <c>a_0</c> the samples, level <c>l</c>
    /// <c>a_l[k] = Σ h_j a_{l−1}[(k + 2^(l−1) j) mod N]</c> and <c>d_l</c> likewise with <c>g</c>, scaled as
    /// <see cref="DwtMultilevel"/> (conventions: Stationary wavelet transform; ADR 0757).</summary>
    /// <param name="samples">Real, finite samples, a nonzero number divisible by <c>2^levels</c>.</param>
    /// <param name="wavelet">The wavelet.</param>
    /// <param name="levels">The number of levels, at least 1.</param>
    /// <returns>The <c>levels + 1</c> coefficient arrays, each as long as the samples.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or an approximation before the last level is
    /// past the doubles.</exception>
    public static double[][] Swt(ReadOnlySpan<double> samples, Wavelet wavelet, int levels)
    {
        (double[] h, double[] g) = WaveletFilters(wavelet);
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
                PastTheDoubles(a, nameof(samples));
            (a, double[] d) = SwtStep(a, h, g, 1 << level);
            c[levels - level] = ScaleAll(d, s);
        }
        c[0] = ScaleAll(a, s);
        return c;
    }

    /// <summary>The samples whose <see cref="Swt"/> is <paramref name="coefficients"/>: from
    /// <c>a = coefficients[0]</c>, for each later array <c>d</c> at level <c>l</c> (the first <c>L</c>, the last 1),
    /// <c>a[i] = Σ (h_j/2) a[(i − 2^(l−1) j) mod N] + (g_j/2) d[(i − 2^(l−1) j) mod N]</c>, scaled as
    /// <see cref="IdwtMultilevel"/> (conventions: Stationary wavelet transform; ADR 0757).</summary>
    /// <param name="coefficients">At least two real, finite arrays of the same nonzero length, divisible by
    /// <c>2^L</c> for <c>L</c> one less than their count.</param>
    /// <param name="wavelet">The wavelet.</param>
    /// <returns>The samples, as many as each array's length.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or an approximation before the last level is
    /// past the doubles.</exception>
    public static double[] Iswt(IReadOnlyList<double[]> coefficients, Wavelet wavelet)
    {
        (double[] h, double[] g) = WaveletFilters(wavelet);
        ArgumentNullException.ThrowIfNull(coefficients);
        if (coefficients.Count < 2)
            throw new ArgumentException("coefficients must hold at least two arrays", nameof(coefficients));
        for (int i = 0; i < coefficients.Count; i++)
        {
            if (coefficients[i] is null)
                throw new ArgumentNullException(nameof(coefficients), "coefficients must not hold null");
            WaveletFinite(coefficients[i], nameof(coefficients));
        }
        int n = coefficients[0].Length;
        for (int i = 0; i < coefficients.Count; i++)
        {
            if (n == 0 || coefficients[i].Length != n)
                throw new ArgumentException("the coefficient arrays must have the same nonzero length", nameof(coefficients));
        }
        int levels = coefficients.Count - 1;
        if (levels >= 31 || n % (1 << levels) != 0)
            throw new ArgumentException("the arrays' length must be divisible by 2^levels", nameof(coefficients));
        int s = MultilevelExponent(coefficients);
        double[] a = ScaleAll(coefficients[0], -s);
        for (int i = 1; i < coefficients.Count; i++)
        {
            if (i > 1)
                PastTheDoubles(a, nameof(coefficients));
            a = IswtStep(a, ScaleAll(coefficients[i], -s), h, g, 1 << (levels - i));
        }
        return ScaleAll(a, s);
    }

    /// <summary><paramref name="levels"/> levels of the wavelet packet transform, periodic: every node, approximation
    /// and detail alike, split by <see cref="Dwt"/>, giving <c>2^levels</c> arrays of <c>N/2^levels</c> coefficients.
    /// Natural order: node <c>n</c>'s bits from the top are its path, 0 the approximation and 1 the detail;
    /// frequency order: position <c>p</c> holds natural node <c>p XOR (p >> 1)</c>, the bands from low to high.
    /// Scaled as <see cref="DwtMultilevel"/> (conventions: Wavelet packet transform; ADR 0759).</summary>
    /// <param name="samples">Real, finite samples, a nonzero number divisible by <c>2^levels</c>.</param>
    /// <param name="wavelet">The wavelet.</param>
    /// <param name="levels">The number of levels, at least 1.</param>
    /// <param name="order">The order of the nodes.</param>
    /// <returns>The <c>2^levels</c> nodes.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or a node before the last level is past
    /// the doubles.</exception>
    public static double[][] Wpt(ReadOnlySpan<double> samples, Wavelet wavelet, int levels,
        PacketOrder order = PacketOrder.Natural)
    {
        WaveletFilters(wavelet);
        WaveletFinite(samples, nameof(samples));
        ArgumentOutOfRangeException.ThrowIfLessThan(levels, 1);
        if (samples.IsEmpty || levels >= 31 || samples.Length % (1 << levels) != 0)
            throw new ArgumentException("samples must have a nonzero length divisible by 2^levels", nameof(samples));
        bool frequency = IsFrequencyOrder(order);
        int s = MultilevelExponent([samples.ToArray()]);
        List<double[]> nodes = [ScaleAll(samples.ToArray(), -s)];
        for (int level = 0; level < levels; level++)
        {
            List<double[]> split = new(2 * nodes.Count);
            foreach (double[] v in nodes)
            {
                if (level > 0)
                    PastTheDoubles(v, nameof(samples));
                Dwt t = Dwt(v, wavelet);
                split.Add(t.Approximation);
                split.Add(t.Detail);
            }
            nodes = split;
        }
        double[][] c = new double[nodes.Count][];
        for (int p = 0; p < c.Length; p++)
            c[p] = ScaleAll(nodes[frequency ? p ^ (p >> 1) : p], s);
        return c;
    }

    /// <summary>The samples whose <see cref="Wpt"/> is <paramref name="coefficients"/>: pairs of neighbouring nodes in
    /// natural order joined by <see cref="Idwt"/> until one remains, scaled as <see cref="IdwtMultilevel"/>
    /// (conventions: Wavelet packet transform; ADR 0759).</summary>
    /// <param name="coefficients">A power of 2 real, finite arrays, at least two, of the same nonzero length.</param>
    /// <param name="wavelet">The wavelet.</param>
    /// <param name="order">The order of the nodes.</param>
    /// <returns>The samples.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or a node before the last level is past
    /// the doubles.</exception>
    public static double[] Iwpt(IReadOnlyList<double[]> coefficients, Wavelet wavelet,
        PacketOrder order = PacketOrder.Natural)
    {
        WaveletFilters(wavelet);
        ArgumentNullException.ThrowIfNull(coefficients);
        int count = coefficients.Count;
        if (count < 2 || (count & (count - 1)) != 0)
            throw new ArgumentException("coefficients must hold a power of 2 arrays, at least two", nameof(coefficients));
        for (int i = 0; i < count; i++)
        {
            if (coefficients[i] is null)
                throw new ArgumentNullException(nameof(coefficients), "coefficients must not hold null");
            WaveletFinite(coefficients[i], nameof(coefficients));
        }
        int n = coefficients[0].Length;
        for (int i = 0; i < count; i++)
        {
            if (n == 0 || coefficients[i].Length != n)
                throw new ArgumentException("the coefficient arrays must have the same nonzero length", nameof(coefficients));
        }
        bool frequency = IsFrequencyOrder(order);
        int s = MultilevelExponent(coefficients);
        double[][] nodes = new double[count][];
        for (int p = 0; p < count; p++)
            nodes[frequency ? p ^ (p >> 1) : p] = ScaleAll(coefficients[p], -s);
        for (bool first = true; nodes.Length > 1; first = false)
        {
            if (!first)
            {
                foreach (double[] v in nodes)
                    PastTheDoubles(v, nameof(coefficients));
            }
            double[][] joined = new double[nodes.Length / 2][];
            for (int i = 0; i < joined.Length; i++)
                joined[i] = Idwt(nodes[2 * i], nodes[(2 * i) + 1], wavelet);
            nodes = joined;
        }
        return ScaleAll(nodes[0], s);
    }

    /// <summary>One level of the two-dimensional orthonormal discrete wavelet transform, periodic and separable:
    /// <see cref="Dwt(ReadOnlySpan{double}, Wavelet)"/>'s sums along each row, then down each column, on the samples
    /// scaled once by a power of 2, their largest magnitude below <c>2^1021</c> and, below 1, into <c>[1, 2)</c>
    /// (conventions: Two-dimensional discrete wavelet transform; ADR 0760).</summary>
    /// <param name="samples">Real, finite samples, a rectangular array of rows, an even nonzero number of rows and of
    /// columns.</param>
    /// <param name="wavelet">The wavelet.</param>
    /// <returns>The approximation and the horizontal, vertical and diagonal details.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Dwt2 Dwt2(IReadOnlyList<double[]> samples, Wavelet wavelet)
    {
        (double[] h, double[] g) = WaveletFilters(wavelet);
        double[][] x = Matrix(samples, nameof(samples));
        int rows = x.Length, cols = x[0].Length;
        if (rows % 2 != 0 || cols % 2 != 0)
            throw new ArgumentException("samples must have an even number of rows and of columns", nameof(samples));
        int s = Exponent2D(x);
        double[][] scaled = new double[cols][];
        for (int c = 0; c < cols; c++)
        {
            scaled[c] = new double[rows];
            for (int r = 0; r < rows; r++)
                scaled[c][r] = Math.ScaleB(x[r][c], -s);
        }
        (double[][] lo, double[][] hi) = DwtAxis(scaled, h, g);
        (double[][] aa, double[][] ha) = DwtAxis(Transpose(lo), h, g);
        (double[][] av, double[][] hd) = DwtAxis(Transpose(hi), h, g);
        return new Dwt2(ScaleRows(aa, s), ScaleRows(ha, s), ScaleRows(av, s), ScaleRows(hd, s));
    }

    /// <summary>The samples whose <see cref="Dwt2(IReadOnlyList{double[]}, Wavelet)"/> is the four arrays:
    /// <see cref="Idwt"/>'s sums down each column, then along each row, scaled as
    /// <see cref="Dwt2(IReadOnlyList{double[]}, Wavelet)"/> (conventions: Two-dimensional discrete wavelet transform;
    /// ADR 0760).</summary>
    /// <param name="approximation">The approximation, a rectangular array of real, finite rows, not empty.</param>
    /// <param name="horizontal">The horizontal detail, the same shape.</param>
    /// <param name="vertical">The vertical detail, the same shape.</param>
    /// <param name="diagonal">The diagonal detail, the same shape.</param>
    /// <param name="wavelet">The wavelet.</param>
    /// <returns>The samples, twice as many rows and columns.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[][] Idwt2(IReadOnlyList<double[]> approximation, IReadOnlyList<double[]> horizontal,
        IReadOnlyList<double[]> vertical, IReadOnlyList<double[]> diagonal, Wavelet wavelet)
    {
        (double[] h, double[] g) = WaveletFilters(wavelet);
        double[][][] c =
        [
            Matrix(approximation, nameof(approximation)),
            Matrix(horizontal, nameof(horizontal)),
            Matrix(vertical, nameof(vertical)),
            Matrix(diagonal, nameof(diagonal)),
        ];
        foreach (double[][] m in c)
        {
            if (m.Length != c[0].Length || m[0].Length != c[0][0].Length)
                throw new ArgumentException("the four coefficient arrays must have the same shape", nameof(horizontal));
        }
        if (c[0].Length > Array.MaxLength / 2 || c[0][0].Length > Array.MaxLength / 2)
            throw new ArgumentException("approximation is too large: the samples would not fit in an array", nameof(approximation));
        int s = Exponent2D(c);
        double[][] lo = IdwtAxis(ScaleRows(c[0], -s), ScaleRows(c[1], -s), h, g);
        double[][] hi = IdwtAxis(ScaleRows(c[2], -s), ScaleRows(c[3], -s), h, g);
        return ScaleRows(Transpose(IdwtAxis(Transpose(lo), Transpose(hi), h, g)), s);
    }

    /// <summary><paramref name="levels"/> levels of <see cref="Dwt2(IReadOnlyList{double[]}, Wavelet)"/>, each on the
    /// last level's approximation, the details coarsest first, on samples below 1 scaled by a power of 2 so no level
    /// rounds to the subnormals (conventions: Multilevel two-dimensional discrete wavelet transform; ADR 0761).</summary>
    /// <param name="samples">Real, finite samples, a rectangular array of rows, a nonzero number of rows and of columns
    /// divisible by <c>2^levels</c>.</param>
    /// <param name="wavelet">The wavelet.</param>
    /// <param name="levels">The number of levels, at least 1.</param>
    /// <returns>The coarsest approximation and each level's details, coarsest first.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or an approximation before the last level
    /// is past the doubles.</exception>
    public static Dwt2Multilevel Dwt2Multilevel(IReadOnlyList<double[]> samples, Wavelet wavelet, int levels)
    {
        _ = WaveletFilters(wavelet);
        double[][] x = Matrix(samples, nameof(samples));
        if (levels < 1)
            throw new ArgumentOutOfRangeException(nameof(levels), levels, "levels must be at least 1");
        if (levels >= 31 || x.Length % (1 << levels) != 0 || x[0].Length % (1 << levels) != 0)
            throw new ArgumentException("samples must have a number of rows and of columns divisible by 2^levels", nameof(samples));
        int s = MultilevelExponent(x);
        double[][] a = ScaleRows(x, -s);
        Dwt2[] details = new Dwt2[levels];
        for (int level = 0; level < levels; level++)
        {
            if (level > 0)
            {
                foreach (double[] row in a)
                    PastTheDoubles(row, nameof(samples));
            }
            Dwt2 t = Dwt2(a, wavelet);
            a = t.Approximation;
            details[levels - 1 - level] = t;
        }
        return new Dwt2Multilevel(ScaleRows(a, s), [.. details.Select(t => ScaleRows(t.Horizontal, s))],
            [.. details.Select(t => ScaleRows(t.Vertical, s))], [.. details.Select(t => ScaleRows(t.Diagonal, s))]);
    }

    /// <summary>The samples whose <see cref="Dwt2Multilevel(IReadOnlyList{double[]}, Wavelet, int)"/> is the arrays:
    /// from <c>a = approximation</c>, <c>a = Idwt2(a, h, v, d)</c> for each level's details in turn, coarsest first,
    /// scaled as <see cref="Dwt2Multilevel(IReadOnlyList{double[]}, Wavelet, int)"/> (conventions: Multilevel
    /// two-dimensional discrete wavelet transform; ADR 0761).</summary>
    /// <param name="approximation">The coarsest approximation, a rectangular array of real, finite rows, not
    /// empty.</param>
    /// <param name="horizontal">The horizontal details, coarsest first, level <c>i</c> (from 0) the approximation's
    /// shape times <c>2^i</c>.</param>
    /// <param name="vertical">The vertical details, the same count and shapes.</param>
    /// <param name="diagonal">The diagonal details, the same count and shapes.</param>
    /// <param name="wavelet">The wavelet.</param>
    /// <returns>The samples.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or an approximation before the last level
    /// is past the doubles.</exception>
    public static double[][] Idwt2Multilevel(IReadOnlyList<double[]> approximation,
        IReadOnlyList<IReadOnlyList<double[]>> horizontal, IReadOnlyList<IReadOnlyList<double[]>> vertical,
        IReadOnlyList<IReadOnlyList<double[]>> diagonal, Wavelet wavelet)
    {
        _ = WaveletFilters(wavelet);
        double[][] a0 = Matrix(approximation, nameof(approximation));
        ArgumentNullException.ThrowIfNull(horizontal);
        ArgumentNullException.ThrowIfNull(vertical);
        ArgumentNullException.ThrowIfNull(diagonal);
        if (horizontal.Count == 0 || vertical.Count != horizontal.Count || diagonal.Count != horizontal.Count)
            throw new ArgumentException("horizontal, vertical and diagonal must hold the same nonzero count", nameof(horizontal));
        int count = horizontal.Count;
        if (count >= 31 || a0.Length > (Array.MaxLength >> count) || a0[0].Length > (Array.MaxLength >> count))
            throw new ArgumentException("approximation is too large: the samples would not fit in an array", nameof(approximation));
        double[][][] hs = new double[count][][], vs = new double[count][][], ds = new double[count][][];
        List<double[]> all = [.. a0];
        for (int i = 0; i < count; i++)
        {
            hs[i] = Matrix(horizontal[i], nameof(horizontal));
            vs[i] = Matrix(vertical[i], nameof(vertical));
            ds[i] = Matrix(diagonal[i], nameof(diagonal));
            foreach (double[][] m in (double[][][])[hs[i], vs[i], ds[i]])
            {
                if (m.Length != a0.Length << i || m[0].Length != a0[0].Length << i)
                    throw new ArgumentException("each level's details must be the approximation's shape times 2^level", nameof(horizontal));
                all.AddRange(m);
            }
        }
        int s = MultilevelExponent(all);
        double[][] a = ScaleRows(a0, -s);
        for (int i = 0; i < count; i++)
        {
            if (i > 0)
            {
                foreach (double[] row in a)
                    PastTheDoubles(row, nameof(approximation));
            }
            a = Idwt2(a, ScaleRows(hs[i], -s), ScaleRows(vs[i], -s), ScaleRows(ds[i], -s), wavelet);
        }
        return ScaleRows(a, s);
    }

    private static double[][] Matrix(IReadOnlyList<double[]> values, string name)
    {
        ArgumentNullException.ThrowIfNull(values, name);
        if (values.Count == 0)
            throw new ArgumentException($"{name} must not be empty", name);
        for (int r = 0; r < values.Count; r++)
        {
            if (values[r] is null)
                throw new ArgumentNullException(name, $"{name} must not hold null");
            if (values[r].Length != values[0].Length)
                throw new ArgumentException($"{name} must be a rectangular array of rows", name);
        }
        if (values[0].Length == 0)
            throw new ArgumentException($"{name} must not be empty", name);
        double[][] m = new double[values.Count][];
        for (int r = 0; r < m.Length; r++)
        {
            WaveletFinite(values[r], name);
            m[r] = (double[])values[r].Clone();
        }
        return m;
    }

    /// <summary><paramref name="levels"/> levels of the two-dimensional stationary (undecimated) wavelet transform,
    /// periodic and separable: at level <c>l</c> <see cref="Swt"/>'s sums with the taps <c>2^(l−1)</c> apart along each
    /// row of the last approximation, then down each column; every array the samples' shape, the details coarsest
    /// first; each level scaled as <see cref="Dwt2(IReadOnlyList{double[]}, Wavelet)"/> and the whole as
    /// <see cref="DwtMultilevel"/> (conventions: Two-dimensional stationary wavelet transform; ADR 0762).</summary>
    /// <param name="samples">Real, finite samples, a rectangular array of rows, a nonzero number of rows and of columns
    /// divisible by <c>2^levels</c>.</param>
    /// <param name="wavelet">The wavelet.</param>
    /// <param name="levels">The number of levels, at least 1.</param>
    /// <returns>The coarsest approximation and each level's details, coarsest first.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or an approximation before the last level
    /// is past the doubles.</exception>
    public static Swt2 Swt2(IReadOnlyList<double[]> samples, Wavelet wavelet, int levels)
    {
        (double[] h, double[] g) = WaveletFilters(wavelet);
        double[][] x = Matrix(samples, nameof(samples));
        if (levels < 1)
            throw new ArgumentOutOfRangeException(nameof(levels), levels, "levels must be at least 1");
        if (levels >= 31 || x.Length % (1 << levels) != 0 || x[0].Length % (1 << levels) != 0)
            throw new ArgumentException("samples must have a number of rows and of columns divisible by 2^levels", nameof(samples));
        int s = MultilevelExponent(x);
        double[][] a = ScaleRows(x, -s);
        double[][][] hs = new double[levels][][], vs = new double[levels][][], ds = new double[levels][][];
        for (int level = 0; level < levels; level++)
        {
            if (level > 0)
            {
                foreach (double[] row in a)
                    PastTheDoubles(row, nameof(samples));
            }
            (a, double[][] ha, double[][] av, double[][] hd) = Swt2Step(a, h, g, 1 << level);
            hs[levels - 1 - level] = ScaleRows(ha, s);
            vs[levels - 1 - level] = ScaleRows(av, s);
            ds[levels - 1 - level] = ScaleRows(hd, s);
        }
        return new Swt2(ScaleRows(a, s), hs, vs, ds);
    }

    /// <summary>The samples whose <see cref="Swt2(IReadOnlyList{double[]}, Wavelet, int)"/> is the arrays: from
    /// <c>a = approximation</c>, for each level's details in turn, coarsest first, <see cref="Iswt"/>'s sums down each
    /// column, then along each row; each level scaled as <see cref="Idwt2"/> and the whole as
    /// <see cref="IdwtMultilevel"/> (conventions: Two-dimensional stationary wavelet transform; ADR 0762).</summary>
    /// <param name="approximation">The coarsest approximation, a rectangular array of real, finite rows, not empty,
    /// the number of rows and of columns divisible by <c>2^L</c> for <c>L</c> the number of levels.</param>
    /// <param name="horizontal">The horizontal details, coarsest first, each the approximation's shape.</param>
    /// <param name="vertical">The vertical details, the same count and shape.</param>
    /// <param name="diagonal">The diagonal details, the same count and shape.</param>
    /// <param name="wavelet">The wavelet.</param>
    /// <returns>The samples, the approximation's shape.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or an approximation before the last level
    /// is past the doubles.</exception>
    public static double[][] Iswt2(IReadOnlyList<double[]> approximation,
        IReadOnlyList<IReadOnlyList<double[]>> horizontal, IReadOnlyList<IReadOnlyList<double[]>> vertical,
        IReadOnlyList<IReadOnlyList<double[]>> diagonal, Wavelet wavelet)
    {
        (double[] h, double[] g) = WaveletFilters(wavelet);
        double[][] a0 = Matrix(approximation, nameof(approximation));
        ArgumentNullException.ThrowIfNull(horizontal);
        ArgumentNullException.ThrowIfNull(vertical);
        ArgumentNullException.ThrowIfNull(diagonal);
        if (horizontal.Count == 0 || vertical.Count != horizontal.Count || diagonal.Count != horizontal.Count)
            throw new ArgumentException("horizontal, vertical and diagonal must hold the same nonzero count", nameof(horizontal));
        int levels = horizontal.Count;
        double[][][] hs = new double[levels][][], vs = new double[levels][][], ds = new double[levels][][];
        List<double[]> all = [.. a0];
        for (int i = 0; i < levels; i++)
        {
            hs[i] = Matrix(horizontal[i], nameof(horizontal));
            vs[i] = Matrix(vertical[i], nameof(vertical));
            ds[i] = Matrix(diagonal[i], nameof(diagonal));
            foreach (double[][] m in (double[][][])[hs[i], vs[i], ds[i]])
            {
                if (m.Length != a0.Length || m[0].Length != a0[0].Length)
                    throw new ArgumentException("every coefficient array must have the approximation's shape", nameof(horizontal));
                all.AddRange(m);
            }
        }
        if (levels >= 31 || a0.Length % (1 << levels) != 0 || a0[0].Length % (1 << levels) != 0)
            throw new ArgumentException("the arrays' rows and columns must be divisible by 2^levels", nameof(approximation));
        int s = MultilevelExponent(all);
        double[][] a = ScaleRows(a0, -s);
        for (int i = 0; i < levels; i++)
        {
            if (i > 0)
            {
                foreach (double[] row in a)
                    PastTheDoubles(row, nameof(approximation));
            }
            a = Iswt2Step(a, ScaleRows(hs[i], -s), ScaleRows(vs[i], -s), ScaleRows(ds[i], -s), h, g, 1 << (levels - 1 - i));
        }
        return ScaleRows(a, s);
    }

    private static (double[][] A, double[][] H, double[][] V, double[][] D) Swt2Step(double[][] x, double[] h,
        double[] g, int step)
    {
        // along each row, then down each column, scaled as Dwt2 (ADR 0760)
        int s = Exponent2D(x);
        (double[][] lo, double[][] hi) = SwtAxis(Transpose(ScaleRows(x, -s)), h, g, step);
        (double[][] aa, double[][] ha) = SwtAxis(Transpose(lo), h, g, step);
        (double[][] av, double[][] hd) = SwtAxis(Transpose(hi), h, g, step);
        return (ScaleRows(aa, s), ScaleRows(ha, s), ScaleRows(av, s), ScaleRows(hd, s));
    }

    private static double[][] Iswt2Step(double[][] aa, double[][] ha, double[][] av, double[][] hd, double[] h,
        double[] g, int step)
    {
        // down each column, then along each row, scaled as Idwt2; the halved taps sum to sum |h|
        int s = Exponent2D(aa, ha, av, hd);
        double[][] lo = IswtAxis(ScaleRows(aa, -s), ScaleRows(ha, -s), h, g, step);
        double[][] hi = IswtAxis(ScaleRows(av, -s), ScaleRows(hd, -s), h, g, step);
        return ScaleRows(Transpose(IswtAxis(Transpose(lo), Transpose(hi), h, g, step)), s);
    }

    private static (double[][] A, double[][] D) SwtAxis(double[][] x, double[] h, double[] g, int step)
    {
        // Swt's sums along axis 0, every column at once
        int n = x.Length, cols = x[0].Length;
        double[][] a = new double[n][], d = new double[n][];
        for (int k = 0; k < n; k++)
        {
            a[k] = new double[cols];
            d[k] = new double[cols];
        }
        for (int j = 0; j < h.Length; j++)
        {
            int shift = (int)((long)step * j % n);
            for (int k = 0; k < n; k++)
            {
                double[] v = x[(k + shift) % n];
                for (int c = 0; c < cols; c++)
                {
                    a[k][c] += h[j] * v[c];
                    d[k][c] += g[j] * v[c];
                }
            }
        }
        return (a, d);
    }

    private static double[][] IswtAxis(double[][] a, double[][] d, double[] h, double[] g, int step)
    {
        // Iswt's sums along axis 0, every column at once, the taps halved
        int n = a.Length, cols = a[0].Length;
        double[][] y = new double[n][];
        for (int k = 0; k < n; k++)
            y[k] = new double[cols];
        for (int j = 0; j < h.Length; j++)
        {
            int back = n - (int)((long)step * j % n);
            double hj = 0.5 * h[j], gj = 0.5 * g[j];
            for (int k = 0; k < n; k++)
            {
                int i = (k + back) % n;
                for (int c = 0; c < cols; c++)
                    y[k][c] += (hj * a[i][c]) + (gj * d[i][c]);
            }
        }
        return y;
    }

    private static int Exponent2D(params double[][][] arrays)
    {
        // the power of 2 to scale by: up to a largest magnitude in [1, 2) below 1, exact; down to below 2^1021
        // above, so neither pass's partial sums, at most (sum |h|)^2 < 6.4 times the top, leave the doubles
        // (ADR 0760)
        double top = 0;
        foreach (double[][] m in arrays)
        {
            foreach (double[] row in m)
            {
                foreach (double v in row)
                    top = Math.Max(top, Math.Abs(v));
            }
        }
        int e = top > 0 ? Math.ILogB(top) : 0;
        return Math.Min(e, 0) + Math.Max(e - 1020, 0);
    }

    private static (double[][] A, double[][] D) DwtAxis(double[][] x, double[] h, double[] g)
    {
        // dwt's sums along axis 0, every column at once
        int n = x.Length, cols = x[0].Length;
        double[][] a = new double[n / 2][], d = new double[n / 2][];
        for (int k = 0; k < n / 2; k++)
        {
            a[k] = new double[cols];
            d[k] = new double[cols];
        }
        for (int j = 0; j < h.Length; j++)
        {
            for (int k = 0; k < n / 2; k++)
            {
                double[] v = x[((2 * k) + j) % n];
                for (int c = 0; c < cols; c++)
                {
                    a[k][c] += h[j] * v[c];
                    d[k][c] += g[j] * v[c];
                }
            }
        }
        return (a, d);
    }

    private static double[][] IdwtAxis(double[][] a, double[][] d, double[] h, double[] g)
    {
        // idwt's sums along axis 0, every column at once
        int half = a.Length, n = 2 * half, cols = a[0].Length;
        double[][] y = new double[n][];
        for (int i = 0; i < n; i++)
            y[i] = new double[cols];
        for (int j = 0; j < h.Length; j++)
        {
            for (int k = 0; k < half; k++)
            {
                double[] row = y[((2 * k) + j) % n];
                for (int c = 0; c < cols; c++)
                    row[c] += (h[j] * a[k][c]) + (g[j] * d[k][c]);
            }
        }
        return y;
    }

    private static double[][] Transpose(double[][] m)
    {
        double[][] t = new double[m[0].Length][];
        for (int c = 0; c < t.Length; c++)
        {
            t[c] = new double[m.Length];
            for (int r = 0; r < m.Length; r++)
                t[c][r] = m[r][c];
        }
        return t;
    }

    private static double[][] ScaleRows(double[][] m, int e)
    {
        double[][] t = new double[m.Length][];
        for (int r = 0; r < m.Length; r++)
            t[r] = ScaleAll(m[r], e);
        return t;
    }

    private static bool IsFrequencyOrder(PacketOrder order) => order switch
    {
        PacketOrder.Natural => false,
        PacketOrder.Frequency => true,
        _ => throw new ArgumentException("order must be Natural or Frequency", nameof(order)),
    };

    private static (double[] A, double[] D) SwtStep(double[] x, double[] h, double[] g, int step)
    {
        // a_k = sum h_j x[(k + step j) mod N], d_k likewise with g, scaled as Dwt (ADRs 0740, 0757)
        int n = x.Length;
        int e = WaveletExponent(x, []);
        double[] xs = ScaleAll(x, -e);
        double[] a = new double[n];
        double[] d = new double[n];
        for (int j = 0; j < h.Length; j++)
        {
            int shift = (int)((long)step * j % n);
            for (int k = 0; k < n; k++)
            {
                double v = xs[(k + shift) % n];
                a[k] += h[j] * v;
                d[k] += g[j] * v;
            }
        }
        return (ScaleAll(a, e), ScaleAll(d, e));
    }

    private static double[] IswtStep(double[] a, double[] d, double[] h, double[] g, int step)
    {
        // the transpose with every tap halved: x_i = sum (h_j/2) a[(i - step j) mod N]
        // + (g_j/2) d[(i - step j) mod N]; the halved taps are exact, and their sum |h|/2 + |g|/2 is
        // sum |h|, so Dwt's scaling bounds the partial sums as in Idwt (ADR 0757)
        int n = a.Length;
        int e = WaveletExponent(a, d);
        double[] sa = ScaleAll(a, -e);
        double[] sd = ScaleAll(d, -e);
        double[] y = new double[n];
        for (int j = 0; j < h.Length; j++)
        {
            int back = n - (int)((long)step * j % n);
            double hj = 0.5 * h[j], gj = 0.5 * g[j];
            for (int k = 0; k < n; k++)
            {
                int i = (k + back) % n;
                y[k] += (hj * sa[i]) + (gj * sd[i]);
            }
        }
        return ScaleAll(y, e);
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
    /// threshold, the approximation kept, then <see cref="IdwtMultilevel"/>; with <paramref name="stationary"/>,
    /// <see cref="Swt"/> and <see cref="Iswt"/> instead, translation-invariant (ADR 0758). The noise is
    /// <c>κ·median(|d_1|)</c>, <c>κ = 1/Φ⁻¹(3/4)</c>; the threshold, unless given,
    /// <c>noise·√(2 ln N)</c>; all on the samples scaled by the power of 2 that puts their largest magnitude in
    /// <c>[2^960, 2^961)</c>,
    /// scaled back once; a denoised sample past the doubles is infinite (conventions: Wavelet denoising;
    /// ADRs 0744, 0745, 0747, 0749 and 0758).</summary>
    /// <param name="samples">Real, finite samples, a nonzero number divisible by <c>2^levels</c>.</param>
    /// <param name="wavelet">The wavelet.</param>
    /// <param name="levels">The number of levels, at least 1.</param>
    /// <param name="threshold">The threshold, finite and at least 0; null for the universal threshold.</param>
    /// <param name="mode">Soft or hard shrinkage.</param>
    /// <param name="stationary">Whether to shrink the stationary wavelet transform rather than the decimated one.</param>
    /// <returns>The denoised samples, the threshold and the noise level.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static WaveletDenoise WaveletDenoise(ReadOnlySpan<double> samples, Wavelet wavelet, int levels,
        double? threshold = null, ThresholdMode mode = ThresholdMode.Soft, bool stationary = false)
    {
        WaveletFinite(samples, nameof(samples));
        // on the samples scaled so their largest magnitude is in [2^960, 2^961): no coefficient, at most √N times
        // it, nor the median or threshold, leaves the doubles, and a sample 2^1982 below the top is still normal;
        // scaled back once (ADRs 0745 and 0747)
        int s = DenoiseExponent(samples);
        // every Swt coefficient is a Dwt coefficient of a shifted input, so the bound holds (ADR 0758)
        double[] scaled = ScaleAll(samples.ToArray(), -s);
        double[][] c = stationary ? Swt(scaled, wavelet, levels) : DwtMultilevel(scaled, wavelet, levels);
        (double lam, double noise) = DenoiseThreshold([c[^1]], samples.Length, threshold, mode, s);
        for (int i = 1; i < c.Length; i++)
            Shrink(c[i], lam, mode);
        double[] y = stationary ? Iswt(c, wavelet) : IdwtMultilevel(c, wavelet);
        return new WaveletDenoise(ScaleAll(y, s), threshold is null ? Math.ScaleB(lam, s) : threshold.Value + 0.0,
            Math.ScaleB(noise, s));
    }

    /// <summary>Two-dimensional wavelet shrinkage: <see cref="Dwt2Multilevel(IReadOnlyList{double[]}, Wavelet, int)"/>,
    /// every horizontal, vertical and diagonal detail coefficient shrunk by the threshold, the approximation kept,
    /// then <see cref="Idwt2Multilevel"/>; with <paramref name="stationary"/>, <see cref="Swt2(IReadOnlyList{double[]}, Wavelet, int)"/>
    /// and <see cref="Iswt2"/>. The noise is <c>κ·median(|d_1|)</c> over the finest diagonal detail; the threshold,
    /// unless given, <c>noise·√(2 ln N)</c>, <c>N</c> the number of samples; scaled as <see cref="WaveletDenoise"/>
    /// (conventions: Two-dimensional wavelet denoising; ADR 0763).</summary>
    /// <param name="samples">A rectangular array of real, finite rows, not empty, its numbers of rows and of columns
    /// divisible by <c>2^levels</c>.</param>
    /// <param name="wavelet">The wavelet.</param>
    /// <param name="levels">The number of levels, at least 1.</param>
    /// <param name="threshold">The threshold, finite and at least 0; null for the universal threshold.</param>
    /// <param name="mode">Soft or hard shrinkage.</param>
    /// <param name="stationary">Whether to shrink the stationary wavelet transform rather than the decimated one.</param>
    /// <returns>The denoised samples, the threshold and the noise level.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static WaveletDenoise2 WaveletDenoise2(IReadOnlyList<double[]> samples, Wavelet wavelet, int levels,
        double? threshold = null, ThresholdMode mode = ThresholdMode.Soft, bool stationary = false)
    {
        _ = WaveletFilters(wavelet);
        double[][] x = Matrix(samples, nameof(samples));
        int s = DenoiseExponent([.. x.SelectMany(row => row)]);
        // the 2-D transforms are orthonormal too: every coefficient is at most √N times the top
        double[][] scaled = ScaleRows(x, -s);
        double[][] a;
        double[][][] hs, vs, ds;
        if (stationary)
        {
            Swt2 w = Swt2(scaled, wavelet, levels);
            (a, hs, vs, ds) = (w.Approximation, w.Horizontal, w.Vertical, w.Diagonal);
        }
        else
        {
            Dwt2Multilevel w = Dwt2Multilevel(scaled, wavelet, levels);
            (a, hs, vs, ds) = (w.Approximation, w.Horizontal, w.Vertical, w.Diagonal);
        }
        (double lam, double noise) = DenoiseThreshold(ds[^1], (long)x.Length * x[0].Length, threshold, mode, s);
        foreach (double[][] m in hs.Concat(vs).Concat(ds))
        {
            foreach (double[] row in m)
                Shrink(row, lam, mode);
        }
        double[][] y = stationary ? Iswt2(a, hs, vs, ds, wavelet) : Idwt2Multilevel(a, hs, vs, ds, wavelet);
        return new WaveletDenoise2(ScaleRows(y, s), threshold is null ? Math.ScaleB(lam, s) : threshold.Value + 0.0,
            Math.ScaleB(noise, s));
    }

    private const int DenoiseTop = 960; // WaveletDenoise's scaled top exponent (ADR 0747)

    private static int DenoiseExponent(ReadOnlySpan<double> samples)
    {
        // the power of 2 that puts the largest magnitude in [2^960, 2^961) (ADRs 0745 and 0747)
        double top = 0;
        foreach (double v in samples)
            top = Math.Max(top, Math.Abs(v));
        return top > 0 ? Math.ILogB(top) - DenoiseTop : 0;
    }

    private static (double Lam, double Noise) DenoiseThreshold(double[][] finest, long n, double? threshold,
        ThresholdMode mode, int s)
    {
        // the scaled threshold and noise: the noise κ·median(|finest|), the threshold given (scaled by 2^−s) or
        // noise·√(2 ln n); the mode checked first
        if (mode is not (ThresholdMode.Soft or ThresholdMode.Hard))
            throw new ArgumentException("mode must be Soft or Hard", nameof(mode));
        double[] m = [.. finest.SelectMany(row => row).Select(Math.Abs)];
        Array.Sort(m);
        int k = m.Length;
        double med = k % 2 == 1 ? m[k / 2] : (m[(k / 2) - 1] + m[k / 2]) / 2;
        double noise = MadScale * med;
        if (threshold is null)
            return (noise * Math.Sqrt(2 * Math.Log(n)), noise);
        double given = threshold.Value + 0.0; // −0 reported as 0
        if (!double.IsFinite(given))
            throw new ArgumentException("threshold must be a finite number", nameof(threshold));
        if (given < 0)
            throw new ArgumentException("threshold must be at least 0", nameof(threshold));
        return (Math.ScaleB(given, -s), noise);
    }

    private static void Shrink(double[] d, double lam, ThresholdMode mode)
    {
        // soft: toward 0 by λ; hard: kept or 0
        for (int j = 0; j < d.Length; j++)
        {
            double v = d[j];
            d[j] = Math.Abs(v) <= lam ? 0 : mode == ThresholdMode.Soft ? v - (lam * Math.Sign(v)) : v;
        }
    }

    private static void PastTheDoubles(double[] values, string name)
    {
        foreach (double v in values)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("an approximation before the last level is past the doubles", name);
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
            // Daubechies 3 to 10: the nearest doubles of the taps from the spectral factorization of
            // cos^2N(w/2) P(sin^2(w/2)), its zeros inside the unit circle, at 80 digits (ADR 0756)
            h = wavelet switch
            {
                Wavelet.Db3 => [0.33267055295008263, 0.8068915093110925, 0.45987750211849154, -0.13501102001025458, -0.08544127388202666, 0.03522629188570953],
                Wavelet.Db4 => [0.2303778133088965, 0.7148465705529157, 0.6308807679298589, -0.027983769416859854, -0.18703481171909309, 0.030841381835560764, 0.0328830116668852, -0.010597401785069032],
                Wavelet.Db5 => [0.16010239797419293, 0.6038292697971896, 0.7243085284377729, 0.13842814590132074, -0.24229488706638203, -0.032244869584638375, 0.07757149384004572, -0.006241490212798274, -0.012580751999081999, 0.0033357252854737712],
                Wavelet.Db6 => [0.11154074335010947, 0.49462389039845306, 0.7511339080210954, 0.31525035170919763, -0.22626469396543983, -0.12976686756726194, 0.09750160558732304, 0.027522865530305727, -0.03158203931748603, 0.0005538422011614961, 0.004777257510945511, -0.0010773010853084796],
                Wavelet.Db7 => [0.07785205408500918, 0.3965393194819173, 0.7291320908462351, 0.4697822874051931, -0.14390600392856498, -0.22403618499387498, 0.07130921926683026, 0.08061260915108308, -0.03802993693501441, -0.01657454163066688, 0.01255099855609984, 0.0004295779729213665, -0.0018016407040474908, 0.00035371379997452024],
                Wavelet.Db8 => [0.05441584224310401, 0.31287159091429995, 0.6756307362972898, 0.5853546836542067, -0.015829105256349306, -0.2840155429615469, 0.0004724845739132828, 0.12874742662047847, -0.017369301001807547, -0.044088253930794755, 0.013981027917398282, 0.008746094047405777, -0.004870352993451574, -0.00039174037337694705, 0.0006754494064505693, -0.00011747678412476953],
                Wavelet.Db9 => [0.038077947363878345, 0.24383467461259034, 0.6048231236901112, 0.6572880780513005, 0.13319738582500756, -0.2932737832791749, -0.09684078322297646, 0.14854074933810638, 0.03072568147933338, -0.06763282906132997, 0.00025094711483145197, 0.022361662123679096, -0.004723204757751397, -0.00428150368246343, 0.0018476468830562265, 0.00023038576352319597, -0.0002519631889427101, 3.93473203162716e-05],
                Wavelet.Db10 => [0.026670057900555554, 0.1881768000776915, 0.5272011889317256, 0.6884590394536035, 0.2811723436605775, -0.24984642432731538, -0.19594627437737705, 0.12736934033579325, 0.09305736460357235, -0.07139414716639708, -0.029457536821875813, 0.033212674059341, 0.0036065535669561697, -0.010733175483330575, 0.001395351747052901, 0.001992405295185056, -0.0006858566949597116, -0.00011646685512928545, 9.358867032006959e-05, -1.3264202894521244e-05],
                _ => throw new ArgumentException("wavelet must be Haar or Db2 to Db10", nameof(wavelet)),
            };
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
        // from 2^1023, so a partial sum past the doubles has taps of sum |h| > 2 behind it and the
        // rest, below sum |h| - 2 < 1 times the top, cannot bring the result back (sum |h| at most
        // 2.53, Daubechies 10); else 0, so no sample loses digits to a large one (ADRs 0740, 0756)
        double top = 0;
        foreach (double v in first)
            top = Math.Max(top, Math.Abs(v));
        foreach (double v in second)
            top = Math.Max(top, Math.Abs(v));
        int e = top > 0 ? Math.ILogB(top) : 0;
        return Math.Min(e, 0) + Math.Max(e - 1022, 0);
    }
}
