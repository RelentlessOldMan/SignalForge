using System.Numerics;

namespace SignalForge;

public static partial class Spectral
{
    /// <summary>The Blackman-Tukey correlogram <c>Re Σ w_l r_l e^(−2πi lk/M) / fs</c> of real samples over lags
    /// <c>|l| ≤ maxLag</c>, <c>r</c> the biased autocorrelation and <c>w</c> the symmetric window of length
    /// <c>2·maxLag + 1</c>: one-sided unless <paramref name="oneSided"/> is false (conventions: Blackman-Tukey PSD;
    /// ADR 0681).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="maxLag">The last lag <c>L</c>, 0 to <c>N − 1</c>.</param>
    /// <param name="window">The lag window, used symmetric.</param>
    /// <param name="beta">The Kaiser β; required for <see cref="WindowType.Kaiser"/> and not allowed otherwise.</param>
    /// <param name="nfft">Number of frequency bins, at least <c>2L + 1</c>; null for <c>2L + 1</c>.</param>
    /// <param name="oneSided">Fold to bins 0 … ⌊nfft/2⌋, as Welch.</param>
    /// <returns>The density, with <c>NumSegments = 1</c> and <c>EnbwHz = fs·w_0/Σ w</c>.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static SpectralDensity BlackmanTukeyPsd(ReadOnlySpan<double> samples, double sampleRate, int maxLag,
        WindowType window = WindowType.Hann, double? beta = null, int? nfft = null, bool oneSided = true) =>
        BlackmanTukey(ToComplex(samples), sampleRate, maxLag, window, beta, nfft, oneSided);

    /// <summary>The two-sided, shifted Blackman-Tukey correlogram of complex samples (conventions: Blackman-Tukey
    /// PSD; ADR 0681).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="maxLag">The last lag <c>L</c>, 0 to <c>N − 1</c>.</param>
    /// <param name="window">The lag window, used symmetric.</param>
    /// <param name="beta">The Kaiser β; required for <see cref="WindowType.Kaiser"/> and not allowed otherwise.</param>
    /// <param name="nfft">Number of frequency bins, at least <c>2L + 1</c>; null for <c>2L + 1</c>.</param>
    /// <returns>The density, with <c>NumSegments = 1</c> and <c>EnbwHz = fs·w_0/Σ w</c>.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static SpectralDensity BlackmanTukeyPsd(ReadOnlySpan<Complex> samples, double sampleRate, int maxLag,
        WindowType window = WindowType.Hann, double? beta = null, int? nfft = null) =>
        BlackmanTukey(samples.ToArray(), sampleRate, maxLag, window, beta, nfft, oneSided: false);

    private static SpectralDensity BlackmanTukey(Complex[] x, double sampleRate, int maxLag, WindowType window,
        double? beta, int? nfft, bool oneSided)
    {
        if (x.Length == 0)
            throw new ArgumentException("samples must not be empty", nameof(x));
        double top = 0;
        foreach (Complex v in x)
        {
            if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary))
                throw new ArgumentException("samples must be finite", nameof(x));
            top = Math.Max(top, Math.Max(Math.Abs(v.Real), Math.Abs(v.Imaginary)));
        }
        Check.PositiveFinite(sampleRate, nameof(sampleRate));
        int n = x.Length, lag = maxLag;
        if (lag < 0 || lag > n - 1)
            throw new ArgumentOutOfRangeException(nameof(maxLag), "max_lag must be 0 to len(samples) - 1");
        double[] w = Window(window, (2 * lag) + 1, true, beta, nameof(window));
        int m = nfft ?? ((2 * lag) + 1);
        if (m < (2 * lag) + 1)
            throw new ArgumentException("nfft must be at least 2 max_lag + 1", nameof(nfft));
        int e = top == 0 ? 0 : Math.ILogB(top);
        var z = new Complex[n];
        for (int i = 0; i < n; i++)
            z[i] = new Complex(Math.ScaleB(x[i].Real, -e), Math.ScaleB(x[i].Imaginary, -e));
        Complex[] r = Dsp.Autocorrelation(z, lag);
        var buf = new Complex[m];
        buf[0] = w[lag] * r[0];
        for (int l = 1; l <= lag; l++)
        {
            buf[l] = w[lag + l] * r[l];
            buf[m - l] = w[lag - l] * Complex.Conjugate(r[l]);
        }
        Transform(buf);
        var two = new double[m];
        double fm = RateSplit(sampleRate, out int rateExp);
        for (int i = 0; i < m; i++)
            two[i] = Math.ScaleB(buf[i].Real / fm, (2 * e) - rateExp);
        double sum = 0;
        foreach (double v in w)
            sum += v;
        var g = new Segments(n, n, 1, [], sampleRate, 1.0, Detrend.None, m);
        return new SpectralDensity(g.Frequencies(oneSided), g.Fold(two, 1.0, oneSided), sampleRate,
            n, 1, oneSided, sampleRate / m, sampleRate * w[lag] / sum, m);
    }
}
