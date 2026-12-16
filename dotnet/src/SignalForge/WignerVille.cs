using System.Numerics;

namespace SignalForge;

public static partial class Spectral
{
    /// <summary>
    /// The discrete Wigner–Ville distribution, one row per sample (conventions: Wigner-Ville
    /// distribution; ADR 0919): <c>W[n, k] = Σ_{|m| ≤ L} x[n+m]·conj(x[n−m])·exp(−j2πkm/M)</c> with
    /// <c>L = min(n, N−1−n, ⌊(M−1)/2⌋)</c>, real; bin k is at <c>k/(2M)</c> cycles per sample. Pass
    /// the analytic signal of real data to keep its negative frequencies out.
    /// </summary>
    /// <param name="samples">The samples, finite, not empty.</param>
    /// <param name="nfft">M, the number of frequency bins, at least 1; the sample count when null.</param>
    /// <returns>N rows of M values.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[][] WignerVille(ReadOnlySpan<Complex> samples, int? nfft = null)
    {
        CheckWignerSamples(samples);
        return Wigner(samples, WignerBins(nfft, samples.Length), null, null);
    }

    /// <summary>
    /// The pseudo Wigner–Ville distribution (conventions: Pseudo Wigner-Ville distribution; ADR
    /// 0920): <see cref="WignerVille(ReadOnlySpan{Complex}, int?)"/> with each lag m weighted by
    /// <c>h[P + m]</c>, h the lag window of odd length <c>2P + 1</c>, used as given, and the lag
    /// also limited to P: <c>W[n, k] = Re Σ h[P+m]·x[n+m]·conj(x[n−m])·exp(−j2πkm/M)</c>.
    /// </summary>
    /// <param name="samples">The samples, finite, not empty.</param>
    /// <param name="lagWindow">The lag window h, finite, of odd length.</param>
    /// <param name="nfft">M, the number of frequency bins, at least 1; the sample count when null.</param>
    /// <returns>N rows of M values.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[][] PseudoWignerVille(ReadOnlySpan<Complex> samples, ReadOnlySpan<double> lagWindow,
        int? nfft = null)
    {
        CheckWignerSamples(samples);
        CheckWignerWindow(lagWindow, "lag_window", nameof(lagWindow));
        return Wigner(samples, WignerBins(nfft, samples.Length), lagWindow.ToArray(), null);
    }

    /// <summary>
    /// The smoothed pseudo Wigner–Ville distribution (conventions: Smoothed pseudo Wigner-Ville
    /// distribution; ADR 0921): <see cref="PseudoWignerVille(ReadOnlySpan{Complex}, ReadOnlySpan{double}, int?)"/>
    /// with each lag's products also smoothed along time by g, the time window of odd length
    /// <c>2Q + 1</c>, used as given, the terms past either end left out:
    /// <c>W[n, k] = Re Σ_m h[P+m] Σ_p g[Q+p]·x[n+p+m]·conj(x[n+p−m])·exp(−j2πkm/M)</c>.
    /// </summary>
    /// <param name="samples">The samples, finite, not empty.</param>
    /// <param name="lagWindow">The lag window h, finite, of odd length.</param>
    /// <param name="timeWindow">The time window g, finite, of odd length.</param>
    /// <param name="nfft">M, the number of frequency bins, at least 1; the sample count when null.</param>
    /// <returns>N rows of M values.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[][] SmoothedPseudoWignerVille(ReadOnlySpan<Complex> samples, ReadOnlySpan<double> lagWindow,
        ReadOnlySpan<double> timeWindow, int? nfft = null)
    {
        CheckWignerSamples(samples);
        CheckWignerWindow(lagWindow, "lag_window", nameof(lagWindow));
        CheckWignerWindow(timeWindow, "time_window", nameof(timeWindow));
        return Wigner(samples, WignerBins(nfft, samples.Length), lagWindow.ToArray(), timeWindow.ToArray());
    }

    /// <summary>The smoothed pseudo Wigner–Ville distribution of real samples; see
    /// <see cref="SmoothedPseudoWignerVille(ReadOnlySpan{Complex}, ReadOnlySpan{double}, ReadOnlySpan{double}, int?)"/>.</summary>
    /// <param name="samples">The samples, finite, not empty.</param>
    /// <param name="lagWindow">The lag window h, finite, of odd length.</param>
    /// <param name="timeWindow">The time window g, finite, of odd length.</param>
    /// <param name="nfft">M, the number of frequency bins, at least 1; the sample count when null.</param>
    /// <returns>N rows of M values.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[][] SmoothedPseudoWignerVille(ReadOnlySpan<double> samples, ReadOnlySpan<double> lagWindow,
        ReadOnlySpan<double> timeWindow, int? nfft = null) =>
        SmoothedPseudoWignerVille(ToComplex(samples), lagWindow, timeWindow, nfft);

    private static void CheckWignerWindow(ReadOnlySpan<double> window, string name, string paramName)
    {
        if (window.Length % 2 == 0)
            throw new ArgumentException($"{name} must have an odd length", paramName);
        foreach (double v in window)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException($"{name} must be finite", paramName);
        }
    }

    /// <summary>The pseudo Wigner–Ville distribution of real samples; see
    /// <see cref="PseudoWignerVille(ReadOnlySpan{Complex}, ReadOnlySpan{double}, int?)"/>.</summary>
    /// <param name="samples">The samples, finite, not empty.</param>
    /// <param name="lagWindow">The lag window h, finite, of odd length.</param>
    /// <param name="nfft">M, the number of frequency bins, at least 1; the sample count when null.</param>
    /// <returns>N rows of M values.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[][] PseudoWignerVille(ReadOnlySpan<double> samples, ReadOnlySpan<double> lagWindow,
        int? nfft = null) =>
        PseudoWignerVille(ToComplex(samples), lagWindow, nfft);

    private static void CheckWignerSamples(ReadOnlySpan<Complex> samples)
    {
        if (samples.IsEmpty)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        foreach (Complex v in samples)
        {
            if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary))
                throw new ArgumentException("samples must be finite", nameof(samples));
        }
    }

    private static int WignerBins(int? nfft, int count)
    {
        int m = nfft ?? count;
        if (m < 1)
            throw new ArgumentOutOfRangeException(nameof(nfft), m, "must be at least 1");
        return m;
    }

    // Rows Re FFT_M of h[P+m]·x[n+m]·conj(x[n−m]), the lag limited by both ends, by P and by
    // ⌊(M−1)/2⌋, then smoothed along the rows by g; no window when one is null.
    private static double[][] Wigner(ReadOnlySpan<Complex> samples, int m, double[]? h, double[]? g)
    {
        int count = samples.Length;
        int p = h is null ? count : (h.Length - 1) / 2;
        var kernel = new Complex[count][];
        for (int n = 0; n < count; n++)
        {
            int lim = Math.Min(Math.Min(n, count - 1 - n), Math.Min(p, (m - 1) / 2));
            var r = new Complex[m];
            for (int t = -lim; t <= lim; t++)
            {
                Complex v = samples[n + t] * Complex.Conjugate(samples[n - t]);
                r[(t + m) % m] = h is null ? v : h[p + t] * v;
            }
            kernel[n] = r;
        }
        if (g is not null)
            kernel = SmoothRows(kernel, g, m);
        var rows = new double[count][];
        for (int n = 0; n < count; n++)
        {
            Complex[] spectrum = Fft(kernel[n]);
            rows[n] = new double[m];
            for (int k = 0; k < m; k++)
                rows[n][k] = spectrum[k].Real;
        }
        return rows;
    }

    // s[n] = Σ_p g[Q+p]·r[n+p], the rows past either end left out.
    private static Complex[][] SmoothRows(Complex[][] r, double[] g, int m)
    {
        int count = r.Length;
        int q = (g.Length - 1) / 2;
        var s = new Complex[count][];
        for (int n = 0; n < count; n++)
        {
            s[n] = new Complex[m];
            for (int i = Math.Max(-q, -n); i <= Math.Min(q, count - 1 - n); i++)
            {
                for (int k = 0; k < m; k++)
                    s[n][k] += g[q + i] * r[n + i][k];
            }
        }
        return s;
    }

    /// <summary>The Wigner–Ville distribution of real samples; see
    /// <see cref="WignerVille(ReadOnlySpan{Complex}, int?)"/>.</summary>
    /// <param name="samples">The samples, finite, not empty.</param>
    /// <param name="nfft">M, the number of frequency bins, at least 1; the sample count when null.</param>
    /// <returns>N rows of M values.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[][] WignerVille(ReadOnlySpan<double> samples, int? nfft = null) =>
        WignerVille(ToComplex(samples), nfft);
}
