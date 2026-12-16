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
        return Wigner(samples, WignerBins(nfft, samples.Length), null);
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
        if (lagWindow.Length % 2 == 0)
            throw new ArgumentException("lag_window must have an odd length", nameof(lagWindow));
        foreach (double v in lagWindow)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("lag_window must be finite", nameof(lagWindow));
        }
        return Wigner(samples, WignerBins(nfft, samples.Length), lagWindow.ToArray());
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
    // ⌊(M−1)/2⌋; no window when h is null.
    private static double[][] Wigner(ReadOnlySpan<Complex> samples, int m, double[]? h)
    {
        int count = samples.Length;
        int p = h is null ? count : (h.Length - 1) / 2;
        var rows = new double[count][];
        var r = new Complex[m];
        for (int n = 0; n < count; n++)
        {
            int lim = Math.Min(Math.Min(n, count - 1 - n), Math.Min(p, (m - 1) / 2));
            Array.Clear(r);
            for (int t = -lim; t <= lim; t++)
            {
                Complex v = samples[n + t] * Complex.Conjugate(samples[n - t]);
                r[(t + m) % m] = h is null ? v : h[p + t] * v;
            }
            Complex[] spectrum = Fft(r);
            rows[n] = new double[m];
            for (int k = 0; k < m; k++)
                rows[n][k] = spectrum[k].Real;
        }
        return rows;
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
