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
        if (samples.IsEmpty)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        foreach (Complex v in samples)
        {
            if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary))
                throw new ArgumentException("samples must be finite", nameof(samples));
        }
        int m = nfft ?? samples.Length;
        if (m < 1)
            throw new ArgumentOutOfRangeException(nameof(nfft), m, "must be at least 1");
        int count = samples.Length;
        var rows = new double[count][];
        var r = new Complex[m];
        for (int n = 0; n < count; n++)
        {
            int lim = Math.Min(Math.Min(n, count - 1 - n), (m - 1) / 2);
            Array.Clear(r);
            for (int t = -lim; t <= lim; t++)
                r[(t + m) % m] = samples[n + t] * Complex.Conjugate(samples[n - t]);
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
