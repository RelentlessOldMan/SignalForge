using System.Numerics;

namespace SignalForge;

/// <summary>Spectral kurtosis per bin, one-sided for real input (conventions: Spectral kurtosis; ADR 0918).</summary>
/// <param name="Frequencies">Bin frequencies <c>k·fs/M</c>, <c>k = 0 … ⌊M/2⌋</c>; for complex
/// input, all <c>M</c> bins in shifted order.</param>
/// <param name="Values"><c>S·Σ|X_s|⁴ / (Σ|X_s|²)² − 2</c> per bin; NaN where <c>Σ|X_s|²</c> is 0.</param>
/// <param name="NumSegments">How many segments, S, were used.</param>
public sealed record SpectralKurtosis(double[] Frequencies, double[] Values, int NumSegments);

public static partial class Spectral
{
    /// <summary>
    /// Spectral kurtosis over Welch's segments (conventions: Spectral kurtosis; ADR 0918):
    /// <c>S·Σ|X_s[k]|⁴ / (Σ|X_s[k]|²)² − 2</c> per one-sided bin, NaN where <c>Σ|X_s[k]|²</c> is 0.
    /// 0 for complex Gaussian noise, −1 for a steady tone, large for impulsive noise; 1 at DC and
    /// Nyquist for real Gaussian noise.
    /// </summary>
    /// <param name="samples">Real samples, finite.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="nperseg">Segment length; the whole input when null.</param>
    /// <param name="noverlap">Overlap; half a segment when null.</param>
    /// <param name="window">The window applied to each segment.</param>
    /// <param name="beta">The Kaiser β, for the Kaiser window only.</param>
    /// <param name="detrend">Detrending of each segment.</param>
    /// <param name="nfft">Transform length, at least <paramref name="nperseg"/>; the segment length when null.</param>
    /// <returns>The frequencies, the spectral kurtosis and the segment count.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static SpectralKurtosis SpectralKurtosis(ReadOnlySpan<double> samples, double sampleRate,
        int? nperseg = null, int? noverlap = null, WindowType window = WindowType.Hann, double? beta = null,
        Detrend detrend = Detrend.None, int? nfft = null) =>
        SpectralKurtosisOf(ToComplex(samples), sampleRate, nperseg, noverlap, window, beta, detrend, nfft, oneSided: true);

    /// <summary>The spectral kurtosis, for complex samples: all bins in shifted order.</summary>
    /// <param name="samples">Complex samples, finite.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="nperseg">Segment length; the whole input when null.</param>
    /// <param name="noverlap">Overlap; half a segment when null.</param>
    /// <param name="window">The window applied to each segment.</param>
    /// <param name="beta">The Kaiser β, for the Kaiser window only.</param>
    /// <param name="detrend">Detrending of each segment.</param>
    /// <param name="nfft">Transform length, at least <paramref name="nperseg"/>; the segment length when null.</param>
    /// <returns>The frequencies, the spectral kurtosis and the segment count.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static SpectralKurtosis SpectralKurtosis(ReadOnlySpan<Complex> samples, double sampleRate,
        int? nperseg = null, int? noverlap = null, WindowType window = WindowType.Hann, double? beta = null,
        Detrend detrend = Detrend.None, int? nfft = null) =>
        SpectralKurtosisOf(samples.ToArray(), sampleRate, nperseg, noverlap, window, beta, detrend, nfft, oneSided: false);

    private static SpectralKurtosis SpectralKurtosisOf(Complex[] samples, double sampleRate, int? nperseg, int? noverlap,
        WindowType window, double? beta, Detrend detrend, int? nfft, bool oneSided)
    {
        foreach (Complex v in samples)
        {
            if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary))
                throw new ArgumentException("samples must be finite", nameof(samples));
        }
        // the ratio does not change with a power-of-two scale (ADR 0655)
        Complex[] x = ScaleB(samples, -ExponentPast200(samples));
        var g = Prepare(x, sampleRate, nperseg, noverlap, window, beta, detrend, nfft);
        int n = g.Nfft;
        var p2 = new double[n];
        var p4 = new double[n];
        var buf = new Complex[n];
        for (int s = 0; s < g.Count; s++)
        {
            g.Spectrum(x, s, buf);
            for (int k = 0; k < n; k++)
            {
                double q = buf[k].Real * buf[k].Real + buf[k].Imaginary * buf[k].Imaginary;
                p2[k] += q;
                p4[k] += q * q;
            }
        }
        if (oneSided)
        {
            p2 = p2[..(n / 2 + 1)];
            p4 = p4[..(n / 2 + 1)];
        }
        else
        {
            p2 = Shift(p2);
            p4 = Shift(p4);
        }
        var values = new double[p2.Length];
        for (int k = 0; k < values.Length; k++)
            values[k] = p2[k] > 0 ? g.Count * p4[k] / (p2[k] * p2[k]) - 2 : double.NaN;
        return new SpectralKurtosis(g.Frequencies(oneSided), values, g.Count);
    }
}
