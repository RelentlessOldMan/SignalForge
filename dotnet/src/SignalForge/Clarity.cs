using System.Numerics;

namespace SignalForge;

public static partial class Measurements
{
    /// <summary>The clarity <c>10·log10(E_early/E_late)</c> with the boundary at
    /// <paramref name="time"/> seconds (C80 by default; conventions: Clarity and definition;
    /// ADR 0172).</summary>
    /// <param name="impulseResponse">Complex response from index 0, finite, not all zero.</param>
    /// <param name="sampleRate">Sample rate in Hz, finite and positive.</param>
    /// <param name="time">The early/late boundary in seconds, finite and positive.</param>
    /// <returns>The clarity in dB; <c>+∞</c> with no late energy, <c>−∞</c> with no early.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double Clarity(ReadOnlySpan<Complex> impulseResponse, double sampleRate, double time = 0.08) =>
        ClarityDb(EarlyLate(ResponseSamples(impulseResponse), sampleRate, time, nameof(impulseResponse)));

    /// <summary>The clarity <c>10·log10(E_early/E_late)</c> with the boundary at
    /// <paramref name="time"/> seconds (C80 by default; conventions: Clarity and definition;
    /// ADR 0172).</summary>
    /// <param name="impulseResponse">Real response from index 0, finite, not all zero.</param>
    /// <param name="sampleRate">Sample rate in Hz, finite and positive.</param>
    /// <param name="time">The early/late boundary in seconds, finite and positive.</param>
    /// <returns>The clarity in dB; <c>+∞</c> with no late energy, <c>−∞</c> with no early.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double Clarity(ReadOnlySpan<double> impulseResponse, double sampleRate, double time = 0.08) =>
        ClarityDb(EarlyLate(ResponseSamples(impulseResponse), sampleRate, time, nameof(impulseResponse)));

    /// <summary>The definition <c>E_early/E_total</c> with the boundary at
    /// <paramref name="time"/> seconds (D50 by default; conventions: Clarity and definition;
    /// ADR 0172).</summary>
    /// <param name="impulseResponse">Complex response from index 0, finite, not all zero.</param>
    /// <param name="sampleRate">Sample rate in Hz, finite and positive.</param>
    /// <param name="time">The early/late boundary in seconds, finite and positive.</param>
    /// <returns>The early fraction of the energy, in [0, 1].</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double Definition(ReadOnlySpan<Complex> impulseResponse, double sampleRate, double time = 0.05) =>
        EarlyFraction(EarlyLate(ResponseSamples(impulseResponse), sampleRate, time, nameof(impulseResponse)));

    /// <summary>The definition <c>E_early/E_total</c> with the boundary at
    /// <paramref name="time"/> seconds (D50 by default; conventions: Clarity and definition;
    /// ADR 0172).</summary>
    /// <param name="impulseResponse">Real response from index 0, finite, not all zero.</param>
    /// <param name="sampleRate">Sample rate in Hz, finite and positive.</param>
    /// <param name="time">The early/late boundary in seconds, finite and positive.</param>
    /// <returns>The early fraction of the energy, in [0, 1].</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double Definition(ReadOnlySpan<double> impulseResponse, double sampleRate, double time = 0.05) =>
        EarlyFraction(EarlyLate(ResponseSamples(impulseResponse), sampleRate, time, nameof(impulseResponse)));

    /// <summary>The centre time <c>Σ (n/fs)·|h[n]|² / Σ |h[n]|²</c> in seconds, from index 0
    /// (conventions: Centre time; ADR 0173).</summary>
    /// <param name="impulseResponse">Complex response from index 0, finite, not all zero.</param>
    /// <param name="sampleRate">Sample rate in Hz, finite and positive.</param>
    /// <returns>The centre time in seconds.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double CentreTime(ReadOnlySpan<Complex> impulseResponse, double sampleRate) =>
        EnergyCentre(ResponsePowers(impulseResponse), sampleRate, nameof(impulseResponse));

    /// <summary>The centre time <c>Σ (n/fs)·h[n]² / Σ h[n]²</c> in seconds, from index 0
    /// (conventions: Centre time; ADR 0173).</summary>
    /// <param name="impulseResponse">Real response from index 0, finite, not all zero.</param>
    /// <param name="sampleRate">Sample rate in Hz, finite and positive.</param>
    /// <returns>The centre time in seconds.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double CentreTime(ReadOnlySpan<double> impulseResponse, double sampleRate) =>
        EnergyCentre(ResponsePowers(impulseResponse), sampleRate, nameof(impulseResponse));

    private static double EnergyCentre(double[] p, double sampleRate, string name)
    {
        if (!(double.IsFinite(sampleRate) && sampleRate > 0))
            throw new ArgumentOutOfRangeException(nameof(sampleRate), sampleRate, "must be finite and positive");
        double total = 0, moment = 0;
        for (int n = 0; n < p.Length; n++)
        {
            total += p[n];
            moment += n * p[n];
        }
        if (!(total > 0))
            throw new ArgumentException("impulseResponse must not be all zero", name);
        return moment / total / sampleRate;
    }

    private static double[] ResponsePowers(ReadOnlySpan<Complex> impulseResponse) =>
        ResponsePowers(impulseResponse, PowerOf2Exponent(LargestMagnitude(impulseResponse)));

    private static double[] ResponsePowers(ReadOnlySpan<Complex> impulseResponse, int exponent)
    {
        if (impulseResponse.IsEmpty)
            throw new ArgumentException("impulseResponse must not be empty", nameof(impulseResponse));
        var p = new double[impulseResponse.Length];
        for (int n = 0; n < p.Length; n++)
        {
            Complex v = impulseResponse[n];
            if (!(double.IsFinite(v.Real) && double.IsFinite(v.Imaginary)))
                throw new ArgumentException("impulseResponse must be finite", nameof(impulseResponse));
            double re = Math.ScaleB(v.Real, -exponent), im = Math.ScaleB(v.Imaginary, -exponent);
            p[n] = re * re + im * im;
        }
        return p;
    }

    private static double[] ResponsePowers(ReadOnlySpan<double> impulseResponse) =>
        ResponsePowers(impulseResponse, PowerOf2Exponent(LargestMagnitude(impulseResponse)));

    private static double[] ResponsePowers(ReadOnlySpan<double> impulseResponse, int exponent)
    {
        if (impulseResponse.IsEmpty)
            throw new ArgumentException("impulseResponse must not be empty", nameof(impulseResponse));
        var p = new double[impulseResponse.Length];
        for (int n = 0; n < p.Length; n++)
        {
            if (!double.IsFinite(impulseResponse[n]))
                throw new ArgumentException("impulseResponse must be finite", nameof(impulseResponse));
            double v = Math.ScaleB(impulseResponse[n], -exponent);
            p[n] = v * v;
        }
        return p;
    }

    private static Complex[] ResponseSamples(ReadOnlySpan<Complex> impulseResponse)
    {
        if (impulseResponse.IsEmpty)
            throw new ArgumentException("impulseResponse must not be empty", nameof(impulseResponse));
        foreach (Complex v in impulseResponse)
        {
            if (!(double.IsFinite(v.Real) && double.IsFinite(v.Imaginary)))
                throw new ArgumentException("impulseResponse must be finite", nameof(impulseResponse));
        }
        return impulseResponse.ToArray();
    }

    private static Complex[] ResponseSamples(ReadOnlySpan<double> impulseResponse)
    {
        if (impulseResponse.IsEmpty)
            throw new ArgumentException("impulseResponse must not be empty", nameof(impulseResponse));
        var h = new Complex[impulseResponse.Length];
        for (int n = 0; n < h.Length; n++)
        {
            if (!double.IsFinite(impulseResponse[n]))
                throw new ArgumentException("impulseResponse must be finite", nameof(impulseResponse));
            h[n] = impulseResponse[n];
        }
        return h;
    }

    // The energies as sum·2^exponent each, at its own scale (ADR 0845)
    private static (double Early, int EarlyExponent, double Late, int LateExponent) EarlyLate(Complex[] h, double sampleRate, double time, string name)
    {
        if (!(double.IsFinite(sampleRate) && sampleRate > 0))
            throw new ArgumentOutOfRangeException(nameof(sampleRate), sampleRate, "must be finite and positive");
        if (!(double.IsFinite(time) && time > 0))
            throw new ArgumentOutOfRangeException(nameof(time), time, "must be finite and positive");
        double size = Math.Floor(time * sampleRate + 0.5);
        if (size < 1)
            throw new ArgumentOutOfRangeException(nameof(time), time, "time * sampleRate must round to at least 1 sample");
        int boundary = size >= h.Length ? h.Length : (int)size;
        (double early, int earlyExponent) = ScaledPowerSum(h, 0, boundary);
        (double late, int lateExponent) = ScaledPowerSum(h, boundary, h.Length);
        if (!(early + late > 0))
            throw new ArgumentException("impulseResponse must not be all zero", name);
        return (early, earlyExponent, late, lateExponent);
    }

    private static double ClarityDb((double Early, int EarlyExponent, double Late, int LateExponent) e)
    {
        if (e.Late == 0)
            return double.PositiveInfinity;
        if (e.Early == 0)
            return double.NegativeInfinity;
        int d = e.EarlyExponent - e.LateExponent;
        // past the doubles, the ratio's power of 2 is added as a level (ADR 0845)
        return Math.Abs(d) < 900 ? 10 * Math.Log10(Math.ScaleB(e.Early / e.Late, d)) : 10 * (Math.Log10(e.Early / e.Late) + d * Math.Log10(2));
    }

    private static double EarlyFraction((double Early, int EarlyExponent, double Late, int LateExponent) e)
    {
        if (e.Late == 0)
            return 1;
        if (e.Early == 0)
            return 0;
        // both at the larger scale: a part far below it rounds to 0 there, not before (ADR 0845)
        int top = Math.Max(e.EarlyExponent, e.LateExponent);
        double a = Math.ScaleB(e.Early, e.EarlyExponent - top), b = Math.ScaleB(e.Late, e.LateExponent - top);
        return a / (a + b);
    }
}
