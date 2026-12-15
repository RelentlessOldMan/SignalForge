using System.Numerics;

namespace SignalForge;

public static partial class Measurements
{
    /// <summary>The mean <c>|x|²</c> over consecutive blocks of <c>⌊duration·fs + 1/2⌋</c>
    /// samples, a partial last block dropped (conventions: Short Leq series and sound exposure;
    /// ADR 0170).</summary>
    /// <param name="samples">Complex samples, finite.</param>
    /// <param name="sampleRate">Sample rate in Hz, finite and positive.</param>
    /// <param name="duration">Block duration in seconds, finite and positive.</param>
    /// <returns>One mean power per whole block.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] BlockLeq(ReadOnlySpan<Complex> samples, double sampleRate, double duration) =>
        Blocks(LevelSamples(samples, sampleRate), sampleRate, duration);

    /// <summary>The mean <c>x²</c> over consecutive blocks of <c>⌊duration·fs + 1/2⌋</c>
    /// samples, a partial last block dropped (conventions: Short Leq series and sound exposure;
    /// ADR 0170).</summary>
    /// <param name="samples">Real samples, finite.</param>
    /// <param name="sampleRate">Sample rate in Hz, finite and positive.</param>
    /// <param name="duration">Block duration in seconds, finite and positive.</param>
    /// <returns>One mean power per whole block.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] BlockLeq(ReadOnlySpan<double> samples, double sampleRate, double duration) =>
        Blocks(LevelSamples(samples, sampleRate), sampleRate, duration);

    /// <summary>The sound exposure <c>Σ|x|²/fs</c> (conventions: Short Leq series and sound
    /// exposure; ADR 0170).</summary>
    /// <param name="samples">Complex samples, finite; may be empty.</param>
    /// <param name="sampleRate">Sample rate in Hz, finite and positive.</param>
    /// <returns>The exposure, in the units of <c>|x|²</c> times seconds.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double SoundExposure(ReadOnlySpan<Complex> samples, double sampleRate) =>
        Exposure(LevelSamples(samples, sampleRate), sampleRate);

    /// <summary>The sound exposure <c>Σx²/fs</c> (conventions: Short Leq series and sound
    /// exposure; ADR 0170).</summary>
    /// <param name="samples">Real samples, finite; may be empty.</param>
    /// <param name="sampleRate">Sample rate in Hz, finite and positive.</param>
    /// <returns>The exposure, in the units of <c>x²</c> times seconds.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double SoundExposure(ReadOnlySpan<double> samples, double sampleRate) =>
        Exposure(LevelSamples(samples, sampleRate), sampleRate);

    private static Complex[] LevelSamples(ReadOnlySpan<Complex> samples, double sampleRate)
    {
        var x = new Complex[samples.Length];
        for (int n = 0; n < samples.Length; n++)
        {
            if (!(double.IsFinite(samples[n].Real) && double.IsFinite(samples[n].Imaginary)))
                throw new ArgumentException("samples must be finite", nameof(samples));
            x[n] = samples[n];
        }
        return CheckLevelRate(x, sampleRate);
    }

    private static Complex[] LevelSamples(ReadOnlySpan<double> samples, double sampleRate)
    {
        var x = new Complex[samples.Length];
        for (int n = 0; n < samples.Length; n++)
        {
            if (!double.IsFinite(samples[n]))
                throw new ArgumentException("samples must be finite", nameof(samples));
            x[n] = samples[n];
        }
        return CheckLevelRate(x, sampleRate);
    }

    private static Complex[] CheckLevelRate(Complex[] x, double sampleRate) =>
        double.IsFinite(sampleRate) && sampleRate > 0 ? x
            : throw new ArgumentOutOfRangeException(nameof(sampleRate), sampleRate, "must be finite and positive");

    // Σ|x|² over [start, end) as sum·2^exponent: the samples over the power of 2 of their largest
    // part are squared, so no square passes the doubles or underflows unseen (ADR 0844)
    private static (double Sum, int Exponent) ScaledPowerSum(Complex[] x, long start, long end)
    {
        double top = 0;
        for (long k = start; k < end; k++)
            top = Math.Max(top, Math.Max(Math.Abs(x[k].Real), Math.Abs(x[k].Imaginary)));
        if (top == 0)
            return (0, 0);
        int e = Math.ILogB(top);
        double sum = 0;
        for (long k = start; k < end; k++)
        {
            double re = Math.ScaleB(x[k].Real, -e), im = Math.ScaleB(x[k].Imaginary, -e);
            sum += re * re + im * im;
        }
        return (sum, 2 * e);
    }

    private static double[] Blocks(Complex[] p, double sampleRate, double duration)
    {
        if (!(double.IsFinite(duration) && duration > 0))
            throw new ArgumentOutOfRangeException(nameof(duration), duration, "must be finite and positive");
        double size = Math.Floor(duration * sampleRate + 0.5);
        if (size < 1)
            throw new ArgumentOutOfRangeException(nameof(duration), duration, "duration * sampleRate must round to at least 1 sample");
        long n = size >= p.Length + 1.0 ? p.Length + 1L : (long)size;
        var output = new double[p.Length / n];
        for (int i = 0; i < output.Length; i++)
        {
            (double sum, int e) = ScaledPowerSum(p, i * n, (i + 1) * n);
            output[i] = Math.ScaleB(sum / n, e);
        }
        return output;
    }

    private static double Exposure(Complex[] p, double sampleRate)
    {
        (double sum, int e) = ScaledPowerSum(p, 0, p.Length);
        // (sum·2^e)/fs as (sum/m)·2^(e − f), fs = m·2^f: one rounding where the result is normal (ADR 0844)
        int f = Math.ILogB(sampleRate);
        return Math.ScaleB(sum / Math.ScaleB(sampleRate, -f), e - f);
    }
}
