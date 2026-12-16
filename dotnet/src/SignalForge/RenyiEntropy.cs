namespace SignalForge;

public static partial class Measurements
{
    /// <summary>The order-<paramref name="alpha"/> Rényi entropy in nats of an equal-width
    /// histogram of the samples, Shannon's at <c>alpha = 1</c> (conventions: Rényi entropy;
    /// ADR 0353).</summary>
    /// <param name="samples">Real samples, finite and not all equal.</param>
    /// <param name="alpha">The order, finite and at least 0.</param>
    /// <param name="bins">The number of bins, from 2 to 4096.</param>
    /// <returns>The Rényi entropy in nats.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double RenyiEntropy(ReadOnlySpan<double> samples, double alpha, int bins = 16)
    {
        if (!double.IsFinite(alpha) || !(alpha >= 0))
            throw new ArgumentOutOfRangeException(nameof(alpha), alpha, "must be finite and at least 0");
        if (bins < 2 || bins > 4096)
            throw new ArgumentOutOfRangeException(nameof(bins), bins, "must be from 2 to 4096");
        samples = HistogramScaled(samples);
        double lo = double.PositiveInfinity, hi = double.NegativeInfinity;
        foreach (double v in samples)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("samples must be finite", nameof(samples));
            lo = Math.Min(lo, v);
            hi = Math.Max(hi, v);
        }
        if (!(hi > lo))
            throw new ArgumentException("samples must not all be equal", nameof(samples));
        var counts = new long[bins];
        foreach (double v in samples)
            counts[(int)Math.Min(bins - 1, Math.Floor((v - lo) * bins / (hi - lo)))]++;
        int occupied = 0;
        double shannon = 0, power = 0;
        foreach (long c in counts)
        {
            if (c == 0)
                continue;
            occupied++;
            double p = (double)c / samples.Length;
            shannon -= p * Math.Log(p);
            power += Math.Pow(p, alpha);
        }
        if (alpha == 0)
            return Math.Log(occupied);
        if (alpha == 1)
            return shannon;
        if (power < Math.ScaleB(1.0, -968))
        {
            // underflowed at a large alpha: scale by the largest share (ADR 0891)
            long top = 0;
            foreach (long c in counts)
                top = Math.Max(top, c);
            double t = 0;
            foreach (long c in counts)
            {
                if (c > 0)
                    t += Math.Pow((double)c / top, alpha);
            }
            double lm = Math.Log((double)top / samples.Length);
            return (lm * (alpha / (1 - alpha))) + (Math.Log(t) / (1 - alpha));
        }
        return Math.Log(power) / (1 - alpha);
    }

    /// <summary>The samples times 2^-24 when their largest magnitude is at least 2^1000, so that
    /// equal-width binning cannot overflow; exact, so no value changes bins (ADR 0651).</summary>
    internal static ReadOnlySpan<double> HistogramScaled(ReadOnlySpan<double> samples)
    {
        double top = 0;
        foreach (double v in samples)
            top = Math.Max(top, Math.Abs(v));
        if (!(top >= Math.ScaleB(1.0, 1000)) || double.IsInfinity(top))
            return samples;
        var scaled = new double[samples.Length];
        for (int i = 0; i < scaled.Length; i++)
            scaled[i] = Math.ScaleB(samples[i], -24);
        return scaled;
    }
}
