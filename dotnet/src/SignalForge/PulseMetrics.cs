namespace SignalForge;

/// <summary>Rise time, fall time and width of a pulse (conventions: Pulse metrics; ADR 0716).</summary>
/// <param name="RiseTime">Seconds from the first reach of the low level to the first reach of the high level; NaN if the
/// high level is never reached.</param>
/// <param name="FallTime">Seconds from the fall below the high level to the fall below the low level, after the first
/// sample at the high level; NaN if either does not happen.</param>
/// <param name="Width">Seconds from <paramref name="LeadingEdge"/> to <paramref name="TrailingEdge"/>.</param>
/// <param name="LeadingEdge">Seconds from the first sample to the first reach of the mid level; NaN if never.</param>
/// <param name="TrailingEdge">Seconds from the first sample to the fall below the mid level after the first sample at
/// the high level; NaN if that does not happen.</param>
public sealed record PulseMetrics(double RiseTime, double FallTime, double Width, double LeadingEdge,
    double TrailingEdge);

public static partial class Measurements
{
    /// <summary>Rise time, fall time and width of one pulse from <paramref name="baseLevel"/> to
    /// <paramref name="topLevel"/>, crossings interpolated between samples (conventions: Pulse metrics;
    /// ADR 0716).</summary>
    /// <param name="samples">Finite real samples, at least 2.</param>
    /// <param name="sampleRate">Samples per second, finite and positive.</param>
    /// <param name="baseLevel">The level outside the pulse; null for the first sample.</param>
    /// <param name="topLevel">The level of the pulse; null for the sample farthest from the base level (the maximum on
    /// a tie). It must differ from the base level.</param>
    /// <param name="low">The low reference level as a fraction of the pulse, above 0.</param>
    /// <param name="mid">The mid reference level, above <paramref name="low"/>.</param>
    /// <param name="high">The high reference level, above <paramref name="mid"/> and at most 1.</param>
    /// <returns>The metrics; times in seconds, NaN for an edge that does not happen.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or a sample is so far from the pulse that its
    /// fraction of it is not a double.</exception>
    public static PulseMetrics PulseMetrics(ReadOnlySpan<double> samples, double sampleRate, double? baseLevel = null,
        double? topLevel = null, double low = 0.1, double mid = 0.5, double high = 0.9)
    {
        int n = samples.Length;
        if (n < 2)
            throw new ArgumentException("there must be at least two samples", nameof(samples));
        double max = samples[0], min = samples[0];
        foreach (double v in samples)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("samples must be finite", nameof(samples));
            max = Math.Max(max, v);
            min = Math.Min(min, v);
        }
        if (!double.IsFinite(sampleRate) || sampleRate <= 0)
            throw new ArgumentOutOfRangeException(nameof(sampleRate), "sampleRate must be finite and positive");
        double y0 = baseLevel ?? samples[0];
        if (!double.IsFinite(y0))
            throw new ArgumentException("baseLevel must be finite", nameof(baseLevel));
        // the farther extreme, the maximum on a tie of the rounded distances
        double y1 = topLevel ?? (max - y0 >= y0 - min ? max : min);
        if (!double.IsFinite(y1))
            throw new ArgumentException("topLevel must be finite", nameof(topLevel));
        if (!(low > 0 && low < mid && mid < high && high <= 1))
            throw new ArgumentOutOfRangeException(nameof(low), "the levels must satisfy 0 < low < mid < high <= 1");
        if (y1 == y0)
            throw new ArgumentException("topLevel must differ from baseLevel", nameof(topLevel));
        double[] s = StepFractions(samples, y0, y1);
        double leadLow = FirstReach(s, low, sampleRate), leadMid = FirstReach(s, mid, sampleRate);
        double leadHigh = FirstReach(s, high, sampleRate);
        // the trailing edge: after the first sample at the high level, the first fall below each level
        int top = 0;
        while (top < n && s[top] < high)
            top++;

        double Fell(double level)
        {
            for (int k = top + 1; k < n; k++)
            {
                if (s[k] < level)
                    return (k - 1 + (s[k - 1] - level) / (s[k - 1] - s[k])) / sampleRate;
            }
            return double.NaN;
        }

        double trailHigh = Fell(high), trailMid = Fell(mid), trailLow = Fell(low);
        return new PulseMetrics(leadHigh - leadLow, trailLow - trailHigh, trailMid - leadMid, leadMid, trailMid);
    }
}
