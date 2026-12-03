namespace SignalForge;

/// <summary>How a state level is taken from its half of the histogram (conventions: State levels; ADR 0717,
/// ADR 0719).</summary>
public enum StateLevelMethod
{
    /// <summary>The centre of the half's fullest bin.</summary>
    Mode,

    /// <summary>The mean bin centre of the half's samples.</summary>
    Mean,
}

/// <summary>The low and high states of a two-state record (conventions: State levels; ADR 0717).</summary>
/// <param name="Low">The low state, in the samples' units.</param>
/// <param name="High">The high state, in the samples' units.</param>
public sealed record StateLevels(double Low, double High);

public static partial class Measurements
{
    /// <summary>IEEE 181's histogram state levels over <paramref name="bins"/> equal bins spanning the samples' range:
    /// by the mode, the centres of the fullest bins of the lower and upper halves, or by the mean, the mean bin centre
    /// of each half's samples (conventions: State levels; ADR 0717, ADR 0719).</summary>
    /// <param name="samples">Finite real samples, not all equal.</param>
    /// <param name="bins">The number of bins, at least 2. With an odd number the middle bin is in neither
    /// half.</param>
    /// <param name="method">The mode or the mean of each half.</param>
    /// <returns>The levels; by the mode, a tie goes to the lowest bin for the low state and the highest for the high
    /// state.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static StateLevels StateLevels(ReadOnlySpan<double> samples, int bins = 100,
        StateLevelMethod method = StateLevelMethod.Mode)
    {
        foreach (double v in samples)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("samples must be finite", nameof(samples));
        }
        if (bins < 2)
            throw new ArgumentOutOfRangeException(nameof(bins), "bins must be at least 2");
        if (method is not (StateLevelMethod.Mode or StateLevelMethod.Mean))
            throw new ArgumentOutOfRangeException(nameof(method), "method must be Mode or Mean");
        if (samples.IsEmpty)
            throw new ArgumentException("samples must not all be equal", nameof(samples));
        double a = samples[0], b = samples[0];
        foreach (double v in samples)
        {
            a = Math.Min(a, v);
            b = Math.Max(b, v);
        }
        if (!(b > a))
            throw new ArgumentException("samples must not all be equal", nameof(samples));
        double w = b - a;
        bool halved = double.IsInfinity(w);
        var counts = new int[bins];
        foreach (double v in samples)
        {
            double t = halved ? (v / 2 - a / 2) / (b / 2 - a / 2) : (v - a) / w;
            counts[(int)Math.Min(Math.Floor(t * bins), bins - 1)]++;
        }
        double Level(double c) => halved ? 2 * (a / 2 + c * (b / 2 - a / 2)) : a + c * w;

        // bins with 2j + 1 below bins are the lower half, above it the upper
        if (method == StateLevelMethod.Mean)
        {
            // the mean of 2j + 1 over the half's samples, in integers, then one rounded division
            double Mean(int from, int to)
            {
                long n = 0, sum = 0;
                for (int j = from; j < to; j++)
                {
                    n += counts[j];
                    sum += counts[j] * (2L * j + 1);
                }
                return Level(sum / (2.0 * bins * n));
            }

            return new StateLevels(Mean(0, bins / 2), Mean((bins + 1) / 2, bins));
        }
        // ties go outward
        int kLow = 0;
        for (int j = 1; j < bins / 2; j++)
        {
            if (counts[j] > counts[kLow])
                kLow = j;
        }
        int kHigh = bins - 1;
        for (int j = bins - 2; j >= (bins + 1) / 2; j--)
        {
            if (counts[j] > counts[kHigh])
                kHigh = j;
        }
        return new StateLevels(Level((2.0 * kLow + 1) / (2.0 * bins)), Level((2.0 * kHigh + 1) / (2.0 * bins)));
    }
}
