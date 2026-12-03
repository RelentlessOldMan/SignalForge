namespace SignalForge;

/// <summary>The low and high states of a two-state record (conventions: State levels; ADR 0717).</summary>
/// <param name="Low">The low state, in the samples' units.</param>
/// <param name="High">The high state, in the samples' units.</param>
public sealed record StateLevels(double Low, double High);

public static partial class Measurements
{
    /// <summary>IEEE 181's histogram mode state levels: the centres of the fullest bins of the lower and upper halves
    /// of <paramref name="bins"/> equal bins over the samples' range (conventions: State levels; ADR 0717).</summary>
    /// <param name="samples">Finite real samples, not all equal.</param>
    /// <param name="bins">The number of bins, at least 2. With an odd number the middle bin is in neither
    /// half.</param>
    /// <returns>The levels; a tie goes to the lowest bin for the low state and the highest for the high
    /// state.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static StateLevels StateLevels(ReadOnlySpan<double> samples, int bins = 100)
    {
        foreach (double v in samples)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("samples must be finite", nameof(samples));
        }
        if (bins < 2)
            throw new ArgumentOutOfRangeException(nameof(bins), "bins must be at least 2");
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
        // bins with 2j + 1 below bins are the lower half, above it the upper; ties go outward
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

        double Centre(int j)
        {
            double c = (2.0 * j + 1) / (2.0 * bins);
            return halved ? 2 * (a / 2 + c * (b / 2 - a / 2)) : a + c * w;
        }

        return new StateLevels(Centre(kLow), Centre(kHigh));
    }
}
