namespace SignalForge;

public static partial class Measurements
{
    /// <summary>The energy distance between the samples <paramref name="x"/> and
    /// <paramref name="y"/>: twice the mean absolute difference between them less the mean
    /// within each, the squared form (conventions: energy distance; ADR 0404).</summary>
    /// <param name="x">The first sample, finite; at least 1 value.</param>
    /// <param name="y">The second sample, finite; at least 1 value.</param>
    /// <returns>The distance, zero or more, in the units of the samples.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double EnergyDistance(ReadOnlySpan<double> x, ReadOnlySpan<double> y)
    {
        CliffCheck(x, nameof(x));
        CliffCheck(y, nameof(y));
        // a power-of-2 scale, exact: down only as far as keeps every sum of gaps finite (each gap
        // below 2^(top + 2), at most n^2 of them), then the distance scaled back, +inf past the
        // doubles (ADR 0692)
        double big = 0;
        foreach (double v in x)
            big = Math.Max(big, Math.Abs(v));
        foreach (double v in y)
            big = Math.Max(big, Math.Abs(v));
        int top = big > 0 ? Math.ILogB(big) : 0;
        long n = Math.Max(x.Length, y.Length);
        int bits = 64 - System.Numerics.BitOperations.LeadingZeroCount((ulong)(n * n));
        int shift = Math.Max(0, top + bits + 2 - 1023);
        double e = 2.0 * EnergyMeanGap(x, y, shift) - EnergyMeanGap(x, x, shift) - EnergyMeanGap(y, y, shift);
        return Math.ScaleB(Math.Max(e, 0.0), shift);
    }

    static double EnergyMeanGap(ReadOnlySpan<double> p, ReadOnlySpan<double> q, int shift)
    {
        double total = 0;
        foreach (double u in p)
        {
            foreach (double v in q)
                total += Math.Abs(Math.ScaleB(u, -shift) - Math.ScaleB(v, -shift));
        }
        return total / ((double)p.Length * q.Length);
    }
}
