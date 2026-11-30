namespace SignalForge;

public static partial class Measurements
{
    /// <summary>The abundance-gradient part of the Bray-Curtis dissimilarity of the records
    /// <paramref name="x"/> and <paramref name="y"/> of values at least 0, each with a value
    /// above 0: BrayCurtis - BrayCurtisBalanced, from 0 to 1 (conventions: abundance-gradient
    /// part of the Bray-Curtis dissimilarity; ADR 0583).</summary>
    /// <param name="x">The first record, finite, at least 0, with a value above 0.</param>
    /// <param name="y">The second record, finite, at least 0, with a value above 0, the same
    /// length as x.</param>
    /// <returns>The abundance-gradient part, from 0 to 1.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double BrayCurtisGradient(ReadOnlySpan<double> x, ReadOnlySpan<double> y)
    {
        double m = Math.Max(PiankaTop(x, nameof(x)), PiankaTop(y, nameof(y)));
        if (x.Length != y.Length)
            throw new ArgumentException("x and y must have the same length", nameof(y));
        // scaled by a power of 2, and only so far that the totals stay finite (ADR 0641)
        int bits = 32 - System.Numerics.BitOperations.LeadingZeroCount((uint)x.Length);
        int k = Math.Max(0, Math.ILogB(m) + 1 + bits + 1 - 1023);
        double shared = 0, onlyX = 0, onlyY = 0;
        for (int i = 0; i < x.Length; i++)
        {
            double a = Math.ScaleB(x[i], -k);
            double b = Math.ScaleB(y[i], -k);
            double lo = Math.Min(a, b);
            shared += lo;
            onlyX += a - lo;
            onlyY += b - lo;
        }
        if (shared + onlyX == 0 || shared + onlyY == 0)
            throw new ArgumentException("x and y are too far apart in size: one sums to 0 at the other's scale", nameof(y));
        double least = Math.Min(onlyX, onlyY);
        // two ratios, so no product leaves the double range (ADR 0641)
        double gap = Math.Abs(onlyX - onlyY) / (2.0 * shared + (onlyX + onlyY));
        return gap * (shared / (shared + least));
    }
}
