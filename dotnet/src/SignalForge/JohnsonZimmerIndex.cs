namespace SignalForge;

public static partial class Measurements
{
    /// <summary>The Johnson–Zimmer index of the <paramref name="pointDistances"/> (from random
    /// points to the nearest individual): n + 1 times the sum of fourth powers over the square
    /// of the sum of squares; 2 on average at random, larger clumped (conventions: The
    /// Johnson–Zimmer index; ADR 0645).</summary>
    /// <param name="pointDistances">The distances from random points to the nearest
    /// individual, finite and at least 0, with a value above 0.</param>
    /// <returns>The Johnson–Zimmer index, in [(n + 1)/n, n + 1].</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double JohnsonZimmerIndex(ReadOnlySpan<double> pointDistances)
    {
        double top = 0;
        foreach (double v in pointDistances)
        {
            if (!double.IsFinite(v) || v < 0)
                throw new ArgumentException("pointDistances must be finite and at least 0", nameof(pointDistances));
            top = Math.Max(top, v);
        }
        if (!(top > 0))
            throw new ArgumentException("pointDistances must have a value above 0", nameof(pointDistances));
        double s1 = 0;
        double s2 = 0;
        foreach (double v in pointDistances)
        {
            double u = v / top;
            double w = u * u;
            s1 += w;
            s2 += w * w;
        }
        int n = pointDistances.Length;
        return Math.Clamp((n + 1.0) * s2 / (s1 * s1), (n + 1.0) / n, n + 1.0);
    }
}
