namespace SignalForge;

public static partial class Measurements
{
    /// <summary>Horn's information overlap of the records <paramref name="x"/> and
    /// <paramref name="y"/> of values at least 0, each with a value above 0: the information
    /// shared by the two records over its largest value for their totals, from 0 to 1
    /// (conventions: Horn's information overlap; ADR 0574).</summary>
    /// <param name="x">The first record, finite, at least 0, with a value above 0.</param>
    /// <param name="y">The second record, finite, at least 0, with a value above 0, the same
    /// length as x.</param>
    /// <returns>The overlap, from 0 to 1.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double HornOverlap(ReadOnlySpan<double> x, ReadOnlySpan<double> y)
    {
        double m = Math.Max(PiankaTop(x, nameof(x)), PiankaTop(y, nameof(y)));
        if (x.Length != y.Length)
            throw new ArgumentException("x and y must have the same length", nameof(y));
        // scaled by a power of 2, and only so far that the totals and terms stay finite (ADR 0640)
        int bits = 32 - System.Numerics.BitOperations.LeadingZeroCount((uint)x.Length);
        int k = Math.Max(0, Math.ILogB(m) + 1 + bits + 1 - 1023);
        double num = 0, tx = 0, ty = 0;
        for (int i = 0; i < x.Length; i++)
        {
            double a = Math.ScaleB(x[i], -k);
            double b = Math.ScaleB(y[i], -k);
            num += HornTerm(a, b);
            tx += a;
            ty += b;
        }
        if (tx == 0 || ty == 0)
            throw new ArgumentException("x and y are too far apart in size: one sums to 0 at the other's scale", nameof(y));
        return Math.Min(num / HornTerm(tx, ty), 1.0);
    }

    // (a + b) ln(a + b) - a ln a - b ln b without cancellation, and with no ratio past the
    // largest double (ADR 0640); 0 when a or b is 0.
    static double HornTerm(double a, double b)
    {
        if (a == 0 || b == 0)
            return 0;
        double lo = Math.Min(a, b), hi = Math.Max(a, b);
        double r = lo / hi;
        double first = r < 1.1102230246251565e-16 ? lo : hi * Spectral.LogP1(r);
        double q = hi / lo;
        double second = double.IsFinite(q) ? lo * Spectral.LogP1(q) : lo * (Math.Log(hi) - Math.Log(lo));
        return first + second;
    }
}
