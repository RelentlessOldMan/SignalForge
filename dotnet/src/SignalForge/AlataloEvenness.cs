namespace SignalForge;

public static partial class Measurements
{
    /// <summary>Alatalo's evenness of a record of values at least 0 with at least 2 above 0:
    /// the Hill number of order 2 less 1 over that of order 1 less 1, above 0 and at most 1
    /// (conventions: Alatalo's evenness; ADR 0537).</summary>
    /// <param name="samples">Real values, finite, at least 0, at least 2 above 0.</param>
    /// <returns>Alatalo's evenness, above 0 and at most 1.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double AlataloEvenness(ReadOnlySpan<double> samples)
    {
        int n = samples.Length;
        if (n < 1)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        samples = ScaledToLargest(samples);
        // rest[i]: the sum of every value but samples[i], before it in order and after it from
        // the end, so 1 − s and −ln s never subtract from 1 next to a dominant share (ADR 0649)
        double[] rest = new double[n];
        double total = 0;
        for (int i = 0; i < n; i++)
        {
            double v = samples[i];
            if (!double.IsFinite(v))
                throw new ArgumentException("samples must be finite", nameof(samples));
            if (v < 0)
                throw new ArgumentException("samples must be at least 0", nameof(samples));
            rest[i] = total;
            total += v;
        }
        if (!(total > 0))
            throw new ArgumentException("samples must not all be 0", nameof(samples));
        double after = 0;
        for (int i = n - 1; i >= 0; i--)
        {
            rest[i] += after;
            after += samples[i];
        }
        double sq = 0;
        double num = 0;
        double ent = 0;
        int positive = 0;
        for (int i = 0; i < n; i++)
        {
            double v = samples[i];
            double share = v / total;
            sq += share * share;
            num += share * (rest[i] / total);
            if (share > 0)
            {
                ent += share * (rest[i] >= v ? Math.Log(total) - Math.Log(v) : Spectral.LogP1(rest[i] / v));
                positive++;
            }
        }
        if (positive < 2)
            throw new ArgumentException("samples must have at least 2 values above 0", nameof(samples));
        return num / sq / Spectral.ExpM1(ent);
    }
}
