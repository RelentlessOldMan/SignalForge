namespace SignalForge;

public static partial class Measurements
{
    /// <summary>The Wald z of the risk difference of two binary records of 0 and 1, the
    /// decision as the exposure: the risk difference over its standard error, any real value
    /// (conventions: the Wald z of the risk difference; ADR 0503).</summary>
    /// <param name="truth">The first record, 0 or 1; at least 1.</param>
    /// <param name="decision">The second record, 0 or 1; the same length as
    /// <paramref name="truth"/>.</param>
    /// <returns>The Wald z.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double RiskDifferenceWaldZ(ReadOnlySpan<double> truth, ReadOnlySpan<double> decision)
    {
        if (truth.Length != decision.Length)
            throw new ArgumentException("truth and decision must be the same length", nameof(decision));
        if (truth.Length < 1)
            throw new ArgumentException("truth and decision must not be empty", nameof(truth));
        Int128 tp = 0, fn = 0, fp = 0; // products of three or four counts pass 2^63 (ADR 0643)
        for (int i = 0; i < truth.Length; i++)
        {
            double t = truth[i], d = decision[i];
            if (t is not (0 or 1))
                throw new ArgumentException("truth must hold only 0 and 1", nameof(truth));
            if (d is not (0 or 1))
                throw new ArgumentException("decision must hold only 0 and 1", nameof(decision));
            if (t == 1 && d == 1)
                tp++;
            else if (t == 1)
                fn++;
            else if (d == 1)
                fp++;
        }
        Int128 tn = truth.Length - tp - fn - fp;
        if (tp + fp == 0 || fn + tn == 0)
            throw new ArgumentException("the decision must hold both 0 and 1", nameof(decision));
        Int128 ka = tp + fp, kb = fn + tn;
        double v = ((double)(tp * fp) / (double)(ka * ka * ka)) + ((double)(fn * tn) / (double)(kb * kb * kb));
        if (v == 0)
            throw new ArgumentException("the standard error must be nonzero", nameof(truth));
        return (double)((tp * tn) - (fn * fp)) / (double)(ka * kb) / Math.Sqrt(v);
    }
}
