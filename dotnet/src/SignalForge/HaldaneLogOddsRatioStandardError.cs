namespace SignalForge;

public static partial class Measurements
{
    /// <summary>Woolf's standard error of the Haldane log odds ratio of two binary records of
    /// 0 and 1: sqrt of the sum of 1/(cell + 1/2) over the four cells, defined for every table
    /// (conventions: the standard error of the Haldane log odds ratio; ADR 0497).</summary>
    /// <param name="truth">The first record, 0 or 1; at least 1.</param>
    /// <param name="decision">The second record, 0 or 1; the same length as
    /// <paramref name="truth"/>.</param>
    /// <returns>The standard error, above 0.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double HaldaneLogOddsRatioStandardError(ReadOnlySpan<double> truth, ReadOnlySpan<double> decision)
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
        Int128 ka = (2 * tp) + 1, kb = (2 * fn) + 1, kc = (2 * fp) + 1, kd = (2 * tn) + 1;
        Int128 num = 2 * ((kb * kc * kd) + (ka * kc * kd) + (ka * kb * kd) + (ka * kb * kc));
        return Math.Sqrt((double)num / (double)(ka * kb * kc * kd));
    }
}
