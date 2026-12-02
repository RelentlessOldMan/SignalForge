namespace SignalForge;

/// <summary>
/// A CFAR detector's result (ADR 0697).
/// </summary>
/// <param name="Thresholds">The threshold for every cell.</param>
/// <param name="Detections">The indices of the cells above their thresholds, in order.</param>
public sealed record CfarDetection(double[] Thresholds, int[] Detections);

public static partial class Dsp
{
    /// <summary>
    /// Cell-averaging CFAR (conventions: Cell-averaging CFAR; ADR 0697): each cell's threshold is
    /// <c>expm1(−ln(pfa)/N)</c> times the sum of its <c>N</c> training cells, up to
    /// <paramref name="train"/> on each side beyond <paramref name="guard"/> guard cells, those
    /// inside the record. A cell is detected when its power is above its threshold.
    /// </summary>
    /// <param name="power">A square-law detector's output, one cell per sample: real, finite and
    /// non-negative, at least <c>2·(guard + train) + 1</c> cells.</param>
    /// <param name="guard">Guard cells on each side, at least 0.</param>
    /// <param name="train">Training cells on each side, at least 1.</param>
    /// <param name="pfa">The false-alarm probability in exponential noise, in (0, 1).</param>
    /// <returns>The thresholds and the detected cells' indices.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static CfarDetection CaCfar(ReadOnlySpan<double> power, int guard, int train, double pfa)
    {
        double[] y = CfarPower(power, guard, train, pfa, out int exponent);
        int size = y.Length;
        var thresholds = new double[size];
        var detections = new List<int>();
        for (int n = 0; n < size; n++)
        {
            int leftStart = Math.Max(n - guard - train, 0), leftEnd = Math.Max(n - guard, 0);
            int rightStart = Math.Min(n + guard + 1, size), rightEnd = Math.Min(n + guard + train + 1, size);
            double left = 0, right = 0;
            for (int i = leftStart; i < leftEnd; i++)
                left += y[i];
            for (int i = rightStart; i < rightEnd; i++)
                right += y[i];
            int count = leftEnd - leftStart + (rightEnd - rightStart);
            double multiplier = Spectral.ExpM1(-Math.Log(pfa) / count);
            if (double.IsInfinity(multiplier))
                throw new ArgumentOutOfRangeException(nameof(pfa), "pfa is too small: the threshold multiplier passes the doubles");
            double threshold = multiplier * (left + right);
            if (y[n] > threshold)
                detections.Add(n);
            thresholds[n] = Math.ScaleB(threshold, exponent);
        }
        return new CfarDetection(thresholds, [.. detections]);
    }

    /// <summary>
    /// Ordered-statistic CFAR (conventions: Ordered-statistic CFAR; ADR 0699): each cell's
    /// threshold is <c>α</c> times the <c>k</c>-th smallest of its <c>N</c> training cells, those
    /// of <see cref="CaCfar"/>, with <c>k = ⌈rank·N/(2·train)⌉</c> and <c>α</c> set so that
    /// exponential noise crosses it with probability <paramref name="pfa"/>. A cell is detected
    /// when its power is above its threshold.
    /// </summary>
    /// <param name="power">A square-law detector's output, one cell per sample: real, finite and
    /// non-negative, at least <c>2·(guard + train) + 1</c> cells.</param>
    /// <param name="guard">Guard cells on each side, at least 0.</param>
    /// <param name="train">Training cells on each side, at least 1.</param>
    /// <param name="rank">The rank among the full <c>2·train</c> training cells, from 1 (the
    /// smallest) to <c>2·train</c> (the largest).</param>
    /// <param name="pfa">The false-alarm probability in exponential noise, in (0, 1).</param>
    /// <returns>The thresholds and the detected cells' indices.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static CfarDetection OsCfar(ReadOnlySpan<double> power, int guard, int train, int rank, double pfa)
    {
        double[] y = CfarPower(power, guard, train, pfa, out int exponent);
        if (rank < 1 || rank > 2 * train)
            throw new ArgumentOutOfRangeException(nameof(rank), "rank must be in [1, 2 train]");
        int size = y.Length;
        double target = -Math.Log(pfa);
        var multipliers = new Dictionary<int, (int K, double Alpha)>();
        var thresholds = new double[size];
        var detections = new List<int>();
        var cells = new List<double>(2 * train);
        for (int n = 0; n < size; n++)
        {
            cells.Clear();
            for (int i = Math.Max(n - guard - train, 0); i < Math.Max(n - guard, 0); i++)
                cells.Add(y[i]);
            for (int i = n + guard + 1; i < Math.Min(n + guard + train + 1, size); i++)
                cells.Add(y[i]);
            int count = cells.Count;
            if (!multipliers.TryGetValue(count, out (int K, double Alpha) m))
            {
                int k = ((rank * count) + (2 * train) - 1) / (2 * train);
                m = (k, OsMultiplier(count, k, target));
                multipliers[count] = m;
            }
            cells.Sort();
            double threshold = m.Alpha * cells[m.K - 1];
            if (y[n] > threshold)
                detections.Add(n);
            thresholds[n] = Math.ScaleB(threshold, exponent);
        }
        return new CfarDetection(thresholds, [.. detections]);
    }

    /// <summary>The <c>α</c> with <c>Σ_{i&lt;k} log1p(α/(cells − i)) = target</c>, by bisection
    /// (conventions: Ordered-statistic CFAR).</summary>
    private static double OsMultiplier(int cells, int k, double target)
    {
        bool Over(double a)
        {
            double sum = 0;
            for (int i = 0; i < k; i++)
                sum += Spectral.LogP1(a / (cells - i));
            return sum > target;
        }
        double lo = 0, hi = 1;
        while (!Over(hi))
        {
            lo = hi;
            hi *= 2;
            if (double.IsInfinity(hi))
                throw new ArgumentOutOfRangeException(nameof(target), "pfa is too small: the threshold multiplier passes the doubles");
        }
        while (true)
        {
            double mid = lo + ((hi - lo) / 2);
            if (mid <= lo || mid >= hi)
                return hi;
            if (Over(mid))
                hi = mid;
            else
                lo = mid;
        }
    }

    /// <summary>A CFAR detector's checked power at its power-of-2 scale, and the exponent it was
    /// scaled by (conventions: Cell-averaging CFAR).</summary>
    private static double[] CfarPower(ReadOnlySpan<double> power, int guard, int train, double pfa, out int exponent)
    {
        if (guard < 0)
            throw new ArgumentOutOfRangeException(nameof(guard), "guard must be non-negative");
        if (train < 1)
            throw new ArgumentOutOfRangeException(nameof(train), "train must be at least 1");
        if (!(pfa > 0 && pfa < 1))
            throw new ArgumentOutOfRangeException(nameof(pfa), "pfa must be in (0, 1)");
        int size = power.Length;
        if (size < (2 * (guard + train)) + 1)
            throw new ArgumentException("power must have at least 2 (guard + train) + 1 cells", nameof(power));
        double top = 0;
        foreach (double v in power)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("power must be finite", nameof(power));
            if (v < 0)
                throw new ArgumentException("power must be non-negative", nameof(power));
            top = Math.Max(top, v);
        }
        // past 2^±200 the power is taken at a power-of-2 scale, so no training sum overflows; the
        // comparisons are made there and the thresholds scaled back, exactly
        exponent = top > 0 ? Math.ILogB(top) : 0;
        if (Math.Abs(exponent) <= 200)
            exponent = 0;
        var y = new double[size];
        for (int i = 0; i < size; i++)
            y[i] = Math.ScaleB(power[i], -exponent);
        return y;
    }
}
