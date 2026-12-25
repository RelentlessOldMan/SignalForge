namespace SignalForge;

/// <summary>
/// A CFAR detector's result (ADR 0697).
/// </summary>
/// <param name="Thresholds">The threshold for every cell.</param>
/// <param name="Detections">The indices of the cells above their thresholds, in order.</param>
public sealed record CfarDetection(double[] Thresholds, int[] Detections);

/// <summary>
/// A two-dimensional CFAR detector's result (ADR 0704).
/// </summary>
/// <param name="Thresholds">The threshold for every cell, rows by columns.</param>
/// <param name="Detections">The cells above their thresholds, in row-major order.</param>
public sealed record CfarDetection2D(double[][] Thresholds, (int Row, int Column)[] Detections);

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
        double[] y = CfarPower(power, guard, train, pfa);
        int size = y.Length;
        var thresholds = new double[size];
        var detections = new List<int>();
        for (int n = 0; n < size; n++)
        {
            int leftStart = Math.Max(n - guard - train, 0), leftEnd = Math.Max(n - guard, 0);
            int rightStart = Math.Min(n + guard + 1, size), rightEnd = Math.Min(n + guard + train + 1, size);
            // the training cells at the scale of their own largest (ADR 0965)
            int exponent = CfarExponent(Math.Max(CfarTop(y, leftStart, leftEnd), CfarTop(y, rightStart, rightEnd)));
            double left = CfarSum(y, leftStart, leftEnd, exponent), right = CfarSum(y, rightStart, rightEnd, exponent);
            int count = leftEnd - leftStart + (rightEnd - rightStart);
            double multiplier = Spectral.ExpM1(-Math.Log(pfa) / count);
            if (double.IsInfinity(multiplier))
                throw new ArgumentOutOfRangeException(nameof(pfa), "pfa is too small: the threshold multiplier passes the doubles");
            if (CfarAbove(y[n], multiplier, left + right, exponent))
                detections.Add(n);
            thresholds[n] = CfarScaleBack(multiplier, left + right, exponent);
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
        double[] y = CfarPower(power, guard, train, pfa);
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
                int k = (int)((((long)rank * count) + (2 * train) - 1) / (2 * train)); // rank·count passes int past N = 46340
                m = (k, OsMultiplier(count, k, target));
                if (double.IsInfinity(m.Alpha))
                    throw new ArgumentOutOfRangeException(nameof(pfa), "pfa is too small: the threshold multiplier passes the doubles");
                multipliers[count] = m;
            }
            cells.Sort();
            // the k-th cell unscaled, as order does not depend on scale (ADR 0965)
            if (CfarAbove(y[n], m.Alpha, cells[m.K - 1], 0))
                detections.Add(n);
            thresholds[n] = CfarScaleBack(m.Alpha, cells[m.K - 1], 0);
        }
        return new CfarDetection(thresholds, [.. detections]);
    }

    /// <summary>The CFAR multiplier where <paramref name="over"/> turns true, by bisection, or
    /// +∞ when it passes the doubles (conventions: Ordered-statistic CFAR).</summary>
    private static double CfarBisect(Func<double, bool> over)
    {
        double lo = 0, hi = 1;
        while (!over(hi))
        {
            if (hi == double.MaxValue)
                return double.PositiveInfinity;
            lo = hi;
            hi = Math.Min(2 * hi, double.MaxValue); // past 2^1023 the last step is to the largest double (ADR 0707)
        }
        while (true)
        {
            double mid = lo + ((hi - lo) / 2);
            if (mid <= lo || mid >= hi)
                return hi;
            if (over(mid))
                hi = mid;
            else
                lo = mid;
        }
    }

    /// <summary>The <c>α</c> with <c>Σ_{i&lt;k} log1p(α/(cells − i)) = target</c> (conventions:
    /// Ordered-statistic CFAR).</summary>
    private static double OsMultiplier(int cells, int k, double target) =>
        CfarBisect(a =>
        {
            double sum = 0;
            for (int i = 0; i < k; i++)
                sum += Spectral.LogP1(a / (cells - i));
            return sum > target;
        });

    /// <summary>
    /// Greatest-of CFAR (conventions: Greatest-of and smallest-of CFAR; ADR 0700): each cell's
    /// threshold is <c>α</c> times the greater of its two sides' mean training power, the training
    /// cells of <see cref="CaCfar"/>, with <c>α</c> set so that exponential noise crosses it with
    /// probability <paramref name="pfa"/>. A cell with one side uses <see cref="CaCfar"/>'s
    /// threshold. A cell is detected when its power is above its threshold.
    /// </summary>
    /// <param name="power">A square-law detector's output, one cell per sample: real, finite and
    /// non-negative, at least <c>2·(guard + train) + 1</c> cells.</param>
    /// <param name="guard">Guard cells on each side, at least 0.</param>
    /// <param name="train">Training cells on each side, at least 1.</param>
    /// <param name="pfa">The false-alarm probability in exponential noise, in (0, 1).</param>
    /// <returns>The thresholds and the detected cells' indices.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static CfarDetection GoCfar(ReadOnlySpan<double> power, int guard, int train, double pfa) =>
        GoSoCfar(power, guard, train, pfa, true);

    /// <summary>
    /// Smallest-of CFAR (conventions: Greatest-of and smallest-of CFAR; ADR 0700): each cell's
    /// threshold is <c>α</c> times the smaller of its two sides' mean training power, the training
    /// cells of <see cref="CaCfar"/>, with <c>α</c> set so that exponential noise crosses it with
    /// probability <paramref name="pfa"/>. A cell with one side uses <see cref="CaCfar"/>'s
    /// threshold. A cell is detected when its power is above its threshold.
    /// </summary>
    /// <param name="power">A square-law detector's output, one cell per sample: real, finite and
    /// non-negative, at least <c>2·(guard + train) + 1</c> cells.</param>
    /// <param name="guard">Guard cells on each side, at least 0.</param>
    /// <param name="train">Training cells on each side, at least 1.</param>
    /// <param name="pfa">The false-alarm probability in exponential noise, in (0, 1).</param>
    /// <returns>The thresholds and the detected cells' indices.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static CfarDetection SoCfar(ReadOnlySpan<double> power, int guard, int train, double pfa) =>
        GoSoCfar(power, guard, train, pfa, false);

    private static CfarDetection GoSoCfar(ReadOnlySpan<double> power, int guard, int train, double pfa, bool greatest)
    {
        double[] y = CfarPower(power, guard, train, pfa);
        int size = y.Length;
        double logPfa = Math.Log(pfa);
        var multipliers = new Dictionary<(int, int), double>();
        var thresholds = new double[size];
        var detections = new List<int>();
        for (int n = 0; n < size; n++)
        {
            int leftStart = Math.Max(n - guard - train, 0), leftEnd = Math.Max(n - guard, 0);
            int rightStart = Math.Min(n + guard + 1, size), rightEnd = Math.Min(n + guard + train + 1, size);
            // each side at the scale of its own largest cell, so a small side's mean is kept
            // beside a far larger one (ADR 0965)
            int leftExponent = CfarExponent(CfarTop(y, leftStart, leftEnd));
            int rightExponent = CfarExponent(CfarTop(y, rightStart, rightEnd));
            double left = CfarSum(y, leftStart, leftEnd, leftExponent), right = CfarSum(y, rightStart, rightEnd, rightExponent);
            int p = leftEnd - leftStart, q = rightEnd - rightStart;
            var key = (Math.Min(p, q), Math.Max(p, q));
            if (!multipliers.TryGetValue(key, out double alpha))
            {
                alpha = key.Item1 == 0
                    ? Spectral.ExpM1(-logPfa / key.Item2)
                    : GoSoMultiplier(key.Item1, key.Item2, logPfa, greatest);
                if (double.IsInfinity(alpha))
                    throw new ArgumentOutOfRangeException(nameof(pfa), "pfa is too small: the threshold multiplier passes the doubles");
                multipliers[key] = alpha;
            }
            double value;
            int exponent;
            if (key.Item1 == 0)
            {
                (value, exponent) = p > 0 ? (left, leftExponent) : (right, rightExponent);
            }
            else
            {
                double leftMean = left / p, rightMean = right / q;
                // the right side where its mean is the greater (greatest-of) or the smaller
                // (smallest-of); at a tie the two are the same number
                bool rightWins = greatest
                    ? CfarGreater(rightMean, rightExponent, leftMean, leftExponent)
                    : CfarGreater(leftMean, leftExponent, rightMean, rightExponent);
                (value, exponent) = rightWins ? (rightMean, rightExponent) : (leftMean, leftExponent);
            }
            if (CfarAbove(y[n], alpha, value, exponent))
                detections.Add(n);
            thresholds[n] = CfarScaleBack(alpha, value, exponent);
        }
        return new CfarDetection(thresholds, [.. detections]);
    }

    /// <summary>The log of greatest-of or smallest-of CFAR's false-alarm probability with
    /// <paramref name="p"/> and <paramref name="q"/> training cells a side and multiplier
    /// <paramref name="a"/> (conventions: Greatest-of and smallest-of CFAR).</summary>
    private static double GoSoLogPfa(int p, int q, double a, bool greatest)
    {
        Span<double> parts = stackalloc double[2];
        for (int side = 0; side < 2; side++)
        {
            int u = side == 0 ? p : q, v = side == 0 ? q : p;
            double t = -u * Spectral.LogP1((v + a) / u);
            if (greatest)
            {
                for (int j = 1; j <= v; j++)
                    t += Math.Log((u + j - 1.0) * v / (j * (u + v + a)));
                double total = 1, step = 0;
                for (int j = v + 1; ; j++)
                {
                    step += Math.Log((u + j - 1.0) * v / (j * (u + v + a)));
                    double grown = total + Math.Exp(step);
                    if (grown == total)
                        break;
                    total = grown;
                }
                parts[side] = t + Math.Log(total);
            }
            else
            {
                var logs = new double[v];
                logs[0] = t;
                for (int j = 1; j < v; j++)
                {
                    t += Math.Log((u + j - 1.0) * v / (j * (u + v + a)));
                    logs[j] = t;
                }
                double top = logs.Max(), total = 0;
                foreach (double x in logs)
                    total += Math.Exp(x - top);
                parts[side] = top + Math.Log(total);
            }
        }
        double big = Math.Max(parts[0], parts[1]), small = Math.Min(parts[0], parts[1]);
        return big + Spectral.LogP1(Math.Exp(small - big));
    }

    /// <summary>The multiplier of greatest-of or smallest-of CFAR (conventions: Greatest-of and
    /// smallest-of CFAR).</summary>
    private static double GoSoMultiplier(int p, int q, double logPfa, bool greatest) =>
        CfarBisect(a => GoSoLogPfa(p, q, a, greatest) < logPfa);

    /// <summary>A CFAR detector's checked power (conventions: Cell-averaging CFAR).</summary>
    private static double[] CfarPower(ReadOnlySpan<double> power, int guard, int train, double pfa)
    {
        if (guard < 0)
            throw new ArgumentOutOfRangeException(nameof(guard), "guard must be non-negative");
        if (train < 1)
            throw new ArgumentOutOfRangeException(nameof(train), "train must be at least 1");
        if (!(pfa > 0 && pfa < 1))
            throw new ArgumentOutOfRangeException(nameof(pfa), "pfa must be in (0, 1)");
        int size = power.Length;
        if (size < (2 * ((long)guard + train)) + 1) // guard + train may pass int
            throw new ArgumentException("power must have at least 2 (guard + train) + 1 cells", nameof(power));
        foreach (double v in power)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("power must be finite", nameof(power));
            if (v < 0)
                throw new ArgumentException("power must be non-negative", nameof(power));
        }
        return power.ToArray();
    }

    /// <summary>The largest of <c>y[start … end − 1]</c>, 0 when there are none.</summary>
    private static double CfarTop(double[] y, int start, int end)
    {
        double top = 0;
        for (int i = start; i < end; i++)
            top = Math.Max(top, y[i]);
        return top;
    }

    /// <summary>The sum of <c>y[start … end − 1]</c> times <c>2^−exponent</c>, first to
    /// last.</summary>
    private static double CfarSum(double[] y, int start, int end, int exponent)
    {
        double sum = 0;
        for (int i = start; i < end; i++)
            sum += Math.ScaleB(y[i], -exponent);
        return sum;
    }

    /// <summary>Whether <paramref name="x"/> is above <c>m·m_S·2^(j + j_S + e)</c>, the threshold
    /// of <see cref="CfarScaleBack"/> before it is rounded to the doubles, compared exactly (ADR
    /// 0965).</summary>
    private static bool CfarAbove(double x, double multiplier, double sum, int exponent)
    {
        if (x == 0)
            return false;
        if (sum == 0)
            return true;
        int j = Math.ILogB(multiplier), js = Math.ILogB(sum), jx = Math.ILogB(x);
        // m·m_S is in [1, 4) and x's mantissa in [1, 2): two binades apart decides, and inside
        // that the shifted mantissa is exact
        int d = Math.Clamp(jx - j - js - exponent, -3, 3);
        return Math.ScaleB(Math.ScaleB(x, -jx), d) > Math.ScaleB(multiplier, -j) * Math.ScaleB(sum, -js);
    }

    /// <summary>Whether <c>a·2^ea &gt; b·2^eb</c>, exactly, for <c>a, b ≥ 0</c> (ADR
    /// 0965).</summary>
    private static bool CfarGreater(double a, int ea, double b, int eb)
    {
        if (a == 0 || b == 0)
            return a > b;
        int ja = Math.ILogB(a) + ea, jb = Math.ILogB(b) + eb;
        return ja != jb ? ja > jb : Math.ScaleB(a, -Math.ILogB(a)) > Math.ScaleB(b, -Math.ILogB(b));
    }

    /// <summary>The threshold <c>k·s·2^e</c> from a multiplier and a training sum taken at the
    /// scale <c>2^−e</c>: both exponents join <c>e</c>, so a product past the doubles at that scale
    /// is finite where the threshold is, and a subnormal sum is not rounded there (ADRs 0706,
    /// 0708).</summary>
    private static double CfarScaleBack(double multiplier, double sum, int exponent)
    {
        if (multiplier == 0 || sum == 0)
            return 0;
        int j = Math.ILogB(multiplier), js = Math.ILogB(sum);
        return Math.ScaleB(Math.ScaleB(multiplier, -j) * Math.ScaleB(sum, -js), j + js + exponent);
    }

    /// <summary>The power-of-2 exponent training cells are taken at, from their largest value:
    /// its exponent past <c>2^±200</c>, else 0 (conventions: Cell-averaging CFAR; ADRs 0697,
    /// 0965).</summary>
    private static int CfarExponent(double top)
    {
        // past 2^±200 the cells are taken at a power-of-2 scale, so no training sum overflows or
        // loses its bits, and the thresholds scaled back, exactly
        int exponent = top > 0 ? Math.ILogB(top) : 0;
        return Math.Abs(exponent) <= 200 ? 0 : exponent;
    }

    /// <summary>Checked 2-D CFAR power (conventions: Two-dimensional cell-averaging
    /// CFAR).</summary>
    private static double[][] CfarMap(double[][] power, (int Rows, int Columns) guard, (int Rows, int Columns) train, double pfa)
    {
        ArgumentNullException.ThrowIfNull(power);
        var (gr, gc) = guard;
        var (tr, tc) = train;
        if (gr < 0 || gc < 0)
            throw new ArgumentOutOfRangeException(nameof(guard), "guard must be non-negative");
        if (tr < 0 || tc < 0)
            throw new ArgumentOutOfRangeException(nameof(train), "train must be non-negative");
        if (tr == 0 && tc == 0)
            throw new ArgumentOutOfRangeException(nameof(train), "train must not be (0, 0)");
        if (!(pfa > 0 && pfa < 1))
            throw new ArgumentOutOfRangeException(nameof(pfa), "pfa must be in (0, 1)");
        int rows = power.Length, cols = rows > 0 ? power[0]?.Length ?? 0 : 0;
        foreach (double[] row in power)
        {
            if (row is null || row.Length != cols)
                throw new ArgumentException("power's rows must all be the same length", nameof(power));
            foreach (double v in row)
            {
                if (!double.IsFinite(v))
                    throw new ArgumentException("power must be finite", nameof(power));
                if (v < 0)
                    throw new ArgumentException("power must be non-negative", nameof(power));
            }
        }
        if (rows < (2 * ((long)gr + tr)) + 1 || cols < (2 * ((long)gc + tc)) + 1) // as may the windows
            throw new ArgumentException("power must have at least 2 (guard + train) + 1 rows and as many columns, each way", nameof(power));
        var y = new double[rows][];
        for (int r = 0; r < rows; r++)
            y[r] = (double[])power[r].Clone();
        return y;
    }

    /// <summary>
    /// Two-dimensional cell-averaging CFAR (conventions: Two-dimensional cell-averaging CFAR; ADR
    /// 0704): each cell's threshold is <c>expm1(−ln(pfa)/N)</c> times the sum of its <c>N</c>
    /// training cells, a window of <c>guard + train</c> cells a side, rows and columns, with the
    /// <paramref name="guard"/> rectangle round the cell cut out, those inside the map. A cell is
    /// detected when its power is above its threshold.
    /// </summary>
    /// <param name="power">A map of a square-law detector's output, rows by columns, all rows the
    /// same length: real, finite and non-negative, at least <c>2·(guard + train) + 1</c> cells
    /// each way.</param>
    /// <param name="guard">Guard cells on each side, rows and columns, each at least 0.</param>
    /// <param name="train">Training cells on each side beyond the guard cells, rows and columns,
    /// each at least 0, not both 0.</param>
    /// <param name="pfa">The false-alarm probability in exponential noise, in (0, 1).</param>
    /// <returns>The thresholds and the detected cells, in row-major order.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static CfarDetection2D CaCfar2D(double[][] power, (int Rows, int Columns) guard, (int Rows, int Columns) train, double pfa)
    {
        double[][] y = CfarMap(power, guard, train, pfa);
        var (gr, gc) = guard;
        var (tr, tc) = train;
        int rows = y.Length, cols = y[0].Length;
        int pr = gr + tr, pc = gc + tc;
        // rectangles as (first row, rows, first column, columns) from the cell: the rows above the
        // guard rows and below, across the window, then the guard rows left and right of the guard
        (int R0, int H, int C0, int W)[] parts =
        [
            (-pr, tr, -pc, (2 * pc) + 1),
            (gr + 1, tr, -pc, (2 * pc) + 1),
            (-gr, (2 * gr) + 1, -pc, tc),
            (-gr, (2 * gr) + 1, gc + 1, tc),
        ];
        double logPfa = Math.Log(pfa);
        var multipliers = new Dictionary<int, double>();
        var thresholds = new double[rows][];
        var detections = new List<(int Row, int Column)>();
        for (int r = 0; r < rows; r++)
        {
            thresholds[r] = new double[cols];
            for (int c = 0; c < cols; c++)
            {
                // the training cells at the scale of their own largest (ADR 0965)
                double top = 0;
                foreach (var (r0, h, c0, w) in parts)
                {
                    for (int i = Math.Max(r + r0, 0); i < Math.Min(r + r0 + h, rows); i++)
                        top = Math.Max(top, CfarTop(y[i], Math.Max(c + c0, 0), Math.Min(c + c0 + w, cols)));
                }
                int exponent = CfarExponent(top);
                double sum = 0;
                int count = 0;
                foreach (var (r0, h, c0, w) in parts)
                {
                    int i0 = Math.Max(r + r0, 0), i1 = Math.Min(r + r0 + h, rows);
                    int j0 = Math.Max(c + c0, 0), j1 = Math.Min(c + c0 + w, cols);
                    double part = 0;
                    for (int i = i0; i < i1; i++)
                    {
                        for (int j = j0; j < j1; j++)
                            part += Math.ScaleB(y[i][j], -exponent);
                    }
                    sum += part;
                    count += Math.Max(i1 - i0, 0) * Math.Max(j1 - j0, 0);
                }
                if (!multipliers.TryGetValue(count, out double multiplier))
                {
                    multiplier = Spectral.ExpM1(-logPfa / count);
                    if (double.IsInfinity(multiplier))
                        throw new ArgumentOutOfRangeException(nameof(pfa), "pfa is too small: the threshold multiplier passes the doubles");
                    multipliers[count] = multiplier;
                }
                if (CfarAbove(y[r][c], multiplier, sum, exponent))
                    detections.Add((r, c));
                thresholds[r][c] = CfarScaleBack(multiplier, sum, exponent);
            }
        }
        return new CfarDetection2D(thresholds, [.. detections]);
    }

    /// <summary>
    /// Two-dimensional ordered-statistic CFAR (conventions: Two-dimensional ordered-statistic
    /// CFAR; ADR 0705): each cell's threshold is <c>α</c> times the <c>k</c>-th smallest of its
    /// <c>N</c> training cells, those of <see cref="CaCfar2D"/>, with
    /// <c>k = ⌈rank·N/N_full⌉</c>, <c>N_full</c> the training cells of a full window, and
    /// <c>α</c> as in <see cref="OsCfar"/>. A cell is detected when its power is above its
    /// threshold.
    /// </summary>
    /// <param name="power">A map of a square-law detector's output, rows by columns, all rows the
    /// same length: real, finite and non-negative, at least <c>2·(guard + train) + 1</c> cells
    /// each way.</param>
    /// <param name="guard">Guard cells on each side, rows and columns, each at least 0.</param>
    /// <param name="train">Training cells on each side beyond the guard cells, rows and columns,
    /// each at least 0, not both 0.</param>
    /// <param name="rank">The rank among the <c>N_full</c> training cells of a full window, from
    /// 1 (the smallest) to <c>N_full</c> (the largest).</param>
    /// <param name="pfa">The false-alarm probability in exponential noise, in (0, 1).</param>
    /// <returns>The thresholds and the detected cells, in row-major order.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static CfarDetection2D OsCfar2D(double[][] power, (int Rows, int Columns) guard, (int Rows, int Columns) train, int rank, double pfa)
    {
        double[][] y = CfarMap(power, guard, train, pfa);
        var (gr, gc) = guard;
        var (tr, tc) = train;
        int rows = y.Length, cols = y[0].Length;
        int pr = gr + tr, pc = gc + tc;
        int full = (((2 * pr) + 1) * ((2 * pc) + 1)) - (((2 * gr) + 1) * ((2 * gc) + 1));
        if (rank < 1 || rank > full)
            throw new ArgumentOutOfRangeException(nameof(rank), "rank must be in [1, N_full], the training cells of a full window");
        double target = -Math.Log(pfa);
        var multipliers = new Dictionary<int, (int K, double Alpha)>();
        var thresholds = new double[rows][];
        var detections = new List<(int Row, int Column)>();
        var cells = new List<double>(full);
        for (int r = 0; r < rows; r++)
        {
            thresholds[r] = new double[cols];
            for (int c = 0; c < cols; c++)
            {
                cells.Clear();
                for (int i = Math.Max(r - pr, 0); i <= Math.Min(r + pr, rows - 1); i++)
                {
                    bool guardRow = Math.Abs(i - r) <= gr;
                    for (int j = Math.Max(c - pc, 0); j <= Math.Min(c + pc, cols - 1); j++)
                    {
                        if (!guardRow || Math.Abs(j - c) > gc)
                            cells.Add(y[i][j]);
                    }
                }
                int count = cells.Count;
                if (!multipliers.TryGetValue(count, out (int K, double Alpha) m))
                {
                    int k = (int)((((long)rank * count) + full - 1) / full);
                    m = (k, OsMultiplier(count, k, target));
                    if (double.IsInfinity(m.Alpha))
                        throw new ArgumentOutOfRangeException(nameof(pfa), "pfa is too small: the threshold multiplier passes the doubles");
                    multipliers[count] = m;
                }
                cells.Sort();
                // the k-th cell unscaled and compared exactly, as in OsCfar (ADR 0965)
                if (CfarAbove(y[r][c], m.Alpha, cells[m.K - 1], 0))
                    detections.Add((r, c));
                thresholds[r][c] = CfarScaleBack(m.Alpha, cells[m.K - 1], 0);
            }
        }
        return new CfarDetection2D(thresholds, [.. detections]);
    }
}
