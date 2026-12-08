using System.Runtime.CompilerServices;

namespace SignalForge;

public static partial class Dsp
{
    /// <summary>Cleveland's robust locally weighted polynomial of <paramref name="degree"/> 0, 1 (LOWESS) or 2
    /// (LOESS) over windows of <paramref name="span"/> samples, with <paramref name="iterations"/> bisquare
    /// robustness passes (conventions: LOWESS; ADRs 0713, 0728).</summary>
    /// <param name="samples">Finite samples at 0, 1, …, at least 2.</param>
    /// <param name="span">The number of samples in each window, from 2 to the number of samples.</param>
    /// <param name="iterations">The number of robustness passes, at least 0.</param>
    /// <param name="degree">The degree of the local polynomial: 0, 1 or 2.</param>
    /// <returns>The smoothed values, one per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or the fit exceeds the largest double.</exception>
    public static double[] Lowess(ReadOnlySpan<double> samples, int span, int iterations = 3, int degree = 1) =>
        LowessCore(samples, null, span, iterations, degree);

    /// <summary>Cleveland's robust locally weighted polynomial of <paramref name="degree"/> 0, 1 (LOWESS) or 2
    /// (LOESS) over windows of <paramref name="span"/> samples at <paramref name="positions"/>, with
    /// <paramref name="iterations"/> bisquare robustness passes (conventions: LOWESS; ADRs 0713, 0728, 0733,
    /// 0734, 0735, 0737, 0738).</summary>
    /// <param name="samples">Finite samples, at least 2.</param>
    /// <param name="positions">The samples' finite, nondecreasing positions, one per sample; ties allowed.</param>
    /// <param name="span">The number of samples in each window, from 2 to the number of samples.</param>
    /// <param name="iterations">The number of robustness passes, at least 0.</param>
    /// <param name="degree">The degree of the local polynomial: 0, 1 or 2.</param>
    /// <returns>The smoothed values, one per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or the fit exceeds the largest double.</exception>
    public static double[] Lowess(ReadOnlySpan<double> samples, ReadOnlySpan<double> positions, int span, int iterations = 3, int degree = 1) =>
        LowessCore(samples, positions.ToArray(), span, iterations, degree);

    /// <summary>The LOWESS span of a <paramref name="fraction"/> of <paramref name="length"/> samples:
    /// <c>floor(fraction·length + 2^-23)</c> in exact arithmetic, at least 2 and at most <paramref name="length"/>,
    /// so that 0.3 of 10 is 3 (conventions: LOWESS; ADR 0748).</summary>
    /// <param name="fraction">The fraction of the samples in each window, above 0 and at most 1.</param>
    /// <param name="length">The number of samples, at least 2.</param>
    /// <returns>The span, for <see cref="Lowess(ReadOnlySpan{double}, int, int, int)"/>.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static int LowessSpan(double fraction, int length)
    {
        if (!(fraction > 0 && fraction <= 1))
            throw new ArgumentException("fraction must be above 0 and at most 1", nameof(fraction));
        if (length < 2)
            throw new ArgumentException("length must be at least 2", nameof(length));
        // fraction = m 2^-q exactly, q at least 52, and m·length below 2^84. Below 2^-67 (q above 120,
        // subnormals among them), fraction·length + 2^-23 is below 1 for any length: 2. At most length:
        // fraction is at most 1, so fraction·length + 2^-23 is below length + 1.
        long bits = BitConverter.DoubleToInt64Bits(fraction);
        int q = 1075 - (int)(bits >> 52);
        if (q > 120)
            return 2;
        ulong m = ((ulong)bits & ((1UL << 52) - 1)) | (1UL << 52);
        UInt128 k = ((UInt128)m * (ulong)length + ((UInt128)1 << (q - 23))) >> q;
        return (int)UInt128.Max(k, 2);
    }

    private static double[] LowessCore(ReadOnlySpan<double> samples, double[]? positions, int span, int iterations, int degree)
    {
        int n = samples.Length, k = span;
        if (n < 2)
            throw new ArgumentException("there must be at least 2 samples", nameof(samples));
        double peak = 0;
        foreach (double v in samples)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("samples must be finite", nameof(samples));
            peak = Math.Max(peak, Math.Abs(v));
        }
        if (k < 2 || k > n)
            throw new ArgumentOutOfRangeException(nameof(span), "span must be from 2 to the number of samples");
        ArgumentOutOfRangeException.ThrowIfNegative(iterations);
        if (degree is < 0 or > 2)
            throw new ArgumentOutOfRangeException(nameof(degree), "degree must be 0, 1 or 2");
        double[]? pos = positions;
        int[] starts = [];
        bool[] half = [];
        if (pos is not null)
        {
            if (pos.Length != n)
                throw new ArgumentException("positions must have one value per sample", nameof(positions));
            // every position finite before their order, as Python checks
            foreach (double v in pos)
            {
                if (!double.IsFinite(v))
                    throw new ArgumentException("positions must be finite", nameof(positions));
            }
            for (int i = 1; i < n; i++)
            {
                if (pos[i] < pos[i - 1])
                    throw new ArgumentException("positions must be nondecreasing", nameof(positions));
            }
            (starts, half) = LowessWindows(pos, k);
        }
        // at a power-of-2 scale near 1, so no sum can overflow; the result scales back exactly
        int e = peak > 0 ? Math.ILogB(peak) + 1 : 0;
        var y = new double[n];
        double top = 0;
        for (int i = 0; i < n; i++)
        {
            y[i] = Math.ScaleB(samples[i], -e);
            top = Math.Max(top, Math.Abs(y[i]));
        }
        double stop = Math.ScaleB(top, -36);
        var delta = new double[n];
        Array.Fill(delta, 1.0);
        var fit = new double[n];
        // the tricube of an interior window at the indices, the same for every one; a window's offsets and weights at
        // positions, taken once and read by each solve
        double[] interior = LowessInterior(k);
        var ds = new double[k];
        var ws = new double[k];
        for (int step = 0; ; step++)
        {
            for (int i = 0; i < n; i++)
            {
                fit[i] = pos is null
                    ? LowessFit(y, delta, k, degree, i, interior)
                    : LowessFitAt(y, delta, pos, starts[i], half[i], k, degree, i, ds, ws);
            }
            if (step == iterations)
                break;
            var r = new double[n];
            var a = new double[n];
            for (int i = 0; i < n; i++)
            {
                r[i] = y[i] - fit[i];
                a[i] = Math.Abs(r[i]);
            }
            Array.Sort(a);
            double s6 = 6.0 * (n % 2 == 1 ? a[n / 2] : (a[n / 2 - 1] + a[n / 2]) / 2);
            if (s6 <= stop)
                break;
            for (int i = 0; i < n; i++)
            {
                double u = r[i] / s6;
                delta[i] = Math.Abs(u) < 1 ? (1.0 - u * u) * (1.0 - u * u) : 0.0;
            }
        }
        for (int i = 0; i < n; i++)
        {
            double f = fit[i];
            fit[i] = Math.ScaleB(f, e);
            // a fit past the largest double by no more than LOWESS's rounding, 2⁻⁴⁶ + k 2⁻⁵² of it (exact), is that
            // double (ADRs 0732, 0734)
            if (double.IsInfinity(fit[i]) && Math.Abs(Math.ScaleB(f, e - 1024)) <= 1.0 + (Math.ScaleB(1.0, -46) + (k * Math.ScaleB(1.0, -52))))
                fit[i] = Math.CopySign(double.MaxValue, f);
            // where the local fit extrapolates past the largest double (ADR 0729)
            if (!double.IsFinite(fit[i]))
                throw new ArgumentException("the fit exceeds the largest double", nameof(samples));
        }
        return fit;
    }

    // (1 - (|d|/h)^3)^3 at d = j - k/2, h = k/2: the tricube of a window with i at k/2, whose far end is the left
    private static double[] LowessInterior(int k)
    {
        int h = k / 2;
        var t3 = new double[k];
        for (int j = 0; j < k; j++)
        {
            double q = Math.Abs((double)(j - (k / 2))) / h;
            double t = 1.0 - q * q * q;
            t3[j] = t * t * t;
        }
        return t3;
    }

    // The window's weighted polynomial at i, by Givens rotations of the rows sqrt(w)(1, d, ..., d^degree | y)
    // taken in order (conventions: LOWESS; ADRs 0727, 0728); interior is LowessInterior(k).
    private static double LowessFit(double[] y, double[] delta, int k, int degree, int i, double[] interior)
    {
        int n = y.Length, cols = degree + 1;
        int lo = Math.Min(Math.Max(i - k / 2, 0), n - k);
        int h = Math.Max(i - lo, lo + k - 1 - i);
        bool inside = lo == i - (k / 2);
        var qr = default(LowessQr);
        int m = 0;
        for (int j = 0; j < k; j++)
        {
            double d = lo + j - i;
            double t3;
            if (inside)
            {
                t3 = interior[j];
            }
            else
            {
                double q = Math.Abs(d) / h;
                double t = 1.0 - q * q * q;
                t3 = t * t * t;
            }
            double w = delta[lo + j] * t3;
            if (w > 0)
                m++;
            double root = Math.Sqrt(w);
            double row1 = root * d;
            // a row of weight 0 meets c = 1, s = 0 and changes nothing
            double xb = root * y[lo + j];
            if (cols == 1)
                qr.Add(1, root, 0.0, 0.0, xb);
            else if (cols == 2)
                qr.Add(2, root, row1, 0.0, xb);
            else
                qr.Add(3, root, row1, row1 * d, xb);
        }
        // m samples with weight above 0 fix a polynomial of degree m - 1 at most; none leaves the sample itself
        int used = Math.Min(degree, m - 1);
        if (used < 0)
            return y[i];
        double a2 = used == 2 ? qr.B2 / qr.R22 : 0.0;
        double a1 = 0.0;
        if (used >= 1)
        {
            double v = qr.B1;
            if (used == 2)
                v -= qr.R12 * a2;
            a1 = v / qr.R11;
        }
        double v0 = qr.B0;
        if (used >= 1)
            v0 -= qr.R01 * a1;
        if (used == 2)
            v0 -= qr.R02 * a2;
        return v0 / qr.R00;
    }

    // Each sample's window start by Cleveland's sliding rule, and whether the window's width overflows, so that its
    // offsets are taken at half scale (conventions: LOWESS; ADR 0733).
    private static (int[] Starts, bool[] Half) LowessWindows(double[] p, int k)
    {
        int n = p.Length, left = 0;
        var starts = new int[n];
        var half = new bool[n];
        for (int i = 0; i < n; i++)
        {
            // moved right while its far end is further than the next position past the window; the two distances add
            // to at most 2M, so at most one overflows, and infinity compares with the other as the exact distance would
            while (left + k < n && p[i] - p[left] > p[left + k] - p[i])
                left++;
            starts[i] = left;
        }
        for (int i = 0; i < n; i++)
            half[i] = double.IsInfinity(p[starts[i] + k - 1] - p[starts[i]]);
        return (starts, half);
    }

    // LowessFit at positions: the rows are sqrt(w)(v, ..., v^g, 1 | y), the constant column last (ADR 0737), v = d/s,
    // s the largest |d| that weighs, so |v| <= 1 with 1 reached however close the positions, and an entry whose square
    // underflows in a rotation is below the rounding of its column; the degree is capped by the distinct v that weigh
    // and by a pivot rounded to 0 (conventions: LOWESS; ADR 0733). ds and ws take the window's offsets and weights.
    private static double LowessFitAt(
        double[] y, double[] delta, double[] p, int lo, bool half, int k, int degree, int i, double[] ds, double[] ws)
    {
        double h = Math.Max(-LowessOffset(p, lo, half, i, 0), LowessOffset(p, lo, half, i, k - 1));
        double hs = h > 0 ? h : 1.0;
        double s = 0;
        for (int j = 0; j < k; j++)
        {
            double d = LowessOffset(p, lo, half, i, j);
            double w = LowessWeight(delta, lo + j, d, hs);
            ds[j] = d;
            ws[j] = w;
            if (w > 0)
                s = Math.Max(s, Math.Abs(d));
        }
        double ss = s > 0 ? s : 1.0;
        (double value, bool ok, int m, int distinct) = LowessSolveAt(y, p, lo, k, i, ss, degree, ds, ws);
        // with no more distinct weighing positions than coefficients the exact fit interpolates them, so at the
        // sample's own position it is the degree 0 fit there, which the rotations of every row lose as the positions
        // close in (ADR 0735); positions, not v, which can underflow to 0 (ADR 0738)
        if (distinct - 1 <= degree)
        {
            (double r0, double b0) = LowessOwnAt(y, p, lo, k, i, ws);
            if (r0 > 0)
                return b0 / r0;
        }
        if (ok && m - 1 >= degree)
            return value;
        // m distinct weighing positions fix a degree of m - 1 at most, and a pivot rounded to 0 drops the degree
        for (int g = degree - 1; g >= 0; g--)
        {
            (value, ok, _, _) = LowessSolveAt(y, p, lo, k, i, ss, g, ds, ws);
            if (ok && m - 1 >= g)
                return value;
        }
        // none weighs, or every pivot rounded to 0: the sample itself
        return y[i];
    }

    // the offset p[lo + j] - p[i], at half scale where the window's width overflows (ADR 0733)
    private static double LowessOffset(double[] p, int lo, bool half, int i, int j) =>
        half ? 0.5 * p[lo + j] - 0.5 * p[i] : p[lo + j] - p[i];

    private static double LowessWeight(double[] delta, int at, double d, double hs)
    {
        double q = Math.Abs(d) / hs;
        double t = 1.0 - q * q * q;
        return delta[at] * (t * t * t);
    }

    // The degree g fit at sample i, columns (v, ..., v^g, 1), so the fit is b_g/r_gg and no back-substitution cancels
    // coefficients that grow as the positions close in (ADR 0737); whether every pivot is nonzero, and the distinct v
    // and the distinct positions that weigh (ADR 0738).
    private static (double Value, bool Ok, int M, int Distinct) LowessSolveAt(
        double[] y, double[] p, int lo, int k, int i, double ss, int g, double[] ds, double[] ws)
    {
        int cols = g + 1;
        var qr = default(LowessQr);
        int m = 0;
        double last = double.NaN;
        int distinct = 0;
        double lastP = double.NaN;
        for (int j = 0; j < k; j++)
        {
            double d = ds[j];
            double w = ws[j];
            // a row of weight 0 is 0; its offset over s, which can overflow, is not taken
            double v = w > 0 ? d / ss : 0.0;
            if (w > 0)
            {
                if (v != last)
                    m++;
                last = v;
                if (p[lo + j] != lastP)
                    distinct++;
                lastP = p[lo + j];
            }
            double root = Math.Sqrt(w);
            double xb = root * y[lo + j];
            double rv = root * v;
            if (g == 0)
                qr.Add(1, root, 0.0, 0.0, xb);
            else if (g == 1)
                qr.Add(2, rv, root, 0.0, xb);
            else
                qr.Add(3, rv, rv * v, root, xb);
        }
        bool ok = qr.R00 != 0 && (g < 1 || qr.R11 != 0) && (g < 2 || qr.R22 != 0);
        double pivot = g == 0 ? qr.R00 : g == 1 ? qr.R11 : qr.R22;
        double top = g == 0 ? qr.B0 : g == 1 ? qr.B1 : qr.B2;
        return (top / (pivot != 0 ? pivot : 1.0), ok, m, distinct);
    }

    // the rows at sample i's own position rotated alone, (r0, b0) (ADRs 0735, 0738)
    private static (double R0, double B0) LowessOwnAt(double[] y, double[] p, int lo, int k, int i, double[] ws)
    {
        double r0 = 0, b0 = 0;
        for (int j = 0; j < k; j++)
        {
            double w = ws[j];
            double here = p[lo + j] == p[i] ? Math.Sqrt(w) : 0.0;
            (r0, double c, double s) = Givens(r0, here);
            b0 = (c * b0) + (s * (here * y[lo + j]));
        }
        return (r0, b0);
    }

    // sqrt(a^2 + b^2) and the rotation (c, s) taking (a, b) to it, (1, 0) where both are 0. Not hypot: LOWESS's
    // scaled entries square without overflow or underflow, and the plain form is faster and the same in both
    // languages (ADR 0730).
    // The upper triangle R and right side b of up to three columns, built by Givens rotations of one row at a time; the
    // rows of LowessFit and LowessSolveAt in the same order of operations as a loop over the columns
    private struct LowessQr
    {
        public double R00, R01, R02, R11, R12, R22, B0, B1, B2;

        // rotates the row (x0, x1, x2 | xb), its first cols entries, into R and b; inlined, so that cols is a constant
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public void Add(int cols, double x0, double x1, double x2, double xb)
        {
            (R00, double c, double s) = Givens(R00, x0);
            if (cols > 1)
                (R01, x1) = (c * R01 + s * x1, c * x1 - s * R01);
            if (cols > 2)
                (R02, x2) = (c * R02 + s * x2, c * x2 - s * R02);
            (B0, xb) = (c * B0 + s * xb, c * xb - s * B0);
            if (cols > 1)
            {
                (R11, c, s) = Givens(R11, x1);
                if (cols > 2)
                    (R12, x2) = (c * R12 + s * x2, c * x2 - s * R12);
                (B1, xb) = (c * B1 + s * xb, c * xb - s * B1);
            }
            if (cols > 2)
            {
                (R22, c, s) = Givens(R22, x2);
                B2 = c * B2 + s * xb;
            }
        }
    }

    private static (double R, double C, double S) Givens(double a, double b)
    {
        double r = Math.Sqrt(a * a + b * b);
        return r > 0 ? (r, a / r, b / r) : (0.0, 1.0, 0.0);
    }
}
