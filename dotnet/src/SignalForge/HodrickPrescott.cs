namespace SignalForge;

public static partial class Dsp
{
    /// <summary>Hodrick–Prescott trend: the <c>t</c> minimising
    /// <c>Σ (x − t)² + smoothing·Σ (D₂t)²</c>, <c>D₂</c> the second difference (conventions:
    /// Hodrick–Prescott filter; ADR 0710). The Whittaker–Eilers smoother of order 2 (ADR 0715).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="smoothing">The weight λ of the second differences, finite and at least 0.</param>
    /// <returns>The trend, one value per sample; the cycle is <c>samples − trend</c>.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] HodrickPrescott(ReadOnlySpan<double> samples, double smoothing) =>
        WhittakerEilers(samples, smoothing, 2);

    /// <summary>Whittaker–Eilers smoother: the <c>t</c> minimising <c>Σ (x − t)² + smoothing·Σ (D_d t)²</c>,
    /// <c>D_d</c> the difference of order <paramref name="order"/> (conventions: Whittaker–Eilers smoother;
    /// ADRs 0715, 0739).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="smoothing">The weight λ of the differences, finite and at least 0.</param>
    /// <param name="order">The order of the differences, from 1 to 10.</param>
    /// <returns>The trend, one value per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] WhittakerEilers(ReadOnlySpan<double> samples, double smoothing, int order = 2) =>
        Smooth(samples, smoothing, order, null);

    /// <summary>Weighted Whittaker–Eilers smoother: the <c>t</c> minimising
    /// <c>Σ w·(x − t)² + smoothing·Σ (D_d t)²</c>, a weight of 0 marking a gap (conventions: Whittaker–Eilers
    /// smoother; ADR 0715, ADR 0720, ADR 0739).</summary>
    /// <param name="samples">Finite samples, at least one; a gap's sample is ignored but must be finite.</param>
    /// <param name="smoothing">The weight λ of the differences, finite and at least 0.</param>
    /// <param name="weights">One finite weight at least 0 per sample; at least <paramref name="order"/> above 0 when
    /// there is a difference to smooth.</param>
    /// <param name="order">The order of the differences, from 1 to 10.</param>
    /// <returns>The trend, one value per sample, filled in across the gaps.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] WhittakerEilers(ReadOnlySpan<double> samples, double smoothing,
        ReadOnlySpan<double> weights, int order = 2)
    {
        if (weights.Length != samples.Length)
            throw new ArgumentException("weights must be as long as samples", nameof(weights));
        foreach (double v in weights)
        {
            if (!(v >= 0) || !double.IsFinite(v))
                throw new ArgumentOutOfRangeException(nameof(weights), "weights must be finite and at least 0");
        }
        return Smooth(samples, smoothing, order, weights.ToArray());
    }

    private static double[] Smooth(ReadOnlySpan<double> samples, double smoothing, int order, double[]? weights)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(order, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(order, 10);
        if (!(smoothing >= 0) || !double.IsFinite(smoothing))
            throw new ArgumentOutOfRangeException(nameof(smoothing), "smoothing must be finite and at least 0");
        if (samples.IsEmpty)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        double peak = 0;
        foreach (double v in samples)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("samples must be finite", nameof(samples));
            peak = Math.Max(peak, Math.Abs(v));
        }
        int n = samples.Length, d = order;
        if (n <= d || smoothing == 0)
            return samples.ToArray();
        if (weights is not null && weights.Count(v => v > 0) < d)
            throw new ArgumentException("at least order weights must be above 0", nameof(weights));
        if (peak == 0)
            return samples.ToArray();
        // at a power-of-2 scale near 1, so the differences cannot overflow
        int e = Math.ILogB(peak) + 1;
        var y = new double[n];
        for (int i = 0; i < n; i++)
            y[i] = Math.ScaleB(samples[i], -e);
        if (weights is not null)
        {
            double[] trend = WeightedTrend(y, weights, smoothing, d);
            for (int i = 0; i < n; i++)
            {
                trend[i] = Math.ScaleB(trend[i], e);
                if (!double.IsFinite(trend[i]))
                    throw new ArgumentException("the trend exceeds the largest double", nameof(samples));
            }
            return trend;
        }
        // the difference coefficients, and the band of D_d D_dᵀ: (−1)ᵏ C(2d, d + k)
        var diff = new double[d + 1];
        var band = new double[d + 1];
        for (int j = 0; j <= d; j++)
        {
            diff[j] = ((d - j) % 2 == 0 ? 1 : -1) * Binomial(d, j);
            band[j] = (j % 2 == 0 ? 1 : -1) * Binomial(2 * d, d + j);
        }
        // the cycle is D_dᵀz with (I/λ + D_d D_dᵀ)z = D_d y
        int m = n - d;
        var rhs = new double[m];
        for (int i = 0; i < m; i++)
        {
            double v = diff[0] * y[i];
            for (int j = 1; j <= d; j++)
                v += diff[j] * y[i + j];
            rhs[i] = v;
        }
        double[] z;
        if (smoothing <= 1)
        {
            // that inverse is λ(I + λD_d D_dᵀ)⁻¹, so no λ multiplies the samples
            var rows = new double[m, d + 1];
            for (int i = 0; i < m; i++)
            {
                rows[i, 0] = 1.0 + band[0] * smoothing;
                for (int q = 1; q <= d; q++)
                    rows[i, q] = band[q] * smoothing;
            }
            z = BandLdlSolve(rows, rhs);
            for (int i = 0; i < m; i++)
                z[i] *= smoothing;
        }
        else
        {
            // formed, I/λ + D_d D_dᵀ loses I/λ's digits as λ grows; RᵀR from rotations of [D_dᵀ; I/√λ] keeps them
            // (ADR 0731)
            z = SeminormalSolve(diff, 1.0 / Math.Sqrt(smoothing), rhs);
        }
        // zz[d + i] = z[i], with d zeros either side
        var zz = new double[m + 2 * d];
        z.CopyTo(zz, d);
        var t = new double[n];
        for (int i = 0; i < n; i++)
        {
            double c = diff[0] * zz[i + d];
            for (int j = 1; j <= d; j++)
                c += diff[j] * zz[i + d - j];
            t[i] = Math.ScaleB(y[i] - c, e);
            // where the trend extrapolates past the largest double (ADR 0725)
            if (!double.IsFinite(t[i]))
                throw new ArgumentException("the trend exceeds the largest double", nameof(samples));
        }
        return t;
    }

    /// <summary>Leave-one-out cross-validation score of the Whittaker–Eilers smoother:
    /// <c>√(mean(((x − t)/(1 − h))²))</c>, <c>h</c> the diagonal of <c>(I + smoothing·D_dᵀD_d)⁻¹</c>, the root mean
    /// square of each sample's error when predicted by the smoother of the others; the smoothing that minimises it
    /// is the cross-validated choice (conventions: Whittaker–Eilers cross-validation; ADR 0726).</summary>
    /// <param name="samples">Finite samples, more than <paramref name="order"/>.</param>
    /// <param name="smoothing">The weight λ of the differences, finite and above 0.</param>
    /// <param name="order">The order of the differences, from 1 to 6.</param>
    /// <returns>The score, in the samples' units.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or the score exceeds the largest
    /// double.</exception>
    public static double WhittakerEilersCv(ReadOnlySpan<double> samples, double smoothing, int order = 2) =>
        Cv(samples, smoothing, order, null);

    /// <summary>Leave-one-out cross-validation score of the weighted Whittaker–Eilers smoother:
    /// <c>√(Σ w·e²/Σ w)</c>, <c>e = (x − t)/(1 − h)</c>, <c>h</c> the diagonal of
    /// <c>(W + smoothing·D_dᵀD_d)⁻¹W</c>, the weighted root mean square of each sample's error when predicted by the
    /// smoother of the others, a gap (weight 0) not predicted; the smoothing that minimises it is the cross-validated
    /// choice (conventions: Whittaker–Eilers cross-validation; ADRs 0726 and 0746).</summary>
    /// <param name="samples">Finite samples, more than <paramref name="order"/>.</param>
    /// <param name="smoothing">The weight λ of the differences, finite and above 0.</param>
    /// <param name="weights">One finite weight at least 0 per sample, more than <paramref name="order"/> of them above
    /// 0.</param>
    /// <param name="order">The order of the differences, from 1 to 6.</param>
    /// <returns>The score, in the samples' units.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or the score exceeds the largest
    /// double.</exception>
    public static double WhittakerEilersCv(ReadOnlySpan<double> samples, double smoothing,
        ReadOnlySpan<double> weights, int order = 2) =>
        Cv(samples, smoothing, order, weights.ToArray());

    private static double Cv(ReadOnlySpan<double> samples, double smoothing, int order, double[]? weights)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(order, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(order, 6);
        if (!(smoothing > 0) || !double.IsFinite(smoothing))
            throw new ArgumentOutOfRangeException(nameof(smoothing), "smoothing must be finite and above 0");
        foreach (double v in samples)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("samples must be finite", nameof(samples));
        }
        int n = samples.Length, d = order;
        if (n <= d)
            throw new ArgumentException("samples must be longer than order", nameof(samples));
        // the weights checked last, as in Python, so both name the same bad argument first
        if (weights is not null)
        {
            if (weights.Length != n)
                throw new ArgumentException("weights must be as long as samples", nameof(weights));
            foreach (double v in weights)
            {
                if (!(v >= 0) || !double.IsFinite(v))
                    throw new ArgumentOutOfRangeException(nameof(weights), "weights must be finite and at least 0");
            }
            // each refit leaves one out and needs order weights above 0
            if (weights.Count(v => v > 0) <= d)
                throw new ArgumentException("more than order weights must be above 0", nameof(weights));
        }
        double peak = 0;
        for (int i = 0; i < n; i++)
        {
            // a gap's sample is unused (its scaled value, even infinite, is never read), so it does not set the scale
            // (ADR 0752)
            if (weights is null || weights[i] > 0)
                peak = Math.Max(peak, Math.Abs(samples[i]));
        }
        if (peak == 0)
            return 0.0;
        int e = Math.ILogB(peak) + 1;
        var y = new double[n];
        for (int i = 0; i < n; i++)
            y[i] = Math.ScaleB(samples[i], -e);
        var diff = new double[d + 1];
        var band = new double[d + 1];
        for (int j = 0; j <= d; j++)
        {
            diff[j] = ((d - j) % 2 == 0 ? 1 : -1) * Binomial(d, j);
            band[j] = (j % 2 == 0 ? 1 : -1) * Binomial(2 * d, d + j);
        }
        if (weights is not null)
        {
            // below w/λ = 2^−600 the trend is the weighted polynomial fit to far below rounding (ADR 0751)
            double wmax = weights.Max();
            if (wmax < Math.ScaleB(smoothing, -600))
                smoothing = Math.ScaleB(wmax, 600);
            return RmsScore(WeightedLoo(y, weights, smoothing, d), weights, e, nameof(samples));
        }
        // as WhittakerEilers: A = I/λ + D_d D_dᵀ for λ > 1, I + λD_d D_dᵀ for λ ≤ 1, the cycle x − t = c·D_dᵀA⁻¹D_d y
        // and 1 − h_ii = c·(D_dᵀA⁻¹D_d)_ii with c = 1 or λ, so c cancels from each leave-one-out error
        // (D_dᵀz)_i / (D_dᵀZ D_d)_ii, Z = A⁻¹
        double a = smoothing <= 1 ? 1.0 : 1.0 / smoothing;
        double b = smoothing <= 1 ? smoothing : 1.0;
        int m = n - d;
        var rows = new double[m, d + 1];
        var rhs = new double[m];
        for (int i = 0; i < m; i++)
        {
            rows[i, 0] = a + band[0] * b;
            for (int q = 1; q <= d; q++)
                rows[i, q] = band[q] * b;
            double v = diff[0] * y[i];
            for (int j = 1; j <= d; j++)
                v += diff[j] * y[i + j];
            rhs[i] = v;
        }
        var (dd, low) = BandLdlFactor(rows);
        double[] z = BandLdlApply(dd, low, rhs);
        // Z within the band, zb[i, q] = Z[i, i + q], from the factors (Takahashi's recurrence,
        // Z = D⁻¹L⁻¹ + (I − Lᵀ)Z), from the last row up
        var zb = new double[m, d + 1];
        double At(int i, int j) => i <= j ? zb[i, j - i] : zb[j, i - j];
        for (int i = m - 1; i >= 0; i--)
        {
            int top = Math.Min(i + d, m - 1);
            for (int j = top; j > i; j--)
            {
                double v = 0.0;
                for (int k = i + 1; k <= top; k++)
                    v -= low[k, k - i] * At(k, j);
                zb[i, j - i] = v;
            }
            double s = 1.0 / dd[i];
            for (int k = i + 1; k <= top; k++)
                s -= low[k, k - i] * zb[i, k - i];
            zb[i, 0] = s;
        }
        var loo = new double[n];
        double big = 0;
        for (int i = 0; i < n; i++)
        {
            // the rows p of D_d with column i: D_d[p, i] = diff[i − p]
            int lo = Math.Max(i - d, 0), hi = Math.Min(i, m - 1);
            double c = 0.0, q = 0.0;
            for (int p = lo; p <= hi; p++)
            {
                c += diff[i - p] * z[p];
                for (int r = lo; r <= hi; r++)
                    q += diff[i - p] * diff[i - r] * At(p, r);
            }
            loo[i] = c / q;
            big = Math.Max(big, Math.Abs(loo[i]));
        }
        if (big == 0)
            return 0.0;
        double sum = 0;
        foreach (double v in loo)
            sum += v / big * (v / big);
        double score = Math.ScaleB(big * Math.Sqrt(sum / n), e);
        if (!double.IsFinite(score))
            throw new ArgumentException("the score exceeds the largest double", nameof(samples));
        return score;
    }

    // √(w/λ) as m·2^e, m from 1/√2 to 2, without forming w/λ, which can underflow: from the mantissas' quotient
    // and half the exponents' difference (ADR 0721)
    private static (double Root, int Exponent) SqrtRatio(double w, double smoothing)
    {
        int ew = Math.ILogB(w) + 1, el = Math.ILogB(smoothing) + 1;
        double q = Math.ScaleB(w, -ew) / Math.ScaleB(smoothing, -el);
        int e = ew - el;
        if ((e & 1) != 0)
        {
            q *= 2;
            e--;
        }
        return (Math.Sqrt(q), e / 2);
    }

    // p·x/ρ with the larger factor divided first, so the quotient is normal unless the product is negligible
    // (ADR 0724)
    private static double Over(double p, double x, double rho) =>
        Math.Abs(x) >= Math.Abs(p) ? p * (x / rho) : p / rho * x;

    // the difference row and the diagonal of S = √(W/λ), both times the same power of 2 (ADRs 0721, 0724)
    private static (double[] Diff, double[] S) WeightedRows(double[] weights, double smoothing, int d)
    {
        int n = weights.Length;
        var roots = new (double Root, int Exponent)[n];
        int top = int.MinValue;
        for (int j = 0; j < n; j++)
        {
            if (weights[j] > 0)
            {
                roots[j] = SqrtRatio(weights[j], smoothing);
                top = Math.Max(top, roots[j].Exponent);
            }
        }
        // so the rotations' sums stay finite
        if (top > 1000)
            throw new ArgumentException("the weights are too large against the smoothing for doubles", nameof(weights));
        // [S; D_d] times 2^k, which leaves t alone, so its largest entry is near 2⁹⁰⁰: every √(w/λ) is then normal,
        // and so is each S row's right-hand side (ADR 0724)
        int k = Math.Max(0, 900 - Math.Max(top, 5));
        var diff = new double[d + 1];
        for (int j = 0; j <= d; j++)
            diff[j] = Math.ScaleB(((d - j) % 2 == 0 ? 1 : -1) * Binomial(d, j), k);
        var s = new double[n];
        for (int j = 0; j < n; j++)
            s[j] = weights[j] > 0 ? Math.ScaleB(roots[j].Root, roots[j].Exponent + k) : 0.0;
        return (diff, s);
    }

    // the least-squares solution of [S; D_d]t = [Sy; 0], S = √(W/λ), which is (W + λD_dᵀD_d)t = Wy, by Givens
    // rotations into a banded R (ADR 0721)
    private static double[] WeightedTrend(double[] y, double[] weights, double smoothing, int d)
    {
        int n = y.Length;
        var (diff, s) = WeightedRows(weights, smoothing, d);
        // r[c, q] = R[c, c + q]; a row of R is set by the first row to reach its column
        var r = new double[n, d + 1];
        var rr = new double[n];
        var filled = new bool[n];
        var u = new double[d + 1];

        void Rotate(double b, int c)
        {
            // u holds the row's entries at columns c, ..., c + d, b its right-hand side
            for (; c < n; c++)
            {
                if (u[0] != 0)
                {
                    if (!filled[c])
                    {
                        double sign = u[0] < 0 ? -1 : 1;
                        for (int q = 0; q <= d; q++)
                            r[c, q] = sign * u[q];
                        rr[c] = sign * b;
                        filled[c] = true;
                        return;
                    }
                    double a = r[c, 0], g = u[0];
                    double m = Math.Max(a, Math.Abs(g));
                    double ps = a / m, qs = g / m;
                    double rho = m * Math.Sqrt(ps * ps + qs * qs);
                    // the cosine a/ρ or the sine g/ρ can be below the normal doubles, so neither is formed: each
                    // product p·x/ρ divides its larger factor by ρ
                    for (int q = 1; q <= d; q++)
                    {
                        double rq = r[c, q];
                        r[c, q] = Over(a, rq, rho) + Over(g, u[q], rho);
                        u[q] = Over(a, u[q], rho) - Over(g, rq, rho);
                    }
                    r[c, 0] = rho;
                    double rc = rr[c];
                    rr[c] = Over(a, rc, rho) + Over(g, b, rho);
                    b = Over(a, b, rho) - Over(g, rc, rho);
                }
                bool rest = false;
                for (int q = 0; q < d; q++)
                {
                    u[q] = u[q + 1];
                    rest |= u[q] != 0;
                }
                u[d] = 0;
                // the rest of the row is zero past column j + d, so it has nothing left to rotate
                if (!rest)
                    return;
            }
        }

        for (int j = 0; j < n; j++)
        {
            if (j < n - d)
            {
                diff.CopyTo(u, 0);
                Rotate(0.0, j);
            }
            if (s[j] > 0)
            {
                Array.Clear(u);
                u[0] = s[j];
                Rotate(s[j] * y[j], j);
            }
        }
        var t = new double[n];
        for (int i = n - 1; i >= 0; i--)
        {
            if (!filled[i])
                throw new ArgumentException("the weighted system is singular in doubles", nameof(weights));
            double v = rr[i];
            for (int q = 1; q <= Math.Min(d, n - 1 - i); q++)
                v -= r[i, q] * t[i + q];
            t[i] = v / r[i, 0];
        }
        return t;
    }

    // each leave-one-out error y_i − t_i of the weighted smoother, t the trend of the other samples, 0 at a gap
    // (ADR 0753); gaps at either end are dropped first: the trend over them continues the polynomial through its
    // neighbours, so they change no other error (ADR 0750)
    private static double[] WeightedLoo(double[] y, double[] weights, double smoothing, int d)
    {
        int lo = Array.FindIndex(weights, v => v > 0), hi = Array.FindLastIndex(weights, v => v > 0) + 1;
        if (lo > 0 || hi < y.Length)
        {
            var padded = new double[y.Length];
            WeightedLoo(y.AsSpan(lo..hi).ToArray(), weights.AsSpan(lo..hi).ToArray(), smoothing, d).CopyTo(padded, lo);
            return padded;
        }
        // each refit is the least-squares solution of [S; D_d]t = [Sy; 0] without sample i's row; no row reaches both a
        // column before i and one from i + d on, so Givens rotations eliminate the columns before i (forward, f) and
        // those from i + d on (backward, b) apart, leaving each a triangle over the window of columns [i, i + d); those,
        // with the samples inside the window after i, solve for t_i. Every step is a rotation, so each refit is solved
        // stably, with no 1 − h to cancel (ADR 0753)
        int n = y.Length;
        var (diff, s) = WeightedRows(weights, smoothing, d);
        var b = new List<double[]>[n];
        var cur = new List<double[]>();
        for (int i = n - 1; i >= 0; i--)
        {
            int width = Math.Min(d + 1, n - i);
            var rows = new List<double[]>();
            foreach (double[] row in cur)
                rows.Add([0.0, .. row]);
            if (width == d + 1)
            {
                if (s[i + d] > 0)
                {
                    var u = new double[d + 2];
                    u[d] = s[i + d];
                    u[d + 1] = s[i + d] * y[i + d];
                    rows.Add(u);
                }
                rows.Add([.. diff, 0.0]);
                // column i + d eliminated first: the rows' columns reversed, triangulated, the first row dropped and the
                // columns put back
                foreach (double[] row in rows)
                    Array.Reverse(row, 0, d + 1);
                double[][] tri = GivensTriangle(rows, width);
                cur = [];
                for (int q = 1; q <= d; q++)
                {
                    double[] row = tri[q].AsSpan(1).ToArray();
                    Array.Reverse(row, 0, d);
                    cur.Add(row);
                }
            }
            else
            {
                cur = rows;
            }
            b[i] = cur;
        }
        var loo = new double[n];
        var f = new List<double[]>();
        for (int i = 0; i < n; i++)
        {
            int width = Math.Min(d, n - i);
            if (s[i] > 0)
            {
                var rows = new List<double[]>(f);
                rows.AddRange(b[i]);
                for (int j = i + 1; j < i + width; j++)
                {
                    if (s[j] > 0)
                    {
                        var u = new double[width + 1];
                        u[j - i] = s[j];
                        u[width] = s[j] * y[j];
                        rows.Add(u);
                    }
                }
                double[][] tri = GivensTriangle(rows, width);
                var sol = new double[width];
                for (int c = width - 1; c >= 0; c--)
                {
                    if (tri[c][c] == 0)
                        throw new ArgumentException("the weighted system is singular in doubles", nameof(weights));
                    double v = tri[c][width];
                    for (int q = c + 1; q < width; q++)
                        v -= tri[c][q] * sol[q];
                    sol[c] = v / tri[c][c];
                }
                loo[i] = y[i] - sol[0];
            }
            // f for i + 1: sample i's row and difference row i added, column i eliminated
            width = Math.Min(d + 1, n - i);
            var next = new List<double[]>();
            foreach (double[] row in f)
            {
                var u = new double[width + 1];
                Array.Copy(row, u, row.Length - 1);
                u[width] = row[^1];
                next.Add(u);
            }
            if (s[i] > 0)
            {
                var u = new double[width + 1];
                u[0] = s[i];
                u[width] = s[i] * y[i];
                next.Add(u);
            }
            if (width == d + 1)
                next.Add([.. diff, 0.0]);
            double[][] fold = GivensTriangle(next, width);
            f = [];
            for (int q = 1; q < width; q++)
                f.Add(fold[q].AsSpan(1).ToArray());
        }
        return loo;
    }

    // the rows (width coefficients and a right-hand side each) rotated into an upper triangle of width rows, a row of
    // zeros where a column has none (ADR 0753)
    private static double[][] GivensTriangle(List<double[]> rows, int width)
    {
        var output = new double[width][];
        foreach (double[] row in rows)
        {
            double[] u = [.. row];
            for (int c = 0; c < width; c++)
            {
                if (u[c] == 0)
                    continue;
                double[]? top = output[c];
                if (top is null)
                {
                    output[c] = u;
                    break;
                }
                double a = top[c], g = u[c];
                double m = Math.Max(Math.Abs(a), Math.Abs(g));
                double ps = a / m, qs = g / m;
                double rho = m * Math.Sqrt(ps * ps + qs * qs);
                // as WeightedTrend: neither the cosine nor the sine is formed (ADR 0724)
                for (int q = 0; q <= width; q++)
                {
                    double tq = top[q];
                    top[q] = Over(a, tq, rho) + Over(g, u[q], rho);
                    u[q] = Over(a, u[q], rho) - Over(g, tq, rho);
                }
                u[c] = 0.0;
            }
        }
        for (int c = 0; c < width; c++)
            output[c] ??= new double[width + 1];
        return output;
    }

    // √(Σ w·loo²/Σ w)·2^e, each term from its factors' mantissas and exponents, so no sum overflows or underflows
    // (ADRs 0726, 0746 and 0752)
    private static double RmsScore(double[] loo, double[] weights, int e, string name)
    {
        // each term w·loo² from the factors' mantissas in [1, 2) and exponents, summed relative to the largest, and the
        // weights scaled by the largest's power of 2, so no sum overflows or underflows and the power of 2 is applied once
        // (ADR 0752)
        var mant = new double[loo.Length];
        var exps = new int[loo.Length];
        int top = int.MinValue, kmax = Math.ILogB(weights.Max());
        for (int i = 0; i < loo.Length; i++)
        {
            if (loo[i] == 0 || !(weights[i] > 0))
                continue;
            int kw = Math.ILogB(weights[i]), kv = Math.ILogB(loo[i]);
            double mv = Math.ScaleB(loo[i], -kv);
            mant[i] = Math.ScaleB(weights[i], -kw) * mv * mv;
            exps[i] = kw - kmax + (2 * kv);
            top = Math.Max(top, exps[i]);
        }
        if (top == int.MinValue)
            return 0.0;
        top -= top & 1;
        double num = 0, den = 0;
        for (int i = 0; i < loo.Length; i++)
        {
            if (mant[i] != 0)
                num += Math.ScaleB(mant[i], exps[i] - top);
            den += Math.ScaleB(weights[i], -kmax);
        }
        double score = Math.ScaleB(Math.Sqrt(num / den), (top / 2) + e);
        if (!double.IsFinite(score))
            throw new ArgumentException("the score exceeds the largest double", name);
        return score;
    }

    // solves Az = rhs for a symmetric banded A given as rows[i, q] = A[i, i − q], by banded LDLᵀ with sums from the
    // nearest term outwards (ADRs 0710, 0715)
    // Solves (s²I + D_d D_dᵀ)z = rhs as RᵀRz = rhs, R the banded triangle of [D_dᵀ; sI] by Givens rotations: row j of
    // D_dᵀ, then once column j − d has all of them, row j − d of sI (conventions: Whittaker–Eilers smoother; ADR 0731).
    private static double[] SeminormalSolve(double[] diff, double s, double[] rhs)
    {
        int m = rhs.Length, d = diff.Length - 1, n = m + d;
        // r[c, q] = R[c, c + q]; a row of R is set by the first row to reach its column, and column c is reached by
        // row c of D_dᵀ, whose entry there is diff[0] = ±1
        var r = new double[m, d + 1];
        var filled = new bool[m];
        var u = new double[d + 1];

        void Rotate(int c)
        {
            // u holds the row's entries at columns c, ..., c + d
            for (; c < m; c++)
            {
                if (u[0] != 0)
                {
                    if (!filled[c])
                    {
                        for (int q = 0; q <= d; q++)
                            r[c, q] = u[q];
                        filled[c] = true;
                        return;
                    }
                    double a = r[c, 0], g = u[0];
                    double big = Math.Max(Math.Abs(a), Math.Abs(g));
                    double ps = a / big, qs = g / big;
                    double rho = big * Math.Sqrt(ps * ps + qs * qs);
                    double cs = a / rho, sn = g / rho;
                    for (int q = 1; q <= d; q++)
                    {
                        double rq = r[c, q];
                        r[c, q] = cs * rq + sn * u[q];
                        u[q] = cs * u[q] - sn * rq;
                    }
                    r[c, 0] = rho;
                }
                bool rest = false;
                for (int q = 0; q < d; q++)
                {
                    u[q] = u[q + 1];
                    rest |= u[q] != 0;
                }
                u[d] = 0;
                if (!rest)
                    return;
            }
        }

        for (int j = 0; j < n; j++)
        {
            // row j of D_dᵀ: D_d[i, j] = diff[j − i] at columns i = j − d, ..., j below m
            int c0 = Math.Max(j - d, 0);
            for (int q = 0; q <= d; q++)
                u[q] = c0 + q <= Math.Min(j, m - 1) ? diff[j - c0 - q] : 0.0;
            Rotate(c0);
            if (j >= d)
            {
                Array.Clear(u);
                u[0] = s;
                Rotate(j - d);
            }
        }
        // Rᵀw = rhs, then Rz = w
        var w = new double[m];
        for (int i = 0; i < m; i++)
        {
            double v = rhs[i];
            for (int q = 1; q <= Math.Min(d, i); q++)
                v -= r[i - q, q] * w[i - q];
            w[i] = v / r[i, 0];
        }
        var z = new double[m];
        for (int i = m - 1; i >= 0; i--)
        {
            double v = w[i];
            for (int q = 1; q <= Math.Min(d, m - 1 - i); q++)
                v -= r[i, q] * z[i + q];
            z[i] = v / r[i, 0];
        }
        return z;
    }

    private static double[] BandLdlSolve(double[,] rows, double[] rhs)
    {
        var (dd, low) = BandLdlFactor(rows);
        return BandLdlApply(dd, low, rhs);
    }

    // A = L·D·Lᵀ for a symmetric banded A: D and low[i, q] = L[i, i − q]
    private static (double[] Dd, double[,] Low) BandLdlFactor(double[,] rows)
    {
        int m = rows.GetLength(0), d = rows.GetLength(1) - 1;
        var dd = new double[m];
        var low = new double[m, d + 1];
        for (int i = 0; i < m; i++)
        {
            for (int q = Math.Min(i, d); q > 0; q--)
            {
                int j = i - q;
                double v = rows[i, q];
                for (int k = j - 1; k >= Math.Max(i - d, 0); k--)
                    v -= low[i, i - k] * low[j, j - k] * dd[k];
                low[i, q] = v / dd[j];
            }
            double s = rows[i, 0];
            for (int k = i - 1; k >= Math.Max(i - d, 0); k--)
                s -= low[i, i - k] * low[i, i - k] * dd[k];
            dd[i] = s;
        }
        return (dd, low);
    }

    // solves L·D·Lᵀz = rhs from BandLdlFactor's factors
    private static double[] BandLdlApply(double[] dd, double[,] low, double[] rhs)
    {
        int m = dd.Length, d = low.GetLength(1) - 1;
        var w = new double[m];
        for (int i = 0; i < m; i++)
        {
            double v = rhs[i];
            for (int k = i - 1; k >= Math.Max(i - d, 0); k--)
                v -= low[i, i - k] * w[k];
            w[i] = v;
        }
        var z = new double[m];
        for (int i = m - 1; i >= 0; i--)
        {
            double v = w[i] / dd[i];
            for (int k = i + 1; k <= Math.Min(i + d, m - 1); k++)
                v -= low[k, k - i] * z[k];
            z[i] = v;
        }
        return z;
    }

    private static double Binomial(int n, int k)
    {
        double c = 1;
        for (int i = 1; i <= k; i++)
            c = c * (n - k + i) / i;
        return c;
    }
}
