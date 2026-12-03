using System.Numerics;

namespace SignalForge;

public static partial class Spectral
{
    /// <summary>Least-squares ESPRIT frequencies of real samples: the eigenvalues of the rotation between the
    /// shifted halves of the signal subspace of the <paramref name="order"/>-sample snapshot correlation matrix
    /// (conventions: ESPRIT frequencies; ADR 0670).</summary>
    /// <param name="samples">Finite samples, not all 0, at least <paramref name="order"/>.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="numSignals">Complex exponentials in the signal (a real tone is two), from 1 to
    /// <paramref name="order"/> − 1.</param>
    /// <param name="order">Snapshot length, at least 2 and at most the number of samples.</param>
    /// <param name="forwardBackward">Add <c>J R̄ J</c> to the correlation matrix.</param>
    /// <param name="totalLeastSquares">Solve for the rotation by total least squares (ADR 0675).</param>
    /// <returns><paramref name="numSignals"/> frequencies in Hz in (−fs/2, fs/2], ascending.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] EspritFrequencies(ReadOnlySpan<double> samples, double sampleRate, int numSignals, int order,
        bool forwardBackward = false, bool totalLeastSquares = false) =>
        Esprit(ToComplex(samples), sampleRate, numSignals, order, forwardBackward, totalLeastSquares, real: true);

    /// <summary>Least-squares ESPRIT frequencies of complex samples: the eigenvalues of the rotation between the
    /// shifted halves of the signal subspace of the <paramref name="order"/>-sample snapshot correlation matrix
    /// (conventions: ESPRIT frequencies; ADR 0670).</summary>
    /// <param name="samples">Finite samples, not all 0, at least <paramref name="order"/>.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="numSignals">Complex exponentials in the signal, from 1 to <paramref name="order"/> − 1.</param>
    /// <param name="order">Snapshot length, at least 2 and at most the number of samples.</param>
    /// <param name="forwardBackward">Add <c>J R̄ J</c> to the correlation matrix.</param>
    /// <param name="totalLeastSquares">Solve for the rotation by total least squares (ADR 0675).</param>
    /// <returns><paramref name="numSignals"/> frequencies in Hz in (−fs/2, fs/2], ascending.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or the shifted signal subspace has rank
    /// below <paramref name="numSignals"/>.</exception>
    public static double[] EspritFrequencies(ReadOnlySpan<Complex> samples, double sampleRate, int numSignals, int order,
        bool forwardBackward = false, bool totalLeastSquares = false) =>
        Esprit(samples, sampleRate, numSignals, order, forwardBackward, totalLeastSquares, real: false);

    private static double[] Esprit(ReadOnlySpan<Complex> samples, double sampleRate, int numSignals, int order,
        bool forwardBackward, bool totalLeastSquares, bool real)
    {
        double top = CheckSubspace(samples, sampleRate, numSignals, order);
        Complex[] lambda = EspritPoles(samples, top, numSignals, order, forwardBackward, totalLeastSquares, real);
        var f = new double[numSignals];
        for (int k = 0; k < numSignals; k++)
        {
            f[k] = sampleRate * (Math.Atan2(lambda[k].Imaginary, lambda[k].Real) / (2.0 * Math.PI));
            if (f[k] == -0.5 * sampleRate)
                f[k] = 0.5 * sampleRate; // (−fs/2, fs/2]: an angle of −π is reported as π
        }
        Array.Sort(f);
        return f;
    }

    /// <summary>The eigenvalues of ESPRIT's rotation, real within rounding for real samples (conventions: ESPRIT
    /// frequencies; ADRs 0670, 0675 and 0712); the arguments already checked.</summary>
    private static Complex[] EspritPoles(ReadOnlySpan<Complex> samples, double top, int numSignals, int order,
        bool forwardBackward, bool totalLeastSquares, bool real)
    {
        var (values, vectors) = CorrelationEigen(samples, top, order, forwardBackward);
        int m = order, p = numSignals;
        int[] idx = [.. Enumerable.Range(0, m).OrderBy(k => values[k])];
        // G = E1ᴴE1 and B = E1ᴴE2, E1 and E2 the first and last m − 1 rows of the signal subspace.
        var g = new Complex[p, p];
        var b = new Complex[p, p];
        for (int i = 0; i < p; i++)
        {
            int ci = idx[m - p + i];
            for (int j = 0; j < p; j++)
            {
                int cj = idx[m - p + j];
                Complex sg = Complex.Zero, sb = Complex.Zero;
                for (int r = 0; r < m - 1; r++)
                {
                    Complex a = Complex.Conjugate(vectors[r, ci]);
                    sg += a * vectors[r, cj];
                    sb += a * vectors[r + 1, cj];
                }
                g[i, j] = sg;
                b[i, j] = sb;
            }
        }
        Complex[,] phi = totalLeastSquares ? TotalLeastSquaresRotation(vectors, idx, m, p) : Solve(g, b);
        foreach (Complex z in phi)
        {
            if (!double.IsFinite(z.Real) || !double.IsFinite(z.Imaginary))
                throw new ArgumentException("the shifted signal subspace has rank below numSignals");
        }
        Complex[] lambda = GeneralEigenvalues(phi);
        for (int k = 0; k < p; k++)
        {
            // Real samples: Φ is real up to the eigenvectors' phases, so a λ within rounding of the real
            // axis is real (ADR 0670).
            if (real && Math.Abs(lambda[k].Imaginary) <= Math.ScaleB(Complex.Abs(lambda[k]), -30))
                lambda[k] = new Complex(lambda[k].Real, 0);
        }
        return lambda;
    }

    /// <summary>The transpose of the total-least-squares rotation <c>Φ = −V12 V22⁻¹</c>, which has the same
    /// eigenvalues: <c>V</c> the eigenvectors of <c>[E1 E2]ᴴ[E1 E2]</c>, largest eigenvalue first (ADR 0675).</summary>
    private static Complex[,] TotalLeastSquaresRotation(Complex[,] vectors, int[] idx, int m, int p)
    {
        var gram = new Complex[2 * p, 2 * p];
        for (int i = 0; i < 2 * p; i++)
        {
            int ci = idx[m - p + (i % p)], oi = i / p;
            for (int j = 0; j < 2 * p; j++)
            {
                int cj = idx[m - p + (j % p)], oj = j / p;
                Complex sum = Complex.Zero;
                for (int r = 0; r < m - 1; r++)
                    sum += Complex.Conjugate(vectors[r + oi, ci]) * vectors[r + oj, cj];
                gram[i, j] = sum;
            }
        }
        var (values, v) = HermitianEigen(gram);
        int[] order = [.. Enumerable.Range(0, 2 * p).OrderByDescending(k => values[k])];
        var v22t = new Complex[p, p];
        var v12t = new Complex[p, p];
        for (int i = 0; i < p; i++)
        {
            for (int j = 0; j < p; j++)
            {
                v22t[i, j] = v[p + j, order[p + i]];
                v12t[i, j] = -v[j, order[p + i]];
            }
        }
        return Solve(v22t, v12t);
    }

    /// <summary>X with G X = B, by Gaussian elimination with partial pivoting.</summary>
    private static Complex[,] Solve(Complex[,] g, Complex[,] b)
    {
        int n = g.GetLength(0), w = b.GetLength(1);
        var a = (Complex[,])g.Clone();
        var x = (Complex[,])b.Clone();
        for (int c = 0; c < n; c++)
        {
            int piv = c;
            for (int r = c + 1; r < n; r++)
            {
                if (Complex.Abs(a[r, c]) > Complex.Abs(a[piv, c]))
                    piv = r;
            }
            if (a[piv, c] == Complex.Zero)
                throw new ArgumentException("the shifted signal subspace has rank below numSignals");
            for (int k = 0; k < n; k++)
                (a[c, k], a[piv, k]) = (a[piv, k], a[c, k]);
            for (int k = 0; k < w; k++)
                (x[c, k], x[piv, k]) = (x[piv, k], x[c, k]);
            for (int r = c + 1; r < n; r++)
            {
                Complex t = a[r, c] / a[c, c];
                for (int k = c; k < n; k++)
                    a[r, k] -= t * a[c, k];
                for (int k = 0; k < w; k++)
                    x[r, k] -= t * x[c, k];
            }
        }
        for (int c = n - 1; c >= 0; c--)
        {
            for (int k = 0; k < w; k++)
            {
                Complex s = x[c, k];
                for (int j = c + 1; j < n; j++)
                    s -= a[c, j] * x[j, k];
                x[c, k] = s / a[c, c];
            }
        }
        return x;
    }

    /// <summary>The principal square root of <paramref name="z"/>, scaled by an even power of 2 first:
    /// <see cref="Complex.Sqrt"/> returns an infinite part for some subnormal arguments, such as (0, −5e-324).</summary>
    private static Complex ScaledSqrt(Complex z)
    {
        double big = Math.Max(Math.Abs(z.Real), Math.Abs(z.Imaginary));
        if (big == 0 || !double.IsFinite(big))
            return Complex.Sqrt(z);
        int k = Math.ILogB(big) / 2;
        Complex w = Complex.Sqrt(new Complex(Math.ScaleB(z.Real, -2 * k), Math.ScaleB(z.Imaginary, -2 * k)));
        return new Complex(Math.ScaleB(w.Real, k), Math.ScaleB(w.Imaginary, k));
    }

    /// <summary>Scales <paramref name="a"/> in place by a power of 2 so its largest real or imaginary part is in
    /// [1/2, 1), and returns the exponent.</summary>
    private static int ScaleToOne(Complex[,] a)
    {
        double big = 0;
        foreach (Complex z in a)
            big = Math.Max(big, Math.Max(Math.Abs(z.Real), Math.Abs(z.Imaginary)));
        if (big == 0)
            return 0;
        int e = -Math.ILogB(big) - 1;
        for (int i = 0; i < a.GetLength(0); i++)
        {
            for (int j = 0; j < a.GetLength(1); j++)
                a[i, j] = new Complex(Math.ScaleB(a[i, j].Real, e), Math.ScaleB(a[i, j].Imaginary, e));
        }
        return e;
    }

    /// <summary>Balances <paramref name="a"/> in place (Parlett and Reinsch, as LAPACK's zgebal scales): a
    /// diagonal similarity by powers of 2 that brings each row's and column's off-diagonal norms together, so the
    /// small eigenvalues of a graded matrix keep their accuracy. The eigenvalues are unchanged.</summary>
    private static void Balance(Complex[,] a)
    {
        int n = a.GetLength(0);
        for (bool done = false; !done;)
        {
            done = true;
            for (int i = 0; i < n; i++)
            {
                double c = 0, r = 0;
                for (int j = 0; j < n; j++)
                {
                    if (j == i)
                        continue;
                    c += Math.Abs(a[j, i].Real) + Math.Abs(a[j, i].Imaginary);
                    r += Math.Abs(a[i, j].Real) + Math.Abs(a[i, j].Imaginary);
                }
                if (c == 0 || r == 0)
                    continue;
                double s = c + r;
                int e = 0;
                while (Math.ScaleB(c, 2 * e) < r / 2)
                    e++;
                while (Math.ScaleB(c, 2 * e) > r * 2)
                    e--;
                if (e == 0 || (Math.ScaleB(c, e) + Math.ScaleB(r, -e)) >= 0.95 * s)
                    continue;
                done = false;
                for (int j = 0; j < n; j++)
                {
                    a[i, j] = new Complex(Math.ScaleB(a[i, j].Real, -e), Math.ScaleB(a[i, j].Imaginary, -e));
                    a[j, i] = new Complex(Math.ScaleB(a[j, i].Real, e), Math.ScaleB(a[j, i].Imaginary, e));
                }
            }
        }
    }

    /// <summary>The eigenvalues of a general complex matrix: scaling by powers of 2 (undone at the end) and
    /// balancing, Householder
    /// reduction to Hessenberg form, then single-shift QR with Wilkinson shifts, deflating a subdiagonal element
    /// within 2.2e-16 of the matrix's norm (backward stable; a test relative to the neighbouring diagonal stalls on
    /// a near-defective cluster at 0).</summary>
    private static Complex[] GeneralEigenvalues(Complex[,] a0)
    {
        int n = a0.GetLength(0);
        var a = (Complex[,])a0.Clone();
        // Scale by powers of 2 so balancing's sums cannot overflow, then again, since balancing can shrink the matrix
        // far below 1, where the shifts' products underflow; the eigenvalues are scaled back at the end.
        int scale = ScaleToOne(a);
        Balance(a);
        scale += ScaleToOne(a);
        for (int k = 0; k < n - 2; k++)
        {
            double norm = 0;
            for (int i = k + 1; i < n; i++)
                norm = double.Hypot(norm, Complex.Abs(a[i, k]));
            if (norm == 0)
                continue;
            Complex x0 = a[k + 1, k];
            Complex alpha = x0 == Complex.Zero ? -norm : -x0 / Complex.Abs(x0) * norm;
            var v = new Complex[n];
            v[k + 1] = x0 - alpha;
            for (int i = k + 2; i < n; i++)
                v[i] = a[i, k];
            double vn = 0; // |v| without squares, which underflow for a column near 2^-1000
            for (int i = k + 1; i < n; i++)
                vn = double.Hypot(vn, Complex.Abs(v[i]));
            if (vn == 0)
                continue;
            for (int i = k + 1; i < n; i++)
                v[i] /= vn;
            for (int j = 0; j < n; j++) // A = H A, H = I − 2 v vᴴ
            {
                Complex s = Complex.Zero;
                for (int i = k + 1; i < n; i++)
                    s += Complex.Conjugate(v[i]) * a[i, j];
                for (int i = k + 1; i < n; i++)
                    a[i, j] -= 2 * v[i] * s;
            }
            for (int i = 0; i < n; i++) // A = A H
            {
                Complex s = Complex.Zero;
                for (int j = k + 1; j < n; j++)
                    s += a[i, j] * v[j];
                for (int j = k + 1; j < n; j++)
                    a[i, j] -= 2 * s * Complex.Conjugate(v[j]);
            }
        }
        double hnorm = 0;
        for (int i = 0; i < n; i++)
        {
            for (int j = 0; j < n; j++)
                hnorm = double.Hypot(hnorm, Complex.Abs(a[i, j]));
        }
        var eig = new Complex[n];
        var cs = new double[n];
        var sn = new Complex[n];
        int hi = n - 1, iter = 0;
        while (hi >= 0)
        {
            int lo = hi;
            while (lo > 0)
            {
                if (Complex.Abs(a[lo, lo - 1]) <= 2.2e-16 * hnorm)
                    break;
                lo--;
            }
            if (lo == hi)
            {
                eig[hi] = a[hi, hi];
                hi--;
                iter = 0;
                continue;
            }
            if (++iter > 300)
                throw new InvalidOperationException("the QR iteration did not converge");
            Complex mu;
            if (iter % 11 == 10)
            {
                mu = a[hi, hi] + Complex.Abs(a[hi, hi - 1]); // an exceptional shift
            }
            else
            {
                // The eigenvalue of the trailing 2×2 nearer its last diagonal element (Wilkinson).
                Complex p = a[hi - 1, hi - 1], q = a[hi - 1, hi], r = a[hi, hi - 1], s = a[hi, hi];
                Complex half = (p + s) / 2, disc = ScaledSqrt((p - s) * (p - s) / 4 + q * r);
                Complex m1 = half + disc, m2 = half - disc;
                mu = Complex.Abs(m1 - s) <= Complex.Abs(m2 - s) ? m1 : m2;
            }
            for (int i = lo; i <= hi; i++)
                a[i, i] -= mu;
            for (int k = lo; k < hi; k++) // A − μI = QR: Givens rotations G_k [x; y] = [r; 0]
            {
                Complex x = a[k, k], y = a[k + 1, k];
                double ax = Complex.Abs(x), nrm = double.Hypot(ax, Complex.Abs(y));
                double c;
                Complex s;
                if (nrm == 0)
                {
                    c = 1;
                    s = Complex.Zero;
                }
                else if (ax == 0)
                {
                    c = 0;
                    s = Complex.Conjugate(y) / Complex.Abs(y);
                }
                else
                {
                    c = ax / nrm;
                    s = x / ax * Complex.Conjugate(y) / nrm;
                }
                cs[k] = c;
                sn[k] = s;
                for (int j = k; j <= hi; j++)
                {
                    Complex u = a[k, j], t = a[k + 1, j];
                    a[k, j] = c * u + s * t;
                    a[k + 1, j] = -Complex.Conjugate(s) * u + c * t;
                }
            }
            for (int k = lo; k < hi; k++) // RQ: the rotations' adjoints on the right
            {
                double c = cs[k];
                Complex s = sn[k];
                for (int i = lo; i <= Math.Min(k + 2, hi); i++)
                {
                    Complex u = a[i, k], t = a[i, k + 1];
                    a[i, k] = c * u + Complex.Conjugate(s) * t;
                    a[i, k + 1] = -s * u + c * t;
                }
            }
            for (int i = lo; i <= hi; i++)
                a[i, i] += mu;
        }
        for (int k = 0; k < eig.Length; k++)
            eig[k] = new Complex(Math.ScaleB(eig[k].Real, -scale), Math.ScaleB(eig[k].Imaginary, -scale));
        return eig;
    }
}
