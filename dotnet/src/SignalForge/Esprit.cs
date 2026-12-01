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
    /// <returns><paramref name="numSignals"/> frequencies in Hz in (−fs/2, fs/2], ascending.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] EspritFrequencies(ReadOnlySpan<double> samples, double sampleRate, int numSignals, int order,
        bool forwardBackward = false) =>
        Esprit(ToComplex(samples), sampleRate, numSignals, order, forwardBackward, real: true);

    /// <summary>Least-squares ESPRIT frequencies of complex samples: the eigenvalues of the rotation between the
    /// shifted halves of the signal subspace of the <paramref name="order"/>-sample snapshot correlation matrix
    /// (conventions: ESPRIT frequencies; ADR 0670).</summary>
    /// <param name="samples">Finite samples, not all 0, at least <paramref name="order"/>.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="numSignals">Complex exponentials in the signal, from 1 to <paramref name="order"/> − 1.</param>
    /// <param name="order">Snapshot length, at least 2 and at most the number of samples.</param>
    /// <param name="forwardBackward">Add <c>J R̄ J</c> to the correlation matrix.</param>
    /// <returns><paramref name="numSignals"/> frequencies in Hz in (−fs/2, fs/2], ascending.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or the shifted signal subspace has rank
    /// below <paramref name="numSignals"/>.</exception>
    public static double[] EspritFrequencies(ReadOnlySpan<Complex> samples, double sampleRate, int numSignals, int order,
        bool forwardBackward = false) =>
        Esprit(samples, sampleRate, numSignals, order, forwardBackward, real: false);

    private static double[] Esprit(ReadOnlySpan<Complex> samples, double sampleRate, int numSignals, int order,
        bool forwardBackward, bool real)
    {
        double top = CheckSubspace(samples, sampleRate, numSignals, order);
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
        Complex[] lambda = GeneralEigenvalues(Solve(g, b));
        var f = new double[p];
        for (int k = 0; k < p; k++)
        {
            // Real samples: Φ is real up to the eigenvectors' phases, so a λ within rounding of the real
            // axis is real (ADR 0670).
            if (real && Math.Abs(lambda[k].Imaginary) <= Math.ScaleB(Complex.Abs(lambda[k]), -30))
                lambda[k] = new Complex(lambda[k].Real, 0);
            f[k] = sampleRate * (Math.Atan2(lambda[k].Imaginary, lambda[k].Real) / (2.0 * Math.PI));
            if (f[k] == -0.5 * sampleRate)
                f[k] = 0.5 * sampleRate; // (−fs/2, fs/2]: an angle of −π is reported as π
        }
        Array.Sort(f);
        return f;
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

    /// <summary>The eigenvalues of a general complex matrix: Householder reduction to Hessenberg form, then
    /// single-shift QR with Wilkinson shifts and deflation.</summary>
    private static Complex[] GeneralEigenvalues(Complex[,] a0)
    {
        int n = a0.GetLength(0);
        var a = (Complex[,])a0.Clone();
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
            double vv = 0;
            for (int i = k + 1; i < n; i++)
                vv += v[i].Real * v[i].Real + v[i].Imaginary * v[i].Imaginary;
            if (vv == 0)
                continue;
            for (int j = 0; j < n; j++) // A = H A, H = I − 2 v vᴴ / vᴴv
            {
                Complex s = Complex.Zero;
                for (int i = k + 1; i < n; i++)
                    s += Complex.Conjugate(v[i]) * a[i, j];
                s *= 2 / vv;
                for (int i = k + 1; i < n; i++)
                    a[i, j] -= v[i] * s;
            }
            for (int i = 0; i < n; i++) // A = A H
            {
                Complex s = Complex.Zero;
                for (int j = k + 1; j < n; j++)
                    s += a[i, j] * v[j];
                s *= 2 / vv;
                for (int j = k + 1; j < n; j++)
                    a[i, j] -= s * Complex.Conjugate(v[j]);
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
                double d = Complex.Abs(a[lo, lo]) + Complex.Abs(a[lo - 1, lo - 1]);
                if (Complex.Abs(a[lo, lo - 1]) <= 2.2e-16 * (d > 0 ? d : hnorm))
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
                Complex half = (p + s) / 2, disc = Complex.Sqrt((p - s) * (p - s) / 4 + q * r);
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
        return eig;
    }
}
