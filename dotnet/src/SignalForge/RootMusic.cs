using System.Numerics;

namespace SignalForge;

public static partial class Spectral
{
    /// <summary>Root-MUSIC frequencies of real samples: the roots nearest the unit circle of the MUSIC denominator
    /// <c>e(z)ᴴ E Eᴴ e(z)</c> as a polynomial in <c>z</c> (conventions: root-MUSIC frequencies; ADR 0674).</summary>
    /// <param name="samples">Finite samples, not all 0, at least <paramref name="order"/>.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="numSignals">Complex exponentials in the signal (a real tone is two), from 1 to
    /// <paramref name="order"/> − 1.</param>
    /// <param name="order">Snapshot length, at least 2 and at most the number of samples.</param>
    /// <param name="forwardBackward">Add <c>J R̄ J</c> to the correlation matrix.</param>
    /// <returns><paramref name="numSignals"/> frequencies in Hz in (−fs/2, fs/2], ascending.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or the noise polynomial has fewer than
    /// <paramref name="numSignals"/> roots.</exception>
    public static double[] RootMusicFrequencies(ReadOnlySpan<double> samples, double sampleRate, int numSignals,
        int order, bool forwardBackward = false) =>
        RootMusic(ToComplex(samples), sampleRate, numSignals, order, forwardBackward, real: true);

    /// <summary>Root-MUSIC frequencies of complex samples: the roots nearest the unit circle of the MUSIC
    /// denominator <c>e(z)ᴴ E Eᴴ e(z)</c> as a polynomial in <c>z</c> (conventions: root-MUSIC frequencies;
    /// ADR 0674).</summary>
    /// <param name="samples">Finite samples, not all 0, at least <paramref name="order"/>.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="numSignals">Complex exponentials in the signal, from 1 to <paramref name="order"/> − 1.</param>
    /// <param name="order">Snapshot length, at least 2 and at most the number of samples.</param>
    /// <param name="forwardBackward">Add <c>J R̄ J</c> to the correlation matrix.</param>
    /// <returns><paramref name="numSignals"/> frequencies in Hz in (−fs/2, fs/2], ascending.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or the noise polynomial has fewer than
    /// <paramref name="numSignals"/> roots.</exception>
    public static double[] RootMusicFrequencies(ReadOnlySpan<Complex> samples, double sampleRate, int numSignals,
        int order, bool forwardBackward = false) =>
        RootMusic(samples, sampleRate, numSignals, order, forwardBackward, real: false);

    private static double[] RootMusic(ReadOnlySpan<Complex> samples, double sampleRate, int numSignals, int order,
        bool forwardBackward, bool real)
    {
        double top = CheckSubspace(samples, sampleRate, numSignals, order);
        var (values, vectors) = CorrelationEigen(samples, top, order, forwardBackward);
        int m = order, p = numSignals;
        int[] noise = [.. Enumerable.Range(0, m).OrderBy(k => values[k]).Take(m - p)];
        // d_l = Σ C[i, i + l], C = E Eᴴ; d_−l = conj(d_l) exactly, so the roots pair as z and 1/conj(z).
        var d = new Complex[m];
        for (int lag = 0; lag < m; lag++)
        {
            for (int i = 0; i + lag < m; i++)
            {
                foreach (int c in noise)
                    d[lag] += vectors[i, c] * Complex.Conjugate(vectors[i + lag, c]);
            }
        }
        var coef = new List<Complex>();
        for (int lag = m - 1; lag > 0; lag--)
            coef.Add(Complex.Conjugate(d[lag]));
        coef.Add(new Complex(d[0].Real, 0));
        coef.AddRange(d.Skip(1));
        while (coef[^1] == Complex.Zero)
        {
            // Roots at infinity, paired with roots at 0: neither is a tone.
            coef.RemoveAt(coef.Count - 1);
            coef.RemoveAt(0);
        }
        int n = coef.Count - 1;
        if (n < p)
            throw new ArgumentException("the noise polynomial has fewer than numSignals roots", nameof(samples));
        var comp = new Complex[n, n];
        for (int j = 0; j < n; j++)
            comp[0, j] = -coef[n - 1 - j] / coef[n];
        for (int i = 1; i < n; i++)
            comp[i, i - 1] = Complex.One;
        var roots = GeneralEigenvalues(comp).ToList();
        var f = new double[p];
        for (int k = 0; k < p; k++)
        {
            int best = 0;
            for (int j = 1; j < roots.Count; j++)
            {
                if (Math.Abs(1.0 - Complex.Abs(roots[j])) < Math.Abs(1.0 - Complex.Abs(roots[best])))
                    best = j;
            }
            Complex z = roots[best];
            roots.RemoveAt(best);
            if (roots.Count > 0 && z != Complex.Zero)
            {
                // z's partner is the root nearest 1/conj(z); the sum of z and the partner's mirror is 2z for a
                // pair off the circle and the bisector of a double root split along it.
                Complex mirror = z / (Complex.Abs(z) * Complex.Abs(z));
                int near = 0;
                for (int j = 1; j < roots.Count; j++)
                {
                    if (Complex.Abs(roots[j] - mirror) < Complex.Abs(roots[near] - mirror))
                        near = j;
                }
                Complex w = roots[near];
                roots.RemoveAt(near);
                if (w != Complex.Zero)
                {
                    Complex sum = z + (w / (Complex.Abs(w) * Complex.Abs(w)));
                    if (sum != Complex.Zero)
                        z = sum;
                }
            }
            // Real samples: within rounding of the real axis is real, as for ESPRIT (ADR 0670).
            if (real && Math.Abs(z.Imaginary) <= Math.ScaleB(Complex.Abs(z), -30))
                z = new Complex(z.Real, 0);
            f[k] = sampleRate * (Math.Atan2(z.Imaginary, z.Real) / (2.0 * Math.PI));
            if (f[k] == -0.5 * sampleRate)
                f[k] = 0.5 * sampleRate; // (−fs/2, fs/2]: an angle of −π is reported as π
        }
        Array.Sort(f);
        return f;
    }
}
